package hts

import (
	"bytes"
	"encoding/binary"
	"errors"
	"fmt"
	"os"
	"strconv"
)

// Header is htslib's sam_hdr_t for a BAM file: the text exactly as stored
// (l_text bytes, possibly NUL padded) and the binary reference list. The
// parsed form (hrecs) is built only when something needs it, as in htslib.
type Header struct {
	Text       []byte
	TargetName []string
	TargetLen  []uint32

	hrecs *hrecs
}

// LogLevel is htslib's hts_verbose: warnings print at 3 (the default) and
// above; quickcheck sets 0.
var LogLevel = 3

// Warn prints an htslib-style log line to stderr.
func Warn(format string, a ...any) {
	if LogLevel < 3 {
		return
	}
	fmt.Fprintf(os.Stderr, "[W::"+format+"\n", a...)
}

// Errorf prints an htslib-style error line to stderr.
func Errorf(format string, a ...any) {
	fmt.Fprintf(os.Stderr, "[E::"+format+"\n", a...)
}

// ReadHeader reads a BAM header (bam_hdr_read + sam_hdr_sanitise). biogo's
// bam.Reader is not used: it rewrites header text and rejects BAMs whose
// text has no @SQ lines (findings/biogo-sam-header-rewrites.md,
// findings/biogo-bam-refs-without-sq-text.md).
func (in *Input) ReadHeader() (*Header, error) {
	if in.Format != FormatBAM {
		return nil, errors.New("unsupported format")
	}
	// bgzf_check_EOF; where it cannot look (a pipe), bgzf_read_block reports
	// a missing EOF block at the end of the data instead.
	missing := false
	if in.seekable || in.Name == "-" {
		switch in.CheckEOF() {
		case 0:
			missing = true
			Warn("bam_hdr_read] EOF marker is absent. The input is probably truncated")
		}
	}
	if in.start() == nil {
		in.bg.checkEnd, in.bg.noEOFBlock = true, missing
	}
	var b4 [4]byte
	if n, err := in.Read(b4[:]); n != 4 || err != nil || string(b4[:]) != "BAM\x01" {
		Errorf("bam_hdr_read] Invalid BAM binary header")
		return nil, errors.New("invalid BAM header")
	}
	readErr := func(err error) error {
		if err != nil {
			Errorf("bam_hdr_read] Error reading BGZF stream")
		} else {
			Errorf("bam_hdr_read] Truncated BAM header")
		}
		return errors.New("bad BAM header")
	}
	if n, err := in.Read(b4[:]); n != 4 || err != nil {
		return nil, readErr(err)
	}
	lText := binary.LittleEndian.Uint32(b4[:])
	h := &Header{Text: make([]byte, lText, int(lText)+2)}
	if n, err := in.Read(h.Text); n != int(lText) || err != nil {
		return nil, readErr(err)
	}
	if n, err := in.Read(b4[:]); n != 4 || err != nil {
		return nil, readErr(err)
	}
	nTargets := int32(binary.LittleEndian.Uint32(b4[:]))
	if nTargets < 0 {
		Errorf("bam_hdr_read] Invalid BAM binary header")
		return nil, errors.New("invalid BAM header")
	}
	h.TargetName = make([]string, 0, min(int(nTargets), 1<<16))
	h.TargetLen = make([]uint32, 0, min(int(nTargets), 1<<16))
	var name []byte
	for i := int32(0); i < nTargets; i++ {
		if n, err := in.Read(b4[:]); n != 4 || err != nil {
			return nil, readErr(err)
		}
		nameLen := int32(binary.LittleEndian.Uint32(b4[:]))
		if nameLen <= 0 {
			Errorf("bam_hdr_read] Invalid BAM binary header")
			return nil, errors.New("invalid BAM header")
		}
		if cap(name) < int(nameLen) {
			name = make([]byte, nameLen)
		}
		name = name[:nameLen]
		if n, err := in.Read(name); n != int(nameLen) || err != nil {
			return nil, readErr(err)
		}
		// A C string: up to the first NUL (a missing final NUL is added).
		s := name
		if k := bytes.IndexByte(s, 0); k >= 0 {
			s = s[:k]
		}
		h.TargetName = append(h.TargetName, string(s))
		if n, err := in.Read(b4[:]); n != 4 || err != nil {
			return nil, readErr(err)
		}
		h.TargetLen = append(h.TargetLen, binary.LittleEndian.Uint32(b4[:]))
	}
	if !h.sanitise() {
		return nil, errors.New("malformed header")
	}
	return h, nil
}

// sanitise is htslib's sam_hdr_sanitise.
func (h *Header) sanitise() bool {
	lText := len(h.Text)
	if lText == 0 {
		return true
	}
	cp := h.Text
	i := 0
	var lnum uint
	last := byte('\n')
	for i = 0; i < lText; i++ {
		if cp[i] == 0 {
			break
		}
		if last == '\n' {
			lnum++
			if cp[i] != '@' {
				Errorf("sam_hdr_sanitise] Malformed SAM header at line %d", lnum)
				return false
			}
		}
		last = cp[i]
	}
	if i < lText {
		j := i
		for j < lText && cp[j] == 0 {
			j++
		}
		if j < lText {
			Warn("sam_hdr_sanitise] Unexpected NUL character in header. Possibly truncated")
		}
	}
	if last != '\n' {
		Warn("sam_hdr_sanitise] Missing trailing newline on SAM header. Possibly truncated")
		// cp[i++] = '\n'; l_text = max(l_text, i)
		if i < lText {
			cp[i] = '\n'
			i++
		} else {
			cp = append(cp, '\n')
			i++
		}
		if len(cp) < i {
			cp = cp[:i]
		}
		h.Text = cp
	}
	return true
}

// NRef is sam_hdr_nref.
func (h *Header) NRef() int {
	if h.hrecs != nil {
		return len(h.hrecs.refs)
	}
	return len(h.TargetName)
}

// Tid2Len is sam_hdr_tid2len (no long-reference dictionary in BAM input).
func (h *Header) Tid2Len(tid int) int64 {
	if h.hrecs != nil && tid < len(h.hrecs.refs) {
		return h.hrecs.refs[tid].len
	}
	if tid >= 0 && tid < len(h.TargetLen) {
		return int64(h.TargetLen[tid])
	}
	return 0
}

// Tid2Name is sam_hdr_tid2name.
func (h *Header) Tid2Name(tid int) string {
	if h.hrecs != nil && tid >= 0 && tid < len(h.hrecs.refs) {
		return h.hrecs.refs[tid].name
	}
	if tid >= 0 && tid < len(h.TargetName) {
		return h.TargetName[tid]
	}
	return ""
}

// AppendSAMText appends the header as sam_hdr_write writes it for SAM
// output: the text rebuilt from the parsed lines when the header was parsed,
// else the text as stored followed by @SQ lines built from the binary list
// when the text has none.
func (h *Header) AppendSAMText(dst []byte) []byte {
	if h.hrecs != nil {
		return h.hrecs.rebuiltText(dst)
	}
	dst = append(dst, h.Text...)
	text := h.Text
	if k := bytes.IndexByte(text, 0); k >= 0 {
		text = text[:k]
	}
	noSQ := true
	for off := 0; ; {
		k := bytes.Index(text[off:], []byte("@SQ\t"))
		if k < 0 {
			break
		}
		p := off + k
		if p == 0 || text[p-1] == '\n' {
			noSQ = false
			break
		}
		off = p + 4
	}
	if noSQ {
		for i, n := range h.TargetName {
			dst = append(dst, "@SQ\tSN:"...)
			dst = append(dst, n...)
			dst = append(dst, "\tLN:"...)
			dst = strconv.AppendInt(dst, int64(int32(h.TargetLen[i])), 10)
			dst = append(dst, '\n')
		}
	}
	return dst
}

// AppendBAM appends the BAM encoding of the header (bam_hdr_write).
func (h *Header) AppendBAM(dst []byte) []byte {
	text := h.Text
	if h.hrecs != nil {
		text = h.hrecs.rebuiltText(nil)
	}
	dst = append(dst, "BAM\x01"...)
	dst = binary.LittleEndian.AppendUint32(dst, uint32(len(text)))
	dst = append(dst, text...)
	dst = binary.LittleEndian.AppendUint32(dst, uint32(len(h.TargetName)))
	for i, n := range h.TargetName {
		dst = binary.LittleEndian.AppendUint32(dst, uint32(len(n)+1))
		dst = append(dst, n...)
		dst = append(dst, 0)
		dst = binary.LittleEndian.AppendUint32(dst, h.TargetLen[i])
	}
	return dst
}
