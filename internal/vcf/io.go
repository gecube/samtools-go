package vcf

import (
	"bufio"
	"bytes"
	"encoding/binary"
	"errors"
	"fmt"
	"io"
	"os"

	"github.com/gecube/samtools-go/internal/hts"
	"github.com/klauspost/compress/gzip"
)

// Container kinds.
const (
	Plain = iota
	Gzip
	BGZF
)

// ErrFormat is an input that is neither VCF nor BCF.
var ErrFormat = errors.New("unknown file type")

// Reader reads VCF (plain, gzip, BGZF) or BCF.
type Reader struct {
	Name   string
	Comp   int
	IsBCF  bool
	Header *Header
	Empty  bool
	NoEOF  bool
	// ReadErr is set when the input is damaged (BGZF/BCF read error), as opposed to a VCF parse error.
	ReadErr bool

	f  *os.File
	bg *hts.BGZFReader
	br *bufio.Reader // plain/gzip text

	// BGZF block buffer with virtual offsets
	blk      []byte
	blkPos   int
	blkBase  int64 // compressed address of the block
	blkOff0  int   // offset in the block of blk[0]
	carry    []byte
	carryLen int
	lastEnd  uint64
	hdrEnd   uint64
	err      error
	line     []byte
}

// Open opens name ("-" = stdin) and reads the header.
func Open(name string) (*Reader, error) {
	r := &Reader{Name: name}
	var src io.Reader
	var ra io.ReaderAt
	if name == "-" {
		src = os.Stdin
	} else {
		f, err := os.Open(name)
		if err != nil {
			return nil, err
		}
		if fi, err := f.Stat(); err == nil && fi.IsDir() {
			f.Close()
			return nil, &os.PathError{Op: "open", Path: name, Err: errors.New("is a directory")}
		}
		r.f = f
		src, ra = f, f
	}
	pb := bufio.NewReaderSize(src, 1<<16)
	head, _ := pb.Peek(18)
	if len(head) >= 2 && head[0] == 0x1f && head[1] == 0x8b {
		r.Comp = Gzip
		if len(head) >= 18 && head[3]&4 != 0 && string(head[12:16]) == "BC\x02\x00" {
			r.Comp = BGZF
		}
	}
	switch r.Comp {
	case BGZF:
		if ra != nil {
			r.f.Seek(0, io.SeekStart)
			r.bg = hts.NewBGZFReader(bufio.NewReaderSize(r.f, 1<<16), ra, 0)
		} else {
			r.bg = hts.NewBGZFReader(pb, nil, 0)
		}
	case Gzip:
		zr, err := gzip.NewReader(pb)
		if err != nil {
			return nil, err
		}
		r.br = bufio.NewReaderSize(zr, 1<<16)
	default:
		r.br = pb
	}
	// Format: BCF magic, or VCF text.
	peek, err := r.peek(5)
	if err != nil && len(peek) == 0 {
		if err == io.EOF || err == nil {
			r.Empty = true
			return r, ErrFormat
		}
		return r, err
	}
	if r.Comp == BGZF && r.f != nil && !hasEOF(r.f) {
		r.NoEOF = true
		Warnf("[W::bcf_sr_add_hreader] No BGZF EOF marker; file '%s' may be truncated", name)
	}
	if len(peek) >= 3 && string(peek[:3]) == "BCF" {
		r.IsBCF = true
		err := r.readBCFHeader()
		r.hdrEnd = r.lastEnd
		return r, err
	}
	if p16, _ := r.peek(16); string(p16) != "##fileformat=VCF" {
		return r, ErrFormat
	}
	err = r.readVCFHeader()
	r.hdrEnd = r.lastEnd
	if err == nil && name != "-" {
		r.addIndexContigs(name)
	}
	return r, err
}

// addIndexContigs adds the index's sequence names that the header lacks, as vcf_hdr_read does for every text VCF
// it opens by name ("check tabix index, are all contigs listed in the header? add the missing ones"): sort, concat
// and filter see them too, not only the synced reader.
func (r *Reader) addIndexContigs(name string) {
	ip, err := FindIndex(name, false)
	if err != nil {
		return
	}
	L, err := LoadIndex(ip)
	if err != nil {
		return
	}
	for _, n := range TbxNames(L.Meta) {
		if r.Header.Rid(n) < 0 {
			r.Header.Append("##contig=<ID=" + n + ">")
		}
	}
}

// HeaderEnd is the virtual offset just after the header.
func (r *Reader) HeaderEnd() uint64 { return r.hdrEnd }

// peek returns the next n bytes without consuming them.
func (r *Reader) peek(n int) ([]byte, error) {
	if r.bg != nil {
		for len(r.blk)-r.blkPos < n {
			if !r.nextBlock() {
				return r.blk[r.blkPos:], r.err
			}
		}
		return r.blk[r.blkPos : r.blkPos+n], nil
	}
	return r.br.Peek(n)
}

// nextBlock appends the next BGZF block to the buffer (keeping unread bytes).
func (r *Reader) nextBlock() bool {
	if r.err != nil {
		return false
	}
	v := r.bg.Tell()
	var one [1]byte
	k, err := r.bg.Read(one[:])
	if k == 0 {
		if err != nil && err != io.EOF {
			r.err = err
		} else {
			r.err = io.EOF
		}
		return false
	}
	n := r.bg.BlockLen()
	data := make([]byte, 1+n)
	data[0] = one[0]
	if n > 0 {
		got := 0
		for got < n {
			m, err := r.bg.Read(data[1+got:])
			got += m
			if err != nil || m == 0 {
				if err != nil && err != io.EOF {
					r.err = err
				}
				break
			}
		}
		data = data[:1+got]
	}
	if r.blkPos < len(r.blk) {
		// Unread bytes stay; the virtual offset of a line is taken at its end, in the newest block.
		rest := append([]byte(nil), r.blk[r.blkPos:]...)
		r.carry = rest
	} else {
		r.carry = nil
	}
	r.blk = append(r.carry, data...)
	r.carryLen = len(r.carry)
	r.blkPos = 0
	r.blkBase = int64(v >> 16)
	r.blkOff0 = int(v&0xffff) - r.carryLen
	return true
}

// Tell is bgzf_tell after the last line or record read.
func (r *Reader) Tell() uint64 { return r.lastEnd }

func (r *Reader) setTell() {
	if r.bg == nil {
		return
	}
	if r.blkPos == len(r.blk) {
		// At the end of the block htslib moves to the next block, offset 0.
		r.lastEnd = r.bg.Tell()
		return
	}
	off := r.blkOff0 + r.blkPos
	r.lastEnd = uint64(r.blkBase)<<16 | uint64(off)
}

// readLine returns the next line without '\n' (nil at EOF).
func (r *Reader) readLine() ([]byte, error) {
	if r.bg == nil {
		line, err := r.br.ReadSlice('\n')
		if err == bufio.ErrBufferFull {
			buf := append([]byte(nil), line...)
			for err == bufio.ErrBufferFull {
				line, err = r.br.ReadSlice('\n')
				buf = append(buf, line...)
			}
			line = buf
		}
		if len(line) == 0 {
			if err == io.EOF {
				return nil, nil
			}
			return nil, err
		}
		if line[len(line)-1] == '\n' {
			line = line[:len(line)-1]
		} else if err != nil && err != io.EOF {
			return nil, err
		}
		return trimCR(line), nil
	}
	for {
		if i := bytes.IndexByte(r.blk[r.blkPos:], '\n'); i >= 0 {
			line := r.blk[r.blkPos : r.blkPos+i]
			r.blkPos += i + 1
			r.setTell()
			return trimCR(line), nil
		}
		if !r.nextBlock() {
			if r.err != io.EOF {
				return nil, r.err
			}
			if r.blkPos < len(r.blk) {
				line := r.blk[r.blkPos:]
				r.blkPos = len(r.blk)
				r.setTell()
				return trimCR(line), nil
			}
			r.setTellEOF()
			return nil, nil
		}
	}
}

func hasEOF(f *os.File) bool {
	st, err := f.Stat()
	if err != nil || !st.Mode().IsRegular() || st.Size() < 28 {
		return st != nil && st.Size() >= 28
	}
	var b [28]byte
	if _, err := f.ReadAt(b[:], st.Size()-28); err != nil {
		return false
	}
	return string(b[:]) == "\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00"
}

func trimCR(b []byte) []byte {
	if len(b) > 0 && b[len(b)-1] == '\r' {
		return b[:len(b)-1]
	}
	return b
}

func (r *Reader) setTellEOF() {
	if r.bg != nil {
		r.lastEnd = r.bg.Tell()
	}
}

func (r *Reader) readFull(n int) ([]byte, error) {
	if r.bg == nil {
		b := make([]byte, n)
		k, err := io.ReadFull(r.br, b)
		if k == 0 && (err == io.EOF) {
			return nil, io.EOF
		}
		if err != nil {
			return b[:k], io.ErrUnexpectedEOF
		}
		return b, nil
	}
	for len(r.blk)-r.blkPos < n {
		if !r.nextBlock() {
			if r.err == io.EOF {
				if len(r.blk)-r.blkPos == 0 {
					r.setTellEOF()
					return nil, io.EOF
				}
				return nil, io.ErrUnexpectedEOF
			}
			return nil, r.err
		}
	}
	b := r.blk[r.blkPos : r.blkPos+n]
	r.blkPos += n
	r.setTell()
	return b, nil
}

func (r *Reader) readVCFHeader() error {
	var txt []byte
	for {
		line, err := r.readLine()
		if err != nil {
			return err
		}
		if line == nil {
			break
		}
		if len(line) == 0 || line[0] != '#' {
			// A data line before #CHROM: keep it for the first Read.
			r.line = append([]byte(nil), line...)
			break
		}
		txt = append(txt, line...)
		txt = append(txt, '\n')
		if bytes.HasPrefix(line, []byte("#CHROM")) {
			break
		}
	}
	if len(txt) == 0 {
		return ErrFormat
	}
	h, err := Parse(string(txt))
	if err != nil {
		return err
	}
	r.Header = h
	return nil
}

func (r *Reader) readBCFHeader() error {
	magic, err := r.readFull(5)
	if err != nil || string(magic[:3]) != "BCF" {
		return ErrFormat
	}
	if magic[3] != 2 {
		Errorf("[E::bcf_hdr_read] Unsupported BCF version")
		return ErrFormat
	}
	lb, err := r.readFull(4)
	if err != nil {
		return err
	}
	n := int(binary.LittleEndian.Uint32(lb))
	t, err := r.readFull(n)
	if err != nil {
		return err
	}
	txt := string(t)
	if i := bytes.IndexByte(t, 0); i >= 0 {
		txt = string(t[:i])
	}
	h, err := Parse(txt)
	if err != nil {
		return err
	}
	r.Header = h
	return nil
}

// Read reads the next record; false at EOF.
func (r *Reader) Read(rec *Record) (bool, error) {
	if r.IsBCF {
		ok, err := r.readBCF(rec)
		if err != nil {
			r.ReadErr = true
		}
		return ok, err
	}
	var line []byte
	if r.line != nil {
		line, r.line = r.line, nil
	} else {
		var err error
		if line, err = r.readLine(); err != nil {
			r.ReadErr = true
			return false, err
		}
		if line == nil {
			return false, nil
		}
	}
	for len(line) == 0 {
		var err error
		if line, err = r.readLine(); err != nil || line == nil {
			return false, err
		}
	}
	if err := r.Header.ParseLine(line, rec); err != nil {
		return false, err
	}
	return true, nil
}

// ReadLine returns the next raw data line (text input), for tabix indexing.
func (r *Reader) ReadLine() ([]byte, error) {
	if r.line != nil {
		l := r.line
		r.line = nil
		return l, nil
	}
	return r.readLine()
}

func (r *Reader) readBCF(rec *Record) (bool, error) {
	x, err := r.readFull(32)
	if err == io.EOF {
		return false, nil
	}
	if err != nil {
		return false, err
	}
	le := binary.LittleEndian
	lShared := int(le.Uint32(x[0:]))
	lIndiv := int(le.Uint32(x[4:]))
	if lShared < 24 {
		return false, fmt.Errorf("bad record")
	}
	rec.Reset()
	rec.Rid = int(int32(le.Uint32(x[8:])))
	rec.Pos = int64(int32(le.Uint32(x[12:])))
	rec.Rlen = int64(int32(le.Uint32(x[16:])))
	rec.Qual = le.Uint32(x[20:])
	a := le.Uint32(x[24:])
	rec.NInfo, rec.NAllele = int(a&0xffff), int(a>>16)
	b := le.Uint32(x[28:])
	rec.NSample, rec.NFmt = int(b&0xffffff), int(b>>24)
	body, err := r.readFull(lShared - 24 + lIndiv)
	if err != nil {
		return false, err
	}
	rec.Shared = append(rec.Shared[:0], body[:lShared-24]...)
	rec.Indiv = append(rec.Indiv[:0], body[lShared-24:]...)
	if rec.Rid < 0 || rec.Rid >= len(r.Header.Ctgs) {
		Errorf("[E::bcf_record_check] Bad BCF record at %s:%d: Invalid CONTIG id %d", "?", rec.Pos+1, rec.Rid)
		return false, fmt.Errorf("bad contig")
	}
	return true, nil
}

// Seek positions a BGZF input at a virtual offset (region queries).
func (r *Reader) Seek(voff uint64) error {
	if r.bg == nil {
		return errors.New("not seekable")
	}
	if err := r.bg.Seek(voff); err != nil {
		return err
	}
	r.blk, r.blkPos, r.carry, r.err, r.line = nil, 0, nil, nil, nil
	return nil
}

func (r *Reader) Close() error {
	if r.f != nil {
		return r.f.Close()
	}
	return nil
}

// ---- writing ----

// Writer writes VCF (plain or BGZF) or BCF (BGZF, level 0 for -Ou).
type Writer struct {
	IsBCF bool
	out   io.Writer
	bg    *hts.BGZFWriter
	bw    *bufio.Writer
	f     *os.File
	buf   []byte
	hdr   *Header
}

// Create opens an output: mode is one of "v", "z", "b", "u" (bcftools -O),
// level the compression level (-1 default).
func Create(name, mode string, level int) (*Writer, error) {
	w := &Writer{}
	var dst io.Writer
	if name == "-" || name == "" {
		dst = os.Stdout
	} else {
		f, err := os.Create(name)
		if err != nil {
			return nil, err
		}
		w.f = f
		dst = f
	}
	w.bw = bufio.NewWriterSize(dst, 1<<16)
	switch mode {
	case "v":
		w.out = w.bw
	case "z":
		w.bg = hts.NewBGZFWriter(w.bw, level, 0)
		w.out = w.bg
	case "b":
		w.IsBCF = true
		w.bg = hts.NewBGZFWriter(w.bw, level, 0)
		w.out = w.bg
	case "u":
		w.IsBCF = true
		w.bg = hts.NewBGZFWriter(w.bw, 0, 0)
		w.out = w.bg
	}
	return w, nil
}

// WriteHeader writes the header (vcf_hdr_write / bcf_hdr_write).
func (w *Writer) WriteHeader(h *Header) error {
	w.hdr = h
	if w.IsBCF {
		txt := h.Format(true)
		b := []byte("BCF\x02\x02")
		b = binary.LittleEndian.AppendUint32(b, uint32(len(txt)+1))
		b = append(b, txt...)
		b = append(b, 0)
		if _, err := w.out.Write(b); err != nil {
			return err
		}
		return w.bg.Flush()
	}
	if _, err := w.out.Write(h.Format(false)); err != nil {
		return err
	}
	if w.bg != nil {
		return w.bg.Flush()
	}
	return nil
}

// Write writes one record.
func (w *Writer) Write(r *Record) error {
	if w.IsBCF && r.Errcode&^errLimits != 0 {
		Errorf("[E::bcf_write] Unchecked error (%d) at %s:%d", r.Errcode, w.hdr.Ctgs[r.Rid], r.Pos+1)
		return fmt.Errorf("unchecked error")
	}
	if w.IsBCF && (r.Pos > 1<<31-1 || r.Rlen > 1<<31-1) {
		Errorf("[E::bcf_write1] Data at %s:%d contains 64-bit values not representable in BCF. Please use VCF instead", w.hdr.Ctgs[r.Rid], r.Pos+1)
		return fmt.Errorf("64-bit")
	}
	if w.IsBCF && r.NSample != w.hdr.NSamples() {
		Errorf("[E::bcf_write] Broken VCF record, the number of columns at %s:%d does not match the number of samples (%d vs %d)", w.hdr.Ctgs[r.Rid], r.Pos+1, r.NSample, w.hdr.NSamples())
		return fmt.Errorf("broken record")
	}
	if w.IsBCF {
		w.buf = r.AppendBCF(w.buf[:0])
		_, err := w.out.Write(w.buf)
		return err
	}
	if r.NSample != w.hdr.NSamples() {
		Errorf("[E::bcf_write] Broken VCF record, the number of columns at %s:%d does not match the number of samples (%d vs %d)", w.hdr.Ctgs[r.Rid], r.Pos+1, r.NSample, w.hdr.NSamples())
		return fmt.Errorf("broken record")
	}
	var err error
	w.buf, err = w.hdr.FormatLine(w.buf[:0], r)
	if err != nil {
		return err
	}
	_, err = w.out.Write(w.buf)
	return err
}

// SetHeader sets the header used to format records without writing it (-H).
func (w *Writer) SetHeader(h *Header) { w.hdr = h }

// WriteRaw writes bytes as they are (text output that is not a record).
func (w *Writer) WriteRaw(b []byte) error {
	_, err := w.out.Write(b)
	return err
}

func (w *Writer) Close() error {
	var err error
	if w.bg != nil {
		err = w.bg.Close()
	}
	if e := w.bw.Flush(); err == nil {
		err = e
	}
	if w.f != nil {
		if e := w.f.Close(); err == nil {
			err = e
		}
	}
	return err
}
