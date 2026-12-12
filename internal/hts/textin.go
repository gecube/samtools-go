package hts

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"errors"
	"io"
	"os"
	"strconv"
)

// Text input as htslib reads it: plain, gzip (several members, as
// `cat a.gz b.gz` gives) or BGZF, line by line (hts_getline: '\n' and a
// '\r' before it stripped), and hts_detect_format's view of the first bytes.

// Kind is what hts_detect_format makes of a file.
type Kind int

const (
	KindEmpty Kind = iota
	KindBAM
	KindSAM
	KindFASTQ
	KindFASTA
	KindOther
)

// Lines reads lines from a byte stream.
type Lines struct {
	r      *bufio.Reader
	Lineno int64
}

// NewLines wraps r.
func NewLines(r io.Reader) *Lines { return &Lines{r: bufio.NewReaderSize(r, 1<<17)} }

// Getline is hts_getline: (line, true) or (nil, false) at EOF; err on a
// read or decompression error.
func (l *Lines) Getline(dst []byte) ([]byte, bool, error) {
	dst = dst[:0]
	any := false
	for {
		chunk, err := l.r.ReadSlice('\n')
		if len(chunk) > 0 {
			any = true
		}
		if err == nil {
			dst = append(dst, chunk[:len(chunk)-1]...)
			if n := len(dst); n > 0 && dst[n-1] == '\r' {
				dst = dst[:n-1]
			}
			l.Lineno++
			return dst, true, nil
		}
		dst = append(dst, chunk...)
		if err == bufio.ErrBufferFull {
			continue
		}
		if err == io.EOF {
			if !any {
				return dst, false, nil
			}
			l.Lineno++
			return dst, true, nil
		}
		return dst, false, err
	}
}

func isTextOnly(s []byte) bool {
	for _, c := range s {
		if !(c == '\n' || c == '\r' || c == '\t' || (c >= 32 && c < 127)) {
			return false
		}
	}
	return true
}

func isFastaq(s []byte) bool {
	eol := bytes.IndexByte(s, '\n')
	first := s
	if eol >= 0 {
		first = s[:eol]
	}
	if !isTextOnly(first) {
		return false
	}
	if eol < 0 {
		return true
	}
	u := eol + 1
	for u < len(s) && (NT16(s[u]) != 15 || s[u] == 'N' || s[u] == 'n') {
		if s[u] == '=' {
			return false
		}
		u++
	}
	return u == len(s) || s[u] == '\r' || s[u] == '\n'
}

func colType(col []byte) byte {
	isInt := len(col) > 0
	for i, c := range col {
		if !(c >= '0' && c <= '9') && !(i == 0 && c == '-' && len(col) > 1) {
			isInt = false
			break
		}
	}
	if isInt {
		return 'i'
	}
	if len(col) >= 2 && col[0] >= '0' && col[0] <= '9' {
		ok := true
		for _, c := range col {
			if !(c >= '0' && c <= '9') && bytes.IndexByte([]byte("MIDNSHP=X"), c) < 0 {
				ok = false
				break
			}
		}
		if ok {
			return 'C'
		}
	}
	if len(col) >= 5 && col[2] == ':' && col[4] == ':' {
		return 'O'
	}
	return 'Z'
}

func looksLikeSAMColumns(s []byte) bool {
	end := bytes.IndexByte(s, '\n')
	complete := end >= 0
	line := s
	if complete {
		line = s[:end]
	}
	for _, c := range line {
		if c < 32 && c != '\t' && c != '\r' {
			return false
		}
	}
	pat := []byte("ZiZiiCZiiZZOOOOOOOOOOOOOOOOOOOO+")
	n := 0
	for i, col := range bytes.Split(line, []byte{'\t'}) {
		if i >= 24 {
			break
		}
		t := colType(col)
		want := byte('O')
		if i < len(pat) {
			want = pat[i]
		}
		ok := false
		switch want {
		case 'Z':
			ok = true
		case 'i':
			ok = t == 'i'
		case 'C':
			ok = t == 'C' || string(col) == "*"
		case 'O':
			ok = t == 'O'
		}
		if !ok {
			break
		}
		n++
	}
	c := 0
	if complete {
		c = 1
	}
	return n >= 9+2*c
}

// Classify sorts the first (decompressed) bytes of a file.
func Classify(s []byte) Kind {
	switch {
	case len(s) == 0:
		return KindEmpty
	case len(s) >= 4 && string(s[:4]) == "BAM\x01":
		return KindBAM
	case looksLikeSAM(s):
		return KindSAM
	case s[0] == '>' && isFastaq(s):
		return KindFASTA
	case s[0] == '@' && isFastaq(s):
		return KindFASTQ
	case looksLikeSAMColumns(s):
		return KindSAM
	}
	return KindOther
}

// OpenText opens a path ("-" is stdin) for text reading: the kind and a
// line reader over the decompressed stream.
func OpenText(name string) (Kind, *Lines, io.Closer, error) {
	var f *os.File
	if name == "-" {
		f = os.Stdin
	} else {
		var err error
		if f, err = os.Open(name); err != nil {
			return 0, nil, nil, err
		}
	}
	br := bufio.NewReaderSize(f, 1<<17)
	head, _ := br.Peek(18)
	var c io.Closer = f
	if f == os.Stdin {
		c = nil
	}
	if len(head) >= 2 && head[0] == 0x1f && head[1] == 0x8b {
		raw, _ := br.Peek(1 << 17)
		first := peekGzip(raw, 1024)
		zr, err := gzip.NewReader(br)
		if err != nil {
			return Classify(first), NewLines(bytes.NewReader(nil)), c, nil
		}
		return Classify(first), NewLines(zr), c, nil
	}
	first, _ := br.Peek(1024)
	return Classify(first), NewLines(br), c, nil
}

// AlnIn reads alignments from BAM or SAM text.
type AlnIn struct {
	bam     *Input
	lines   *Lines
	closer  io.Closer
	kind    Kind
	pending []byte
	havePen bool
	line    []byte
}

// OpenAln is sam_open for reading with format detection.
func OpenAln(name string, threads int) (*AlnIn, error) {
	in, err := Open(name, threads)
	if err != nil {
		return nil, err
	}
	if in.Format == FormatBAM {
		return &AlnIn{bam: in, kind: KindBAM}, nil
	}
	// Not BAM: read the same stream as text (stdin cannot be opened twice; Open only peeked at it).
	kind, lines, err := textFromSource(in.src)
	if err != nil {
		return nil, err
	}
	var c io.Closer
	if in.f != os.Stdin {
		c = in.f
	}
	return &AlnIn{lines: lines, closer: c, kind: kind}, nil
}

// textFromSource sniffs and wraps an unread stream as OpenText does.
func textFromSource(src io.Reader) (Kind, *Lines, error) {
	br, ok := src.(*bufio.Reader)
	if !ok {
		br = bufio.NewReaderSize(src, 1<<17)
	}
	head, _ := br.Peek(18)
	if len(head) >= 2 && head[0] == 0x1f && head[1] == 0x8b {
		raw, _ := br.Peek(1 << 16)
		first := peekGzip(raw, 1024)
		zr, err := gzip.NewReader(br)
		if err != nil {
			return Classify(first), NewLines(bytes.NewReader(nil)), nil
		}
		return Classify(first), NewLines(zr), nil
	}
	first, _ := br.Peek(1024)
	return Classify(first), NewLines(br), nil
}

// Close releases the input.
func (a *AlnIn) Close() error {
	if a.bam != nil {
		return a.bam.Close()
	}
	if a.closer != nil {
		return a.closer.Close()
	}
	return nil
}

// ReadHeader is sam_hdr_read.
func (a *AlnIn) ReadHeader() (*Header, error) {
	if a.bam != nil {
		return a.bam.ReadHeader()
	}
	if a.kind != KindSAM {
		return nil, errors.New("unreadable header")
	}
	var text []byte
	any := false
	for {
		l, ok, err := a.lines.Getline(a.line)
		a.line = l
		if err != nil {
			return nil, err
		}
		if !ok {
			if !any {
				return nil, errors.New("empty")
			}
			break
		}
		any = true
		if len(l) > 0 && l[0] == '@' {
			text = append(text, l...)
			text = append(text, '\n')
		} else {
			a.pending = append(a.pending[:0], l...)
			a.havePen = true
			break
		}
	}
	return HeaderFromSAMText(text)
}

// HeaderFromSAMText builds a header from SAM header lines
// (sam_hdr_build_from_sam_file without a reference index).
func HeaderFromSAMText(data []byte) (*Header, error) {
	var text bytes.Buffer
	for len(data) > 0 {
		e := bytes.IndexByte(data, '\n')
		var line []byte
		if e < 0 {
			line, data = data, nil
		} else {
			line, data = data[:e], data[e+1:]
		}
		if len(line) > 1 && line[len(line)-1] == '\r' {
			line = line[:len(line)-1]
		}
		if len(line) == 0 || line[0] != '@' {
			break
		}
		if len(line) < 3 || !isAlpha(line[1]) || !isAlpha(line[2]) {
			Errorf("sam_hrecs_error] Header line does not have a two character key")
			return nil, errors.New("bad header")
		}
		if len(line) == 3 && string(line) == "@CO" {
			line = append(line, '\t')
		}
		if len(line) < 4 || !validHeaderType(line) {
			Errorf("sam_hdr_build_from_sam_file] Invalid header line: must start with @HD/@SQ/@RG/@PG/@CO")
			return nil, errors.New("bad header")
		}
		text.Write(line)
		text.WriteByte('\n')
	}
	h := &Header{Text: text.Bytes()}
	if err := h.FillHrecs(); err != nil {
		return nil, err
	}
	return h, nil
}

// Read is sam_read1: >= 0 a record, -1 EOF, < -1 an error.
func (a *AlnIn) Read(h *Header, b *Record) int {
	if a.bam != nil {
		return a.bam.Read1(h, b)
	}
	if a.kind != KindSAM {
		return -1
	}
	var l []byte
	if a.havePen {
		l = a.pending
		a.havePen = false
	} else {
		var ok bool
		var err error
		l, ok, err = a.lines.Getline(a.line)
		a.line = l
		if err != nil {
			return -2
		}
		if !ok {
			return -1
		}
	}
	if SAMParse1(l, h, b) != nil {
		Warn("sam_read1_sam] Parse error at line %d", a.lines.Lineno)
		return -2
	}
	return 0
}

var nt16Table = func() [256]byte {
	var t [256]byte
	for i := range t {
		t[i] = 15
	}
	s := "=ACMGRSVTWYHKDBN"
	for i := 0; i < 16; i++ {
		t[s[i]] = byte(i)
		c := s[i]
		if c >= 'A' && c <= 'Z' {
			t[c+32] = byte(i)
		}
	}
	return t
}()

// NT16 is seq_nt16_table.
func NT16(c byte) byte { return nt16Table[c] }

// str2uint is hts_str2uint: digits (an optional '+'), saturating past bits.
func str2uint(s []byte, p *int, bits uint, overflow *bool) uint64 {
	var limit uint64 = 1<<bits - 1
	if bits >= 64 {
		limit = ^uint64(0)
	}
	if *p < len(s) && s[*p] == '+' {
		*p++
	}
	var n uint64
	for *p < len(s) && s[*p] >= '0' && s[*p] <= '9' {
		d := uint64(s[*p] - '0')
		if n > (limit-d)/10 {
			*overflow = true
			for *p < len(s) && s[*p] >= '0' && s[*p] <= '9' {
				*p++
			}
			return limit
		}
		n = n*10 + d
		*p++
	}
	return n
}

func str2int(s []byte, p *int, bits uint, overflow *bool) int64 {
	limit := uint64(1)<<(bits-1) - 1
	if *p < len(s) && s[*p] == '-' {
		*p++
		v := str2uint(s, p, 64, overflow)
		if v > limit+1 {
			*overflow = true
			return -int64(limit) - 1
		}
		return -int64(v)
	}
	v := str2uint(s, p, 64, overflow)
	if v > limit {
		*overflow = true
		return int64(limit)
	}
	return int64(v)
}

func token(s []byte, p *int) ([]byte, bool) {
	t := bytes.IndexByte(s[*p:], '\t')
	if t < 0 {
		return nil, false
	}
	st := *p
	*p = st + t + 1
	return s[st : st+t], true
}

var errParse = errors.New("parse error")

// cStrtol is C strtol: value and bytes consumed.
func cStrtol(s []byte, base int) (int64, int) {
	i := 0
	for i < len(s) && (s[i] == ' ' || (s[i] >= '\t' && s[i] <= '\r')) {
		i++
	}
	neg := false
	if i < len(s) && (s[i] == '+' || s[i] == '-') {
		neg = s[i] == '-'
		i++
	}
	if (base == 0 || base == 16) && i+2 < len(s) && s[i] == '0' && (s[i+1]|0x20) == 'x' && isHexDigit(s[i+2]) {
		i += 2
		base = 16
	} else if base == 0 && i < len(s) && s[i] == '0' {
		base = 8
	} else if base == 0 {
		base = 10
	}
	st := i
	var v int64
	for i < len(s) {
		var d int
		c := s[i]
		switch {
		case c >= '0' && c <= '9':
			d = int(c - '0')
		case c >= 'a' && c <= 'z':
			d = int(c-'a') + 10
		case c >= 'A' && c <= 'Z':
			d = int(c-'A') + 10
		default:
			d = 99
		}
		if d >= base {
			break
		}
		v = v*int64(base) + int64(d)
		i++
	}
	if i == st {
		return 0, 0
	}
	if neg {
		v = -v
	}
	return v, i
}

// CStrtol is exported for the commands.
func CStrtol(s []byte, base int) (int64, int) { return cStrtol(s, base) }

func isHexDigit(c byte) bool {
	return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f') || (c >= 'A' && c <= 'F')
}

// cStrtod is C strtod on a prefix (value and bytes consumed).
func cStrtod(s []byte) (float64, int) {
	i := 0
	for i < len(s) && (s[i] == ' ' || (s[i] >= '\t' && s[i] <= '\r')) {
		i++
	}
	st := i
	j := i
	if j < len(s) && (s[j] == '+' || s[j] == '-') {
		j++
	}
	// inf / nan
	rest := bytes.ToLower(s[j:min(len(s), j+8)])
	if bytes.HasPrefix(rest, []byte("infinity")) || bytes.HasPrefix(rest, []byte("inf")) || bytes.HasPrefix(rest, []byte("nan")) {
		n := 3
		if bytes.HasPrefix(rest, []byte("infinity")) {
			n = 8
		}
		v, _ := strconv.ParseFloat(string(s[st:j+n]), 64)
		return v, j + n
	}
	digits := 0
	for j < len(s) && s[j] >= '0' && s[j] <= '9' {
		j++
		digits++
	}
	if j < len(s) && s[j] == '.' {
		j++
		for j < len(s) && s[j] >= '0' && s[j] <= '9' {
			j++
			digits++
		}
	}
	if digits == 0 {
		return 0, 0
	}
	if j < len(s) && (s[j] == 'e' || s[j] == 'E') {
		k := j + 1
		if k < len(s) && (s[k] == '+' || s[k] == '-') {
			k++
		}
		if k < len(s) && s[k] >= '0' && s[k] <= '9' {
			for k < len(s) && s[k] >= '0' && s[k] <= '9' {
				k++
			}
			j = k
		}
	}
	v, err := strconv.ParseFloat(string(s[st:j]), 64)
	if err != nil {
		if ne, ok := err.(*strconv.NumError); ok && ne.Err == strconv.ErrRange {
			return v, j
		}
	}
	return v, j
}

func parseSAMFlag(s []byte, p *int, ov *bool) uint16 {
	if *p >= len(s) {
		return 0
	}
	c := s[*p]
	switch {
	case c >= '1' && c <= '9':
		return uint16(str2uint(s, p, 16, ov))
	case c == '0':
		if *p+1 < len(s) && s[*p+1] == '\t' {
			*p++
			return 0
		}
		v, n := cStrtol(s[*p:], 0)
		if n == 0 {
			n = 1
		}
		*p += n
		if v > 65535 || v < 0 {
			*ov = true
			return 65535
		}
		return uint16(v)
	}
	return 0
}

// SAMParse1 is sam_parse1 for one line.
func SAMParse1(s []byte, h *Header, b *Record) error {
	perr := func(m string) error {
		Errorf("sam_parse1] %s", m)
		return errParse
	}
	ov := false
	p := 0
	*b = Record{Data: b.Data[:0]}
	qname, ok := token(s, &p)
	if !ok {
		return errParse
	}
	if len(qname) == 0 {
		Warn("sam_parse1] empty query name")
	}
	if len(qname)+1 > 255 {
		return perr("query name too long")
	}
	d := append(b.Data[:0], qname...)
	d = append(d, 0)
	ex := (4 - (len(d) & 3)) & 3
	for i := 0; i < ex; i++ {
		d = append(d, 0)
	}
	b.LExtranul = uint8(ex)
	b.LQname = uint16(len(qname) + 1 + ex)
	b.Flag = parseSAMFlag(s, &p, &ov)
	if p >= len(s) || s[p] != '\t' {
		return errParse
	}
	p++
	rname, ok := token(s, &p)
	if !ok {
		return errParse
	}
	name2id := func(n []byte) int32 {
		for i, t := range h.TargetName {
			if t == string(n) {
				return int32(i)
			}
		}
		return -1
	}
	if string(rname) != "*" {
		if len(h.TargetName) == 0 {
			return perr("no SQ lines present in the header")
		}
		b.Tid = name2id(rname)
		if b.Tid < 0 {
			Warn("sam_parse1] unrecognized reference name \"%s\"; treated as unmapped", rname)
		}
	} else {
		b.Tid = -1
	}
	b.Pos = int64(str2uint(s, &p, 62, &ov)) - 1
	if p >= len(s) || s[p] != '\t' {
		return errParse
	}
	p++
	if b.Pos < 0 && b.Tid >= 0 {
		Warn("sam_parse1] mapped query cannot have zero coordinate; treated as unmapped")
		b.Tid = -1
	}
	if b.Tid < 0 {
		b.Flag |= FUnmap
	}
	b.Qual = uint8(str2uint(s, &p, 8, &ov))
	if p >= len(s) || s[p] != '\t' {
		return errParse
	}
	p++
	var cigreflen int64
	if p < len(s) && s[p] != '*' {
		end := bytes.IndexByte(s[p:], '\t')
		if end < 0 {
			return errParse
		}
		end += p
		nc := 0
		for _, c := range s[p:end] {
			if !(c >= '0' && c <= '9') {
				nc++
			}
		}
		if nc == 0 {
			Errorf("parse_cigar] No CIGAR operations")
			return errParse
		}
		var rlen int64
		for i := 0; i < nc; i++ {
			st := p
			l := uint32(str2uint(s, &p, 28, &ov))
			if p == st || ov {
				Errorf("parse_cigar] CIGAR length invalid")
				return errParse
			}
			op := bytes.IndexByte([]byte(cigarStr), s[p])
			if op < 0 {
				Errorf("parse_cigar] Unrecognized CIGAR operator")
				return errParse
			}
			p++
			if cigarType(uint32(op))&2 != 0 {
				rlen += int64(l)
			}
			d = append(d, byte(l<<4|uint32(op)), byte((l<<4)>>8), byte((l<<4)>>16), byte((l<<4)>>24))
		}
		b.NCigar = uint32(nc)
		if p >= len(s) || s[p] != '\t' {
			return errParse
		}
		p++
		r := int64(1)
		if b.Flag&FUnmap == 0 {
			r = rlen
		}
		if r == 0 {
			r = 1
		}
		cigreflen = r
	} else {
		if b.Flag&FUnmap == 0 {
			Warn("sam_parse1] mapped query must have a CIGAR; treated as unmapped")
		}
		b.Flag |= FUnmap
		if _, ok := token(s, &p); !ok {
			return errParse
		}
		cigreflen = 1
	}
	if (int64(1)<<62)-1-cigreflen <= b.Pos {
		return perr("read ends beyond highest supported position")
	}
	b.Bin = uint16(Reg2Bin(b.Pos, b.Pos+cigreflen, 14, 5))
	rnext, ok := token(s, &p)
	if !ok {
		return errParse
	}
	switch string(rnext) {
	case "=":
		b.Mtid = b.Tid
	case "*":
		b.Mtid = -1
	default:
		b.Mtid = name2id(rnext)
		if b.Mtid < 0 {
			Warn("sam_parse1] unrecognized mate reference name \"%s\"; treated as unmapped", rnext)
		}
	}
	b.Mpos = int64(str2uint(s, &p, 62, &ov)) - 1
	if p >= len(s) || s[p] != '\t' {
		return errParse
	}
	p++
	if b.Mpos < 0 && b.Mtid >= 0 {
		Warn("sam_parse1] mapped mate cannot have zero coordinate; treated as unmapped")
		b.Mtid = -1
	}
	b.Isize = str2int(s, &p, 63, &ov)
	if p >= len(s) || s[p] != '\t' {
		return errParse
	}
	p++
	if ov {
		return perr("number outside allowed range")
	}
	seq, ok := token(s, &p)
	if !ok {
		return errParse
	}
	if string(seq) != "*" {
		b.LQseq = int32(len(seq))
		i := 0
		for ; i+1 < len(seq); i += 2 {
			d = append(d, nt16Table[seq[i]]<<4|nt16Table[seq[i+1]])
		}
		if i < len(seq) {
			d = append(d, nt16Table[seq[i]]<<4)
		}
	}
	lq := int(b.LQseq)
	if p < len(s) && s[p] == '*' && (p+1 >= len(s) || s[p+1] == '\t') {
		for i := 0; i < lq; i++ {
			d = append(d, 0xff)
		}
		p += 2
	} else {
		if len(s)-p < lq || !(p+lq >= len(s) || s[p+lq] == '\t') {
			return perr("SEQ and QUAL are of different length")
		}
		var uflow byte
		for _, c := range s[p : p+lq] {
			v := c - 33
			uflow |= v
			d = append(d, v)
		}
		if uflow&0x80 != 0 {
			return perr("invalid QUAL character")
		}
		p += lq + 1
	}
	if p > len(s) {
		p = len(s)
	}
	b.Data = d
	if AuxParse(s[p:], b, false, nil) != nil {
		return errParse
	}
	t2c := b.tag2cigar()
	if t2c == 1 {
		b.Bin = uint16(Reg2Bin(b.Pos, b.EndPos(), 14, 5))
	}
	if t2c == 0 {
		if b.LQseq != 0 && b.NCigar != 0 {
			_, ql := b.cigar2rqlens()
			if ql != int64(b.LQseq) {
				return perr("CIGAR and query sequence are of different length")
			}
		}
	} else if t2c < 0 {
		return errParse
	}
	return nil
}

// AuxParse is htslib's aux_parse: SAM aux fields appended to b; lenient
// skips fields it cannot read (FASTQ comments); whitelist keeps only those.
func AuxParse(s []byte, b *Record, lenient bool, whitelist map[uint16]bool) error {
	q := 0
	p := len(s)
	overflow := false
	isspace := func(c byte) bool { return c == ' ' || (c >= '\t' && c <= '\r') }
	at := func(i int) byte {
		if i < len(s) {
			return s[i]
		}
		return 0
	}
	skip := func() {
		for q < p && !isspace(s[q]) {
			q++
		}
		for q < p && isspace(s[q]) {
			q++
		}
	}
outer:
	for q < p {
		checkpoint := len(b.Data)
		fail := func(msg string) bool {
			if lenient {
				skip()
				b.Data = b.Data[:checkpoint]
				return true
			}
			Errorf("aux_parse] %s", msg)
			return false
		}
		if p-q < 5 {
			if lenient {
				break
			}
			Errorf("aux_parse] Incomplete aux field")
			return errParse
		}
		if s[q] < '!' || s[q+1] < '!' {
			if fail("invalid aux tag id") {
				continue outer
			}
			return errParse
		}
		if lenient && (s[q+2]|s[q+4]) != ':' {
			skip()
			continue
		}
		if whitelist != nil {
			tt := uint16(s[q])*256 + uint16(s[q+1])
			if !whitelist[tt] {
				for q < p && s[q] != '\t' {
					q++
				}
				continue
			}
		}
		b.Data = append(b.Data, s[q], s[q+1])
		q += 3
		ty := s[q]
		q += 2
		if ty != 'Z' && ty != 'H' && at(q) <= '\t' {
			if fail("incomplete aux field") {
				continue outer
			}
			return errParse
		}
		switch ty {
		case 'A', 'a', 'c', 'C':
			b.Data = append(b.Data, 'A', at(q))
			q++
		case 'i', 'I':
			if at(q) == '-' {
				x := int32(str2int(s, &q, 32, &overflow))
				switch {
				case x >= -128:
					b.Data = append(b.Data, 'c', byte(int8(x)))
				case x >= -32768:
					v := uint16(int16(x))
					b.Data = append(b.Data, 's', byte(v), byte(v>>8))
				default:
					v := uint32(x)
					b.Data = append(b.Data, 'i', byte(v), byte(v>>8), byte(v>>16), byte(v>>24))
				}
			} else {
				x := uint32(str2uint(s, &q, 32, &overflow))
				switch {
				case x <= 255:
					b.Data = append(b.Data, 'C', byte(x))
				case x <= 65535:
					b.Data = append(b.Data, 'S', byte(x), byte(x>>8))
				default:
					b.Data = append(b.Data, 'I', byte(x), byte(x>>8), byte(x>>16), byte(x>>24))
				}
			}
		case 'f', 'd':
			st := q
			if st > p {
				st = p
			}
			v, n := cStrtod(s[st:])
			q = st + n
			if ty == 'f' {
				u := mathFloat32bits(float32(v))
				b.Data = append(b.Data, 'f', byte(u), byte(u>>8), byte(u>>16), byte(u>>24))
			} else {
				u := mathFloat64bits(v)
				b.Data = append(b.Data, 'd')
				for k := 0; k < 8; k++ {
					b.Data = append(b.Data, byte(u>>(8*k)))
				}
			}
		case 'Z', 'H':
			st := q
			if st > p {
				st = p
			}
			end := p
			for i := st; i < p; i++ {
				if s[i] == '\t' || s[i] == 0 {
					end = i
					break
				}
			}
			if ty == 'H' && (end-st)&1 != 0 {
				if fail("hex field does not have an even number of digits") {
					continue outer
				}
				return errParse
			}
			b.Data = append(b.Data, ty)
			b.Data = append(b.Data, s[st:end]...)
			b.Data = append(b.Data, 0)
			q = end
		case 'B':
			sub := at(q)
			q++
			if c := at(q); c != 0 && c != ',' && c != '\t' {
				if fail("B aux field type not followed by ','") {
					continue outer
				}
				return errParse
			}
			if parseBVals(sub, s, &q, b, &overflow) != nil {
				return errParse
			}
		default:
			if fail("unrecognized type") {
				continue outer
			}
			return errParse
		}
		for q < p && s[q] > '\t' {
			q++
		}
		q++
	}
	if !lenient && overflow {
		Errorf("aux_parse] numeric value out of allowed range")
		return errParse
	}
	return nil
}

func parseBVals(ty byte, s []byte, q *int, b *Record, overflow *bool) error {
	switch ty {
	case 'c', 'C', 's', 'S', 'i', 'I', 'f':
	default:
		Errorf("sam_parse_B_vals] unrecognized type B:%c", ty)
		return errParse
	}
	end := bytes.IndexByte(s[*q:], '\t')
	if end < 0 {
		end = len(s)
	} else {
		end += *q
	}
	n := bytes.Count(s[*q:end], []byte{','})
	b.Data = append(b.Data, 'B', ty, byte(n), byte(n>>8), byte(n>>16), byte(n>>24))
	p := *q
	for i := 0; i < n; i++ {
		p++
		switch ty {
		case 'c':
			b.Data = append(b.Data, byte(int8(str2int(s, &p, 8, overflow))))
		case 'C':
			b.Data = append(b.Data, byte(str2uint(s, &p, 8, overflow)))
		case 's':
			v := uint16(int16(str2int(s, &p, 16, overflow)))
			b.Data = append(b.Data, byte(v), byte(v>>8))
		case 'S':
			v := uint16(str2uint(s, &p, 16, overflow))
			b.Data = append(b.Data, byte(v), byte(v>>8))
		case 'i':
			v := uint32(int32(str2int(s, &p, 32, overflow)))
			b.Data = append(b.Data, byte(v), byte(v>>8), byte(v>>16), byte(v>>24))
		case 'I':
			v := uint32(str2uint(s, &p, 32, overflow))
			b.Data = append(b.Data, byte(v), byte(v>>8), byte(v>>16), byte(v>>24))
		default:
			v, k := cStrtod(s[p:])
			p += k
			u := mathFloat32bits(float32(v))
			b.Data = append(b.Data, byte(u), byte(u>>8), byte(u>>16), byte(u>>24))
		}
		for p < end && s[p] != ',' {
			p++
		}
	}
	*q = p
	return nil
}
