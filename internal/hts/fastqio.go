package hts

import (
	"bufio"
	"fmt"
	"io"
	"os"
	"regexp"
)

const seqNT16 = "=ACMGRSVTWYHKDBN"
const seqNT16Comp = "!TGKCYSBAWRDMHVN"

// FqOut is one FASTQ/FASTA output with htslib's fastq_state options
// (sam.c fastq_format1).
type FqOut struct {
	w      *bufio.Writer
	f      *os.File
	bg     *BGZFWriter
	NPre   byte
	RNum   bool
	Casava bool
	BC     [2]byte
	UMI    [][2]byte
	Aux    bool
	Tags   map[uint16]bool
	line   []byte
}

// OpenFqOut opens path ("-" stdout); level >= 0 writes BGZF.
func OpenFqOut(path string, npre byte, level int, compress bool, threads int) (*FqOut, error) {
	var f *os.File
	if path == "-" {
		f = os.Stdout
	} else {
		var err error
		if f, err = os.Create(path); err != nil {
			return nil, err
		}
	}
	o := &FqOut{f: f, w: bufio.NewWriterSize(f, 1<<18), NPre: npre, BC: [2]byte{'B', 'C'}}
	if compress {
		o.bg = NewBGZFWriter(o.w, level, threads)
	}
	return o, nil
}

// SetAux is FASTQ_OPT_AUX: nil (or "1") for every tag, else a list.
func (o *FqOut) SetAux(list []byte) {
	o.Aux = true
	if list != nil && string(list) != "1" {
		if o.Tags == nil {
			o.Tags = map[uint16]bool{}
		}
		c := func(k int) byte {
			if k < len(list) {
				return list[k]
			}
			return 0
		}
		for i := 0; i+3 <= len(list)+1; i += 3 {
			if c(i) == ',' || c(i+1) == ',' || !(c(i+2) == ',' || c(i+2) == 0) {
				e := i + 3
				if e > len(list) {
					e = len(list)
				}
				Warn("fastq_state_set] Bad tag format '%s'; skipping option", list[i:e])
				break
			}
			o.Tags[uint16(c(i))*256+uint16(c(i+1))] = true
		}
	}
}

// ParseUMITags is FASTQ_OPT_UMI's tag list.
func ParseUMITags(list []byte) [][2]byte {
	bc := list
	if list == nil || string(list) == "1" {
		bc = []byte("RX")
	}
	var out [][2]byte
	p := 0
	bad := false
	for p < len(bc) && len(out) < 5 {
		c0 := bc[p]
		var c1 byte
		if p+1 < len(bc) {
			c1 = bc[p+1]
		}
		if !isAlpha(c0) || !(isAlpha(c1) || (c1 >= '0' && c1 <= '9')) {
			bad = true
			break
		}
		out = append(out, [2]byte{c0, c1})
		p += 2
		if p < len(bc) && bc[p] != ',' {
			bad = true
			break
		}
		if p < len(bc) {
			p++
		}
	}
	if bad {
		Warn("fastq_state_set] Bad UMI tag list '%s'", list)
	}
	return out
}

// Write is sam_write1 to a FASTQ/FASTA file.
func (o *FqOut) Write(b *Record) error {
	s, err := o.format1(b, o.line[:0])
	o.line = s
	if err != nil {
		return err
	}
	if o.bg != nil {
		if err := o.bg.FlushTry(len(s)); err != nil {
			return err
		}
		_, err = o.bg.Write(s)
		return err
	}
	_, err = o.w.Write(s)
	return err
}

// Close flushes and closes.
func (o *FqOut) Close() error {
	var err error
	if o.bg != nil {
		err = o.bg.Close()
	}
	if e := o.w.Flush(); err == nil {
		err = e
	}
	if o.f != os.Stdout {
		if e := o.f.Close(); err == nil {
			err = e
		}
	}
	return err
}

func zString(d []byte, from int) []byte {
	for i := from; i < len(d); i++ {
		if d[i] == 0 {
			return d[from:i]
		}
	}
	if from > len(d) {
		return nil
	}
	return d[from:]
}

func (o *FqOut) format1(b *Record, s []byte) ([]byte, error) {
	flag := b.Flag
	ln := int(b.LQseq)
	if ln < 0 {
		ln = 0
	}
	s = append(s, o.NPre)
	s = append(s, b.Qname()...)
	if len(o.UMI) > 0 {
		l := len(s)
		at := func(i int) byte {
			if i < len(s) {
				return s[i]
			}
			return 0
		}
		for l > 0 && at(l) != ':' && at(l) != '#' {
			l--
		}
		var plex []byte
		if at(l) == '#' && len(s)-l < 255 {
			plex = append(plex, s[l:]...)
			s = s[:l]
		}
		bc := -1
		for _, t := range o.UMI {
			if bc = b.AuxFind(string(t[:])); bc >= 0 {
				break
			}
		}
		if bc >= 0 && b.Data[bc] == 'Z' {
			s = append(s, ':')
			for _, c := range zString(b.Data, bc+1) {
				if isAlpha(c) {
					if c >= 'a' {
						c -= 32
					}
					s = append(s, c)
				} else {
					s = append(s, '+')
				}
			}
		}
		s = append(s, plex...)
	}
	if o.RNum && flag&FPaired != 0 {
		switch flag & (FRead1 | FRead2) {
		case FRead1:
			s = append(s, "/1"...)
		case FRead2:
			s = append(s, "/2"...)
		}
	}
	if o.Casava {
		rnum := 0
		if flag&FRead1 != 0 {
			rnum = 1
		} else if flag&FRead2 != 0 {
			rnum = 2
		}
		filt := byte('N')
		if flag&FQCFail != 0 {
			filt = 'Y'
		}
		s = append(s, fmt.Sprintf(" %d:%c:0:", rnum, filt)...)
		bc := b.AuxFind(string(o.BC[:]))
		if bc >= 0 {
			v := zString(b.Data, bc+1)
			s = append(s, v...)
			var first byte
			if bc+1 < len(b.Data) {
				first = b.Data[bc+1]
			}
			if b.Data[bc] != 'Z' || !isAlpha(first) {
				Warn("fastq_format1] BC tag starts with non-sequence base; using '0'")
				strlenBC := 1 + len(v)
				if strlenBC >= 2 {
					s = s[:len(s)-(strlenBC-2)]
				} else {
					s = append(s, 0)
				}
				if len(s) > 0 {
					s[len(s)-1] = '0'
				}
			} else {
				st := len(s) - len(v)
				for i := st; i < len(s); i++ {
					c := s[i]
					if !isAlpha(c) {
						s[i] = '+'
					} else if c >= 'a' {
						s[i] = c - 32
					}
				}
			}
		} else {
			s = append(s, '0')
		}
	}
	if o.Aux {
		end := len(b.Data)
		k := b.auxOff()
		for end-k >= 4 {
			tt := uint16(b.Data[k])*256 + uint16(b.Data[k+1])
			if o.Tags == nil || o.Tags[tt] {
				s = append(s, '\t')
				var n int
				var err error
				s, n, err = appendAux1(s, b.Data, k, end)
				if err != nil {
					return s, err
				}
				k = n
			} else {
				n := skipAux(b.Data, k+2, end)
				if n < 0 {
					break
				}
				k = n
			}
		}
	}
	s = append(s, '\n')
	so := b.seqOff()
	base := func(i int) byte { return (b.Data[so+(i>>1)] >> ((^i & 1) << 2)) & 0xf }
	if flag&FReverse != 0 {
		for i := ln - 1; i >= 0; i-- {
			s = append(s, seqNT16Comp[base(i)])
		}
	} else {
		for i := 0; i < ln; i++ {
			s = append(s, seqNT16[base(i)])
		}
	}
	if o.NPre == '@' {
		s = append(s, "\n+\n"...)
		qo := b.qualOff()
		q := b.Data[qo : qo+ln]
		if ln > 0 && q[0] == 0xff {
			for i := 0; i < ln; i++ {
				s = append(s, 'B')
			}
		} else if flag&FReverse != 0 {
			for i := ln - 1; i >= 0; i-- {
				s = append(s, q[i]+33)
			}
		} else {
			for i := 0; i < ln; i++ {
				s = append(s, q[i]+33)
			}
		}
	}
	s = append(s, '\n')
	return s, nil
}

// FastqIn is one FASTQ (or FASTA) input with htslib's fastq_state options
// (sam.c fastq_parse1).
type FastqIn struct {
	lines    *Lines
	closer   io.Closer
	Kind     Kind
	npre     byte
	Casava   bool
	Aux      bool
	Tags     map[uint16]bool
	BC       [2]byte
	UMI      [][2]byte
	SRANames bool
	re       *regexp.Regexp
	name     []byte
	line     []byte
	pending  []byte
	havePend bool
	faEOF    bool
}

// FqEOF and FqBad are FastqIn.Read's results besides success.
const (
	FqOK = iota
	FqEOF
	FqBad
)

// OpenFastqIn opens a FASTQ input.
func OpenFastqIn(path string) (*FastqIn, error) {
	kind, lines, c, err := OpenText(path)
	if err != nil {
		return nil, err
	}
	np := byte('@')
	if kind == KindFASTA {
		np = '>'
	}
	return &FastqIn{lines: lines, closer: c, Kind: kind, npre: np, BC: [2]byte{'B', 'C'},
		re: regexp.MustCompilePOSIX(`^[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:([^:#/]+)`)}, nil
}

// Close releases the input.
func (f *FastqIn) Close() error {
	if f.closer != nil {
		return f.closer.Close()
	}
	return nil
}

func (f *FastqIn) getline() (bool, error) {
	l, ok, err := f.lines.Getline(f.line)
	f.line = l
	return ok, err
}

// Read is fastq_parse1.
func (f *FastqIn) Read(b *Record) int {
	if f.Kind != KindFASTQ && f.Kind != KindFASTA && f.Kind != KindEmpty {
		return FqBad
	}
	fasta := f.Kind == KindFASTA
	if fasta && f.havePend {
		f.name = append(f.name[:0], f.pending...)
		f.havePend = false
	} else {
		if fasta && f.faEOF {
			return FqEOF
		}
		ok, err := f.getline()
		if err != nil {
			return FqBad
		}
		if !ok {
			return FqEOF
		}
		f.name = append(f.name[:0], f.line...)
	}
	if len(f.name) == 0 || f.name[0] != f.npre {
		return FqBad
	}
	isspace := func(c byte) bool { return c == ' ' || (c >= '\t' && c <= '\r') }
	nameStart := 1
	i := 0
	if f.SRANames {
		cp := -1
		for k, c := range f.name {
			if c == ' ' || c == '\t' {
				cp = k
				break
			}
		}
		if cp >= 0 {
			for cp < len(f.name) && (f.name[cp] == ' ' || f.name[cp] == '\t') {
				cp++
			}
			cp--
			f.name[cp] = '@'
			i = cp
			nameStart = cp + 1
		}
	}
	l := len(f.name)
	for i < l && !isspace(f.name[i]) {
		i++
	}
	nameL := l
	if i < l {
		nameL = i
		i++
	}
	for i < l && isspace(f.name[i]) {
		i++
	}
	comment := append([]byte{}, f.name[i:]...)
	var seq []byte
	for {
		ok, err := f.getline()
		if err != nil {
			return FqBad
		}
		if !ok {
			if !fasta {
				return FqBad
			}
			f.faEOF = true
			break
		}
		var c byte
		if len(f.line) > 0 {
			c = f.line[0]
		}
		stop := byte('+')
		if fasta {
			stop = '>'
		}
		if c == stop {
			if fasta {
				f.pending = append(f.pending[:0], f.line...)
				f.havePend = true
			}
			break
		}
		seq = append(seq, f.line...)
	}
	var qual []byte
	if !fasta {
		rem := len(seq)
		for {
			ok, err := f.getline()
			if err != nil || !ok {
				return FqBad
			}
			if len(f.line) > rem {
				return FqBad
			}
			qual = append(qual, f.line...)
			rem -= len(f.line)
			if rem == 0 {
				break
			}
		}
		for k := range qual {
			qual[k] -= '!'
		}
	}
	flag := uint16(FUnmap)
	pflag := uint16(FMUnmap | FPaired)
	if nameL > 2 && f.name[nameL-2] == '/' && f.name[nameL-1] >= '0' && f.name[nameL-1] <= '9' {
		switch f.name[nameL-1] {
		case '1':
			flag |= FRead1 | pflag
		case '2':
			flag |= FRead2 | pflag
		default:
			flag |= FRead1 | FRead2 | pflag
		}
		nameL -= 2
	}
	ns := nameStart
	if ns > nameL {
		ns = nameL
	}
	name := append([]byte{}, f.name[ns:nameL]...)
	var umi []byte
	if len(f.UMI) > 0 {
		full := f.name[:nameL]
		if m := f.re.FindSubmatchIndex(full); m != nil && m[0] >= 0 && m[2] >= 0 {
			so, eo := m[2], m[3]
			if eo-so > 255 {
				Errorf("fastq_parse1] SAM read name is too long")
				return FqBad
			}
			for _, c := range full[so:eo] {
				if isAlpha(c) {
					umi = append(umi, c)
				} else {
					umi = append(umi, '-')
				}
			}
			if eo-so > 0 {
				umi = append(umi, 0)
				nl := so
				if nl > 0 && full[nl-1] == ':' {
					nl--
				}
				nn := append(append([]byte{}, full[:nl]...), full[eo:]...)
				if nameStart <= len(nn) {
					name = nn[nameStart:]
				} else {
					name = nil
				}
			}
		}
	}
	lqn := len(name)
	qn := name
	if lqn == 0 {
		lqn = 1
		qn = []byte("*")
	}
	if lqn > 254 {
		Errorf("bam_set1] Query name too long")
		return FqBad
	}
	nuls := 4 - lqn%4
	*b = Record{Tid: -1, Pos: -1, Mtid: -1, Mpos: -1, Data: b.Data[:0]}
	b.Bin = uint16(Reg2Bin(-1, 0, 14, 5))
	b.Flag = flag
	b.LExtranul = uint8(nuls - 1)
	b.LQname = uint16(lqn + nuls)
	b.Data = append(b.Data, qn...)
	for k := 0; k < nuls; k++ {
		b.Data = append(b.Data, 0)
	}
	b.LQseq = int32(len(seq))
	k := 0
	for ; k+1 < len(seq); k += 2 {
		b.Data = append(b.Data, nt16Table[seq[k]]<<4|nt16Table[seq[k+1]])
	}
	if k < len(seq) {
		b.Data = append(b.Data, nt16Table[seq[k]]<<4)
	}
	if qual != nil || !fasta {
		b.Data = append(b.Data, qual...)
	} else {
		for k := 0; k < len(seq); k++ {
			b.Data = append(b.Data, 0xff)
		}
	}
	ok := true
	if len(umi) > 0 {
		b.AuxAppend(string(f.UMI[0][:]), 'Z', umi)
	}
	barcodeLen := 0
	kc := comment
	if f.Casava && len(kc) > 6 && (kc[1]|kc[3]) == ':' && kc[0] >= '0' && kc[0] <= '9' {
		v, n := cStrtol(kc[4:], 10)
		endp := 4 + n
		if v >= 0 && n > 0 && endp < len(kc) && kc[endp] == ':' {
			switch kc[0] {
			case '1':
				b.Flag |= FRead1 | pflag
			case '2':
				b.Flag |= FRead2 | pflag
			default:
				b.Flag |= FRead1 | FRead2 | pflag
			}
			if kc[2] == 'Y' {
				b.Flag |= FQCFail
			}
			if !(endp+1 < len(kc) && kc[endp+1] >= '0' && kc[endp+1] <= '9') {
				bst := endp + 1
				j := bst
				for j < len(kc) && !isspace(kc[j]) {
					j++
				}
				var val []byte
				if bst < len(kc) {
					val = append(val, kc[bst:j]...)
				}
				val = append(val, 0)
				barcodeLen = j + 1 - bst
				if j < len(kc) {
					kc[j] = 0
				}
				b.AuxAppend(string(f.BC[:]), 'Z', val)
			}
		}
	}
	if f.Aux {
		st := barcodeLen
		if st > len(kc) {
			st = len(kc)
		}
		if AuxParse(kc[st:], b, true, f.Tags) != nil {
			ok = false
		}
	}
	if !ok {
		return FqBad
	}
	return FqOK
}
