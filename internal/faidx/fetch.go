package faidx

import (
	"encoding/binary"
	"errors"
	"io"
	"os"
	"strings"

	"github.com/gecube/hts-ports/go/internal/hts"
)

// Faidx is an opened indexed FASTA/FASTQ (faidx_t).
type Faidx struct {
	*Index
	f    *os.File
	comp int
	bg   *hts.BGZFReader
	gzi  []gziEntry
}

// Load is fai_load3_format with FAI_CREATE: it reads fn.fai (and fn.gzi for
// BGZF input), building them when missing.
func Load(fn, fnfai, fngzi string, format int) (*Faidx, error) {
	file := "FASTA"
	if format != FormatFASTA {
		file = "FASTQ"
	}
	if fnfai == "" {
		fnfai = fn + ".fai"
	}
	if fngzi == "" {
		fngzi = fn + ".gzi"
	}
	_, faiErr := os.Stat(fnfai)
	need := false
	if faiErr == nil {
		f, err := os.Open(fn)
		if err != nil {
			logf("E", "fai_load3_core", "Failed to open %s file %s", file, fn)
			return nil, err
		}
		comp := detect(f)
		f.Close()
		if comp == bgzfFile {
			if _, err := os.Stat(fngzi); err != nil {
				if !os.IsNotExist(err) {
					logf("E", "fai_load3_core", "Failed to open %s index %s: %v", file, fngzi, err)
					return nil, err
				}
				need = true
			}
		}
	} else if !os.IsNotExist(faiErr) {
		logf("E", "fai_load3_core", "Failed to open %s index %s: %v", file, fnfai, faiErr)
		return nil, faiErr
	}
	if faiErr != nil || need {
		if err := Build(fn, fnfai, fngzi); err != nil {
			return nil, err
		}
	}
	idx, err := ReadFai(fnfai, format)
	if err != nil {
		logf("E", "fai_load3_core", "Failed to read %s index %s", file, fnfai)
		return nil, err
	}
	fx := &Faidx{Index: idx}
	fx.f, err = os.Open(fn)
	if err != nil {
		logf("E", "fai_load3_core", "Failed to open %s file %s", file, fn)
		return nil, err
	}
	fx.comp = detect(fx.f)
	if fx.comp != plainFile {
		data, err := os.ReadFile(fngzi)
		if err != nil || len(data) < 8 {
			logf("E", "fai_load3_core", "Failed to load .gzi index: %s", fngzi)
			return nil, errors.New("gzi")
		}
		n := binary.LittleEndian.Uint64(data)
		if uint64(len(data)-8)/16 < n {
			logf("E", "fai_load3_core", "Failed to load .gzi index: %s", fngzi)
			return nil, errors.New("gzi")
		}
		fx.gzi = []gziEntry{{0, 0}}
		for i := uint64(0); i < n; i++ {
			p := 8 + 16*i
			fx.gzi = append(fx.gzi, gziEntry{binary.LittleEndian.Uint64(data[p:]), binary.LittleEndian.Uint64(data[p+8:])})
		}
		if fx.comp == bgzfFile {
			fx.bg = hts.NewBGZFReader(fx.f, fx.f, 0)
		}
	}
	return fx, nil
}

// Close releases the file.
func (fx *Faidx) Close() {
	if fx.bg != nil {
		fx.bg.Close()
	}
	fx.f.Close()
}

// reader reads the uncompressed stream from an offset set by useek.
type reader struct {
	fx  *Faidx
	pos int64
}

// useek is bgzf_useek: false when the offset cannot be reached.
func (fx *Faidx) useek(uoff uint64) (*reader, bool) {
	r := &reader{fx: fx, pos: int64(uoff)}
	if fx.comp == plainFile {
		return r, true
	}
	if fx.comp != bgzfFile {
		return nil, false // gzip: BGZF_ERR_MISUSE
	}
	// Binary search for the last block starting at or before uoff.
	lo, hi := 0, len(fx.gzi)-1
	for lo <= hi {
		i := lo + (hi-lo)/2
		if uoff < fx.gzi[i].uaddr {
			hi = i - 1
		} else {
			lo = i + 1
		}
	}
	i := max(lo-1, 0)
	e := fx.gzi[i]
	if err := fx.bg.Seek(e.caddr << 16); err != nil {
		return nil, false
	}
	off := uoff - e.uaddr
	if off > 0 {
		if off > uint64(fx.bg.BlockLen()) {
			return nil, false
		}
		if err := fx.bg.Seek(e.caddr<<16 | off); err != nil {
			return nil, false
		}
	}
	return r, true
}

// read is bgzf_read_small: the number of bytes read (short at the end).
func (r *reader) read(p []byte) int {
	if r.fx.comp == plainFile {
		n, _ := r.fx.f.ReadAt(p, r.pos)
		r.pos += int64(n)
		return n
	}
	n, _ := io.ReadFull(r.fx.bg, p)
	return n
}

// retrieve is fai_retrieve: the bases of [beg, end), len -1 on error.
func (fx *Faidx) retrieve(e *Entry, offset uint64, beg, end int64) ([]byte, int64) {
	if e.LineBlen <= 0 {
		logf("E", "fai_retrieve", "Invalid line length in index: %d", e.LineBlen)
		return nil, -1
	}
	lineLen := e.LineBlen + uint64(e.LineExtra)
	blen := e.LineBlen
	ub, ue := uint64(beg), uint64(end)
	r, ok := fx.useek(offset + ub/blen*lineLen + ub%blen)
	if !ok {
		logf("E", "fai_retrieve", "Failed to retrieve block. (Seeking in a compressed, .gzi unindexed, file?)")
		return nil, -1
	}
	remaining := int64(ue - ub)
	firstBlen := int64(blen - ub%blen)
	fail := func(n int) ([]byte, int64) {
		if n == 0 {
			logf("E", "fai_retrieve", "Failed to retrieve block: unexpected end of file")
		} else {
			logf("E", "fai_retrieve", "Failed to retrieve block: error reading file")
		}
		return nil, -1
	}
	if remaining <= firstBlen {
		buf := make([]byte, remaining)
		if n := r.read(buf); int64(n) < remaining {
			return fail(n)
		}
		return buf, remaining
	}
	buf := make([]byte, 0, remaining+int64(lineLen))
	tmp := make([]byte, lineLen)
	firstLen := int64(lineLen - ub%blen)
	t := tmp[:firstLen]
	if n := r.read(t); int64(n) < firstLen {
		return fail(n)
	}
	buf = append(buf, t[:firstBlen]...)
	remaining -= firstBlen
	for remaining > int64(blen) {
		if n := r.read(tmp); uint64(n) < lineLen {
			return fail(n)
		}
		buf = append(buf, tmp[:blen]...)
		remaining -= int64(blen)
	}
	if remaining > 0 {
		t := tmp[:remaining]
		if n := r.read(t); int64(n) < remaining {
			return fail(n)
		}
		buf = append(buf, t...)
	}
	return buf, int64(ue - ub)
}

// getVal is fai_get_val: the entry and the clamped range; ok false when the
// region does not parse (len -2).
func (fx *Faidx) getVal(region string) (e *Entry, beg, end int64, ok bool) {
	tid, b, en, parsed := ParseRegion(region, fx.Lookup)
	if !parsed {
		logf("W", "fai_get_val", "Reference %s not found in FASTA file, returning empty sequence", region)
		return nil, 0, 0, false
	}
	e = &fx.Entries[tid]
	l := int64(e.Len)
	if b >= l {
		b = l
	}
	if en >= l {
		en = l
	}
	if b > en {
		b = en
	}
	return e, b, en, true
}

// LineLength is fai_line_length.
func (fx *Faidx) LineLength(region string) int64 {
	e, _, _, ok := fx.getVal(region)
	if !ok || e.LineBlen > uint64(posMax) {
		return -1
	}
	return int64(e.LineBlen)
}

// Fetch is fai_fetch64 (qual false) or fai_fetchqual64 (qual true): the
// sequence and its length; -2 when the region is not found, -1 on error.
func (fx *Faidx) Fetch(region string, qual bool) ([]byte, int64) {
	e, beg, end, ok := fx.getVal(region)
	if !ok {
		return nil, -2
	}
	off := e.SeqOffset
	if qual {
		off = e.QualOffset
	}
	return fx.retrieve(e, off, beg, end)
}

// ParseRegion is hts_parse_region(s, ..., flags 0): names looked up with
// getid (-1 unknown). It returns the tid and the 0-based half-open range.
func ParseRegion(s string, getid func(string) int) (tid int, beg, end int64, ok bool) {
	sLen := len(s)
	colon := -1
	quoted := 0
	if sLen > 0 && s[0] == '{' {
		cl := strings.IndexByte(s, '}')
		if cl < 0 {
			logf("E", "hts_parse_region", "Mismatching braces in \"%s\"", s)
			return -1, 0, 0, false
		}
		if cl+1 < len(s) && s[cl+1] == ':' {
			colon = cl // index in s[1:]
		}
		quoted = 1
		s = s[1:]
		sLen--
	} else {
		colon = strings.LastIndexByte(s, ':')
	}
	if colon < 0 {
		tid = getid(s[:sLen-quoted])
		return tid, 0, posMax, tid >= 0
	}
	if quoted == 0 {
		if tid = getid(s); tid >= 0 {
			if getid(s[:colon]) >= 0 {
				logf("E", "hts_parse_region", "Range is ambiguous. Use {%s} or {%s}%s instead", s, s[:colon], s[colon:])
				return -1, 0, 0, false
			}
			return tid, 0, posMax, true
		}
	}
	tid = getid(s[:colon-quoted])
	if tid < 0 {
		return tid, 0, 0, false
	}
	rest := s[colon+1:]
	v, stop := parseDecimal(rest)
	beg = v - 1
	hy := rest[stop:]
	if beg < 0 {
		if beg != -1 && len(hy) > 0 && hy[0] == '-' && len(rest) > 0 {
			logf("E", "hts_parse_region", "Coordinates must be > 0")
			return tid, 0, 0, false
		}
		if len(hy) == 0 || isDigitB(hy[0]) || hy[0] == ',' {
			if beg == -1 {
				end = posMax
			} else {
				end = -(beg + 1)
			}
			return tid, 0, end, true
		} else if beg < -1 {
			logf("E", "hts_parse_region", "Unexpected string \"%s\" after region", hy)
			return tid, 0, 0, false
		}
	}
	if len(hy) == 0 {
		end = posMax
	} else if hy[0] == '-' {
		v2, stop2 := parseDecimal(hy[1:])
		end = v2
		after := hy[1:][stop2:]
		if len(after) > 0 && after[0] != ',' {
			logf("E", "hts_parse_region", "Unexpected string \"%s\" after region", after)
			return tid, 0, 0, false
		}
	} else {
		logf("E", "hts_parse_region", "Unexpected string \"%s\" after region", hy)
		return tid, 0, 0, false
	}
	if end == 0 {
		end = posMax
	}
	if beg >= end {
		return tid, beg, end, false
	}
	return tid, beg, end, true
}

func isDigitB(c byte) bool { return c >= '0' && c <= '9' }

// parseDecimal is hts_parse_decimal with HTS_PARSE_THOUSANDS_SEP; it
// returns the value and where parsing stopped (0 when there were no digits).
func parseDecimal(str string) (int64, int) {
	var n uint64
	digits, decimals, e := 0, 0, 0
	sign := byte('+')
	i := 0
	for i < len(str) && isSpaceC(int(str[i])) {
		i++
	}
	s := i
	if s < len(str) && (str[s] == '+' || str[s] == '-') {
		sign = str[s]
		s++
	}
	for s < len(str) {
		if isDigitB(str[s]) {
			digits++
			n = 10*n + uint64(str[s]-'0')
			s++
		} else if str[s] == ',' {
			s++
		} else {
			break
		}
	}
	if s < len(str) && str[s] == '.' {
		s++
		for s < len(str) && isDigitB(str[s]) {
			decimals++
			digits++
			n = 10*n + uint64(str[s]-'0')
			s++
		}
	}
	if s < len(str) {
		switch str[s] {
		case 'e', 'E':
			s++
			esign := byte('+')
			if s < len(str) && (str[s] == '+' || str[s] == '-') {
				esign = str[s]
				s++
			}
			for s < len(str) && isDigitB(str[s]) {
				e = int(10*uint64(e) + uint64(str[s]-'0'))
				s++
			}
			if esign == '-' {
				e = -e
			}
		case 'k', 'K':
			e += 3
			s++
		case 'm', 'M':
			e += 6
			s++
		case 'g', 'G':
			e += 9
			s++
		}
	}
	e -= decimals
	for e > 0 && n != 0 {
		n *= 10
		e--
	}
	for e < 0 && n != 0 {
		n /= 10
		e++
	}
	end := s
	if digits == 0 {
		end = 0
	}
	if sign == '+' {
		return int64(n), end
	}
	return -int64(n), end
}
