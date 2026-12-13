package vcf

import (
	"bytes"
	"encoding/binary"
	"fmt"
	"math"
	"os"
	"strconv"

	"github.com/gecube/samtools-go/internal/expr"
	"github.com/gecube/samtools-go/internal/hts"
)

func Warnf(format string, a ...any)  { fmt.Fprintf(os.Stderr, format+"\n", a...) }
func Errorf(format string, a ...any) { fmt.Fprintf(os.Stderr, format+"\n", a...) }

var warnedOnce = map[string]bool{}

func warnOnce(key, format string, a ...any) {
	if warnedOnce[key] {
		return
	}
	warnedOnce[key] = true
	Warnf(format, a...)
}

// str2int is hts_str2int with 64 bits: value, end, overflow.
func str2int(s []byte, i int) (int64, int, bool) {
	at := func(j int) byte {
		if j < len(s) {
			return s[j]
		}
		return 0
	}
	v := i
	neg := false
	if at(v) == '-' {
		neg = true
		v++
	} else if at(v) == '+' {
		v++
	}
	var n uint64
	start := v
	limit := uint64(1<<63 - 1)
	if neg {
		limit = 1 << 63
	}
	over := false
	for at(v) >= '0' && at(v) <= '9' {
		d := uint64(at(v) - '0')
		if n < limit/10 || n == limit/10 && d <= limit%10 {
			n = n*10 + d
			v++
		} else {
			for at(v) >= '0' && at(v) <= '9' {
				v++
			}
			n = limit
			over = true
			break
		}
	}
	if v == start {
		return 0, i, false
	}
	if neg {
		return -int64(n), v, over
	}
	return int64(n), v, over
}

// str2uint is hts_str2uint with the given bits.
func str2uint(s []byte, i, bits int) (uint64, int, bool) {
	at := func(j int) byte {
		if j < len(s) {
			return s[j]
		}
		return 0
	}
	v := i
	if at(v) == '+' {
		v++
	}
	limit := uint64(1)<<uint(bits) - 1
	var n uint64
	over := false
	for at(v) >= '0' && at(v) <= '9' {
		d := uint64(at(v) - '0')
		if n < limit/10 || n == limit/10 && d <= limit%10 {
			n = n*10 + d
			v++
		} else {
			for at(v) >= '0' && at(v) <= '9' {
				v++
			}
			n = limit
			over = true
			break
		}
	}
	return n, v, over
}

func strtodB(s []byte, i int) (float64, int) { return expr.Strtod(string(s), i) }

func f32bits(d float64) uint32 { return math.Float32bits(float32(d)) }

// ParseLine is vcf_parse: one VCF data line (no newline) into r. The header
// may gain dummy lines for undefined contigs/tags, as htslib's does.
func (h *Header) ParseLine(line []byte, r *Record) error {
	r.Reset()
	fields := 0
	next := func(p int) (int, int) { // returns [p, q) of the next tab-separated field
		q := bytes.IndexByte(line[p:], '\t')
		if q < 0 {
			return p, len(line)
		}
		return p, p + q
	}
	p := 0
	// CHROM
	if len(line) == 0 {
		return fmt.Errorf("empty")
	}
	b, e := next(p)
	chrom := string(line[b:e])
	rid := h.Rid(chrom)
	if rid < 0 {
		Warnf("[W::vcf_parse] Contig '%s' is not defined in the header. (Quick workaround: index the file with tabix.)", chrom)
		if r.Errcode&(errTagUndef|errCtgUndef) == 0 {
			Warnf("[W::vcf_parse] Missing headers may cause later processing to fail")
		}
		r.Errcode = errCtgUndef
		hr, _ := ParseLine("##contig=<ID=" + chrom + ">")
		if hr == nil || h.AddHrec(hr) < 0 || h.Rid(chrom) < 0 {
			Errorf("[E::vcf_parse] Could not add dummy header for contig '%s'", chrom)
			r.Errcode |= errCtgInvalid
			return fmt.Errorf("contig")
		}
		rid = h.Rid(chrom)
	}
	r.Rid = rid
	fields++
	need := func() (int, int, bool) {
		if e >= len(line) {
			return 0, 0, false
		}
		b, e = next(e + 1)
		return b, e, true
	}
	// POS
	if _, _, ok := need(); !ok {
		return fmt.Errorf("short")
	}
	pv, pe, over := str2uint(line[:e], b, 62)
	if over {
		Errorf("[E::vcf_parse] Position value '%s' is too large", line[b:e])
		return fmt.Errorf("pos")
	} else if pe != e {
		Errorf("[E::vcf_parse] Could not parse the position '%s'", line[b:e])
		return fmt.Errorf("pos")
	}
	r.Pos = int64(pv) - 1
	s := r.Shared[:0]
	// ID
	if _, _, ok := need(); !ok {
		return fmt.Errorf("short")
	}
	if !(e-b == 1 && line[b] == '.') {
		s = encVchar(s, line[b:e])
	} else {
		s = encSize(s, 0, BtChar)
	}
	// REF
	if _, _, ok := need(); !ok {
		return fmt.Errorf("short")
	}
	s = encVchar(s, line[b:e])
	r.NAllele = 1
	r.Rlen = int64(e - b)
	// ALT
	if _, _, ok := need(); !ok {
		return fmt.Errorf("short")
	}
	if !(e-b == 1 && line[b] == '.') {
		t := b
		for q := b; ; q++ {
			if q == e || line[q] == ',' {
				if r.NAllele == 65535 {
					Errorf("[E::vcf_parse] Too many ALT alleles at %s:%d", chrom, r.Pos+1)
					r.Errcode |= errLimits
					return fmt.Errorf("limits")
				}
				s = encVchar(s, line[t:q])
				t = q + 1
				r.NAllele++
			}
			if q == e {
				break
			}
		}
	}
	// QUAL
	if _, _, ok := need(); !ok {
		return fmt.Errorf("short")
	}
	if !(e-b == 1 && line[b] == '.') {
		d, _ := strtodB(line[:e], b)
		r.Qual = f32bits(d)
	} else {
		r.Qual = FloatMissing
	}
	mu := r.MaxUnpack
	if mu != 0 && mu>>1 == 0 { // BCF_UN_STR: vcf_parse stops after QUAL
		// get_rlen finds no INFO/END, SVLEN or FORMAT/LEN in what was parsed: rlen is REF's length (set above).
		r.Shared = s
		return nil
	}
	// FILTER
	if _, _, ok := need(); !ok {
		return fmt.Errorf("short")
	}
	if !(e-b == 1 && line[b] == '.') {
		var err error
		if s, err = h.parseFilter(s, r, chrom, line[b:e]); err != nil {
			r.Shared = s
			return err
		}
	} else {
		s = encVint(s, nil, -1)
	}
	if mu != 0 && mu>>2 == 0 { // BCF_UN_FLT: as above, rlen is REF's length
		r.Shared = s
		return nil
	}
	// INFO
	if _, _, ok := need(); !ok {
		return fmt.Errorf("short")
	}
	if !(e-b == 1 && line[b] == '.') {
		var err error
		if s, err = h.parseInfo(s, r, chrom, line[b:e]); err != nil {
			r.Shared = s
			return err
		}
	}
	r.Shared = s
	if mu != 0 && mu>>3 == 0 { // no FORMAT: rlen still comes from INFO/END
		r.Rlen = h.getRlen(r)
		return nil
	}
	// FORMAT
	if _, _, ok := need(); ok {
		if err := h.parseFormat(line, b, e, r, chrom); err != nil {
			return err
		}
	}
	r.Rlen = h.getRlen(r)
	return nil
}

func (h *Header) dummy(kind, key string, r *Record, chrom string) (int, bool) {
	var line string
	switch kind {
	case "INFO":
		line = "##INFO=<ID=" + key + ",Number=1,Type=String,Description=\"Dummy\">"
	case "FORMAT":
		line = "##FORMAT=<ID=" + key + ",Number=1,Type=String,Description=\"Dummy\">"
	default:
		line = "##FILTER=<ID=" + key + ",Description=\"Dummy\">"
	}
	hr, _ := ParseLine(line)
	res := -1
	if hr != nil {
		res = h.AddHrec(hr)
	}
	r.Errcode |= errTagUndef
	id := h.ID(key)
	if res < 0 || id < 0 {
		return -1, false
	}
	return id, true
}

func (h *Header) parseFilter(s []byte, r *Record, chrom string, f []byte) ([]byte, error) {
	if len(f) > 0 && f[len(f)-1] == ';' {
		f = f[:len(f)-1]
	}
	n := 1 + bytes.Count(f, []byte(";"))
	ids := make([]int32, 0, n)
	for _, t := range bytes.Split(f, []byte(";")) {
		if len(t) == 0 {
			continue // kstrtok skips empty tokens
		}
		key := string(t)
		id := h.ID(key)
		if id < 0 || h.IDInfo(id, HlFlt) == infoUndef && h.IDHrec(id, HlFlt) == nil {
			Warnf("[W::vcf_parse_filter] FILTER '%s' is not defined in the header", key)
			if r.Errcode&(errTagUndef|errCtgUndef) == 0 {
				Warnf("[W::vcf_parse_filter] Missing headers may cause later processing to fail")
			}
			var ok bool
			if id < 0 || h.IDHrec(id, HlFlt) == nil {
				if id, ok = h.dummy("FILTER", key, r, chrom); !ok {
					Errorf("[E::vcf_parse_filter] Could not add dummy header for FILTER '%s' at %s:%d", key, chrom, r.Pos+1)
					r.Errcode |= errTagInvalid
					return s, fmt.Errorf("filter")
				}
			}
		}
		ids = append(ids, int32(id))
	}
	// htslib sizes the vector by the ';' count (an empty token leaves an uninitialised slot in C; skip it).
	return encVint(s, ids, -1), nil
}

func (h *Header) parseInfo(s []byte, r *Record, chrom string, f []byte) ([]byte, error) {
	if len(f) > 0 && f[len(f)-1] == ';' {
		f = f[:len(f)-1]
	}
	r.NInfo = 0
	i := 0
	for i <= len(f) {
		// key up to '=' or ';' or end
		k := i
		for k < len(f) && f[k] != ';' && f[k] != '=' {
			k++
		}
		key := f[i:k]
		var val []byte
		hasVal := false
		end := k
		if k < len(f) && f[k] == '=' {
			hasVal = true
			end = k + 1
			for end < len(f) && f[end] != ';' {
				end++
			}
			val = f[k+1 : end]
		}
		if len(key) == 0 {
			if end >= len(f) {
				break
			}
			i = end + 1
			continue
		}
		if r.NInfo == 65535 {
			Errorf("[E::vcf_parse_info] Too many INFO entries at %s:%d", chrom, r.Pos+1)
			r.Errcode |= errLimits
			return s, fmt.Errorf("limits")
		}
		ks := string(key)
		id := h.ID(ks)
		if id < 0 || h.IDInfo(id, HlInfo) == infoUndef {
			Warnf("[W::vcf_parse_info] INFO '%s' at %s:%d is not defined in the header, assuming Type=String", ks, chrom, r.Pos+1)
			if r.Errcode&(errTagUndef|errCtgUndef) == 0 {
				Warnf("[W::vcf_parse_info] Missing headers may cause later processing to fail")
			}
			var ok bool
			if id, ok = h.dummy("INFO", ks, r, chrom); !ok || h.IDInfo(id, HlInfo) == infoUndef {
				Errorf("[E::vcf_parse_info] Could not add dummy header for INFO '%s' at %s:%d", ks, chrom, r.Pos+1)
				r.Errcode |= errTagInvalid
				return s, fmt.Errorf("info")
			}
		}
		y := h.IDInfo(id, HlInfo)
		r.NInfo++
		s = encInt1(s, int32(id))
		typ := TypeOf(y)
		switch {
		case !hasVal:
			s = encSize(s, 0, BtNull)
		case typ == HtFlag || typ == HtStr:
			s = encVchar(s, val)
		default:
			nval := 1 + bytes.Count(val, []byte(","))
			if typ == HtInt {
				a := make([]int32, nval)
				t := 0
				for j := 0; j < nval; j++ {
					v, te, over := str2int(val, t)
					if te == t {
						v = Int32Missing
					} else if over || v < minBtInt32 || v > maxBtInt32 {
						warnOnce("extint", "[W::vcf_parse_info] Extreme INFO/%s value encountered and set to missing at %s:%d", ks, chrom, r.Pos+1)
						v = Int32Missing
					}
					a[j] = int32(v)
					for t = te; t < len(val) && val[t] != ','; t++ {
					}
					t++
				}
				if nval == 1 {
					s = encInt1(s, a[0])
				} else {
					s = encVint(s, a, -1)
				}
				if nval == 1 && a[0] != Int32Missing && ks == "END" && int64(a[0]) <= r.Pos {
					warnOnce("negrlen", "[W::vcf_parse_info] INFO/END=%d is smaller than POS at %s:%d", a[0], chrom, r.Pos+1)
				}
			} else if typ == HtReal {
				a := make([]uint32, nval)
				t := 0
				for j := 0; j < nval; j++ {
					d, te := strtodB(val, t)
					if te == t {
						a[j] = FloatMissing
					} else {
						a[j] = f32bits(d)
						if math.IsInf(d, 0) && !isInfText(val[t:te]) {
							a[j] = FloatMissing // overflow (ERANGE): hts_str2dbl sets failed
						}
					}
					for t = te; t < len(val) && val[t] != ','; t++ {
					}
					t++
				}
				s = encVfloat(s, a)
			}
		}
		if end >= len(f) {
			break
		}
		i = end + 1
	}
	return s, nil
}

func isInfText(b []byte) bool {
	t := bytes.ToLower(bytes.TrimLeft(b, " +-"))
	return bytes.HasPrefix(t, []byte("inf"))
}

type fmtAux struct {
	key        int
	maxM, maxL int
	maxG       int
	isGT       bool
	y          uint32
	size       int
	buf        []byte
}

func (h *Header) parseFormat(line []byte, b, e int, r *Record, chrom string) error {
	if h.NSamples() == 0 {
		return nil
	}
	q := e // end of the FORMAT column
	if q >= len(line) {
		// vcf_parse_format_empty1 flags it and the parse succeeds; bcf_write refuses the record.
		r.Errcode |= errNcols
		return nil
	}
	r.NFmt = 0
	if e-b == 1 && line[b] == '.' {
		r.NSample = h.NSamples()
		return nil
	}
	var fmts []fmtAux
	for _, t := range bytes.Split(line[b:e], []byte(":")) {
		if len(t) == 0 {
			continue
		}
		if len(fmts) >= 255 {
			r.Errcode |= errLimits
			Errorf("[E::vcf_parse_format_dict2] FORMAT column at %s:%d lists more identifiers than htslib can handle", chrom, r.Pos+1)
			return fmt.Errorf("limits")
		}
		key := string(t)
		id := h.ID(key)
		if id < 0 || h.IDInfo(id, HlFmt) == infoUndef {
			if key == "." {
				Errorf("[E::vcf_parse_format_dict2] Invalid FORMAT tag name '.' at %s:%d", chrom, r.Pos+1)
				r.Errcode |= errTagInvalid
				return fmt.Errorf("fmt")
			}
			Warnf("[W::vcf_parse_format_dict2] FORMAT '%s' at %s:%d is not defined in the header, assuming Type=String", key, chrom, r.Pos+1)
			if r.Errcode&(errTagUndef|errCtgUndef) == 0 {
				Warnf("[W::vcf_parse_format_dict2] Missing headers may cause later processing to fail")
			}
			var ok bool
			if id, ok = h.dummy("FORMAT", key, r, chrom); !ok || h.IDInfo(id, HlFmt) == infoUndef {
				Errorf("[E::vcf_parse_format_dict2] Could not add dummy header for FORMAT '%s' at %s:%d", key, chrom, r.Pos+1)
				r.Errcode |= errTagInvalid
				return fmt.Errorf("fmt")
			}
		}
		fmts = append(fmts, fmtAux{key: id, isGT: key == "GT", y: h.IDInfo(id, HlFmt)})
	}
	r.NFmt = len(fmts)
	nsamp := h.NSamples()
	// max3: field sizes over all samples
	rr := q + 1
	r.NSample = 0
	for rr <= len(line) {
		j := 0
		start := rr
		l, m, g := 0, 1, 1
		for {
			c := byte(0)
			if rr < len(line) {
				c = line[rr]
			}
			if c == ',' {
				m++
			} else if (c == '|' || c == '/') && fmts[j].isGT {
				g++
			} else if c == 0 || c == '\t' || c == ':' {
				l = rr - start
				start = rr
				f := &fmts[j]
				if f.maxM < m {
					f.maxM = m
				}
				if f.maxL < l {
					f.maxL = l
				}
				if f.isGT && f.maxG < g {
					f.maxG = g
				}
				l, m, g = 0, 1, 1
				if c == ':' {
					j++
					if j >= r.NFmt {
						Errorf("[E::vcf_parse_format_max3] Incorrect number of FORMAT fields at %s:%d", chrom, r.Pos+1)
						r.Errcode |= errNcols
						return fmt.Errorf("ncols")
					}
				} else {
					break
				}
			}
			rr++
		}
		r.NSample++
		if r.NSample == nsamp {
			break
		}
		rr++
	}
	// alloc4
	for j := range fmts {
		f := &fmts[j]
		if f.maxM == 0 {
			f.maxM = 1
		}
		switch TypeOf(f.y) {
		case HtStr:
			if f.isGT {
				f.size = f.maxG << 2
			} else {
				f.size = f.maxL
			}
		case HtReal, HtInt:
			f.size = f.maxM << 2
		default:
			Errorf("[E::vcf_parse_format_alloc4] The format type %d at %s:%d is currently not supported", TypeOf(f.y), chrom, r.Pos+1)
			r.Errcode |= errTagInvalid
			return fmt.Errorf("type")
		}
		f.buf = make([]byte, r.NSample*f.size)
	}
	for i := 1; i < len(fmts); i++ {
		if fmts[i].size == -1 {
			continue
		}
		for j := 0; j < i; j++ {
			if fmts[j].size == -1 || fmts[i].key != fmts[j].key {
				continue
			}
			warnOnce("dupfmt", "[W::vcf_parse_format_alloc4] Duplicate FORMAT tag %s at %s:%d", h.IDs[fmts[i].key], chrom, r.Pos+1)
			r.Errcode |= errTagInvalid
			fmts[i].size = -1
			break
		}
	}
	// fill5
	le := binary.LittleEndian
	t := q + 1
	at := func(i int) byte {
		if i < len(line) {
			return line[i]
		}
		return 0
	}
	ver := h.Version
	for m := 0; t < len(line) && m < nsamp; m++ {
		j := 0
		for t < len(line) || j == 0 {
			z := &fmts[j]
			j++
			htype := TypeOf(z.y)
			if z.size == -1 {
				for at(t) != ':' && at(t) != '\t' && at(t) != 0 {
					t++
				}
			} else if htype == HtStr {
				if z.isGT {
					x := z.buf[z.size*m:]
					isPhased := uint32(0)
					var max uint32
					unreadable, overflow := false, false
					ploidy, anyUnphased, prefix, unknown1 := 0, false, false, false
					if ver >= VCF44 && (at(t) == '|' || at(t) == '/') {
						if at(t) == '|' {
							isPhased = 1
						}
						t++
						prefix = true
					}
					l := 0
					for ; ; t++ {
						ploidy++
						if at(t) == '.' {
							t++
							le.PutUint32(x[4*l:], isPhased)
							l++
							if l == 1 {
								unknown1 = true
							}
						} else {
							tt := t
							var val uint32
							if at(t) >= '0' && at(t) <= '9' && !(at(t+1) >= '0' && at(t+1) <= '9') {
								val = uint32(at(t) - '0')
								t++
							} else {
								v, te, ov := str2uint(line, t, 4*127-2)
								if ov || v > math.MaxUint32 {
									overflow = true
								}
								val = uint32(v)
								t = te
								if tt == t {
									unreadable = true
								}
							}
							if max < val {
								max = val
							}
							le.PutUint32(x[4*l:], (val+1)<<1|isPhased)
							l++
						}
						anyUnphased = anyUnphased || ploidy != 1 && isPhased == 0
						isPhased = 0
						if at(t) == '|' {
							isPhased = 1
						}
						if at(t) != '|' && at(t) != '/' {
							break
						}
					}
					if !prefix {
						if ploidy == 1 {
							if !unknown1 {
								le.PutUint32(x, le.Uint32(x)|1)
							}
						} else if !anyUnphased {
							le.PutUint32(x, le.Uint32(x)|1)
						}
					}
					if overflow || max > (math.MaxInt32>>1)-1 {
						Errorf("[E::vcf_parse_format_fill5] Couldn't read GT data: value too large at %s:%d", chrom, r.Pos+1)
						return fmt.Errorf("gt")
					}
					if unreadable {
						Errorf("[E::vcf_parse_format_fill5] Couldn't read GT data: value not a number or '.' at %s:%d", chrom, r.Pos+1)
						return fmt.Errorf("gt")
					}
					if l == 0 {
						le.PutUint32(x, 0)
						l++
					}
					for ; l < z.size>>2; l++ {
						le.PutUint32(x[4*l:], u32VecEnd)
					}
				} else {
					x := z.buf[z.size*m:]
					l := 0
					for at(t) != ':' && at(t) != '\t' && at(t) != 0 {
						x[l] = at(t)
						l++
						t++
					}
					for ; l < z.size; l++ {
						x[l] = 0
					}
				}
			} else if htype == HtInt {
				x := z.buf[z.size*m:]
				l := 0
				for ; ; t++ {
					if at(t) == '.' {
						le.PutUint32(x[4*l:], u32Missing)
						l++
						t++
					} else {
						v, te, over := str2int(line, t)
						if te == t || over || v < minBtInt32 || v > maxBtInt32 {
							warnOnce("extfmt", "[W::vcf_parse_format_fill5] Extreme FORMAT/%s value encountered and set to missing at %s:%d", h.IDs[z.key], chrom, r.Pos+1)
							v = Int32Missing
						}
						le.PutUint32(x[4*l:], uint32(int32(v)))
						l++
						t = te
					}
					if at(t) != ',' {
						break
					}
				}
				if l == 0 {
					le.PutUint32(x, u32Missing)
					l++
				}
				for ; l < z.size>>2; l++ {
					le.PutUint32(x[4*l:], u32VecEnd)
				}
			} else if htype == HtReal {
				x := z.buf[z.size*m:]
				l := 0
				for ; ; t++ {
					if at(t) == '.' && !(at(t+1) >= '0' && at(t+1) <= '9') {
						le.PutUint32(x[4*l:], FloatMissing)
						l++
						t++
					} else {
						d, te := strtodB(line, t)
						if te == t {
							warnOnce("extflt", "[W::vcf_parse_format_fill5] Invalid float value '%s' in FORMAT/%s at %s:%d", "?", h.IDs[z.key], chrom, r.Pos+1)
						}
						le.PutUint32(x[4*l:], f32bits(d))
						l++
						t = te
					}
					if at(t) != ',' {
						break
					}
				}
				if l == 0 {
					le.PutUint32(x, FloatMissing)
					l++
				}
				for ; l < z.size>>2; l++ {
					le.PutUint32(x[4*l:], FloatVecEnd)
				}
			}
			if at(t) == 0 && t >= len(line) {
				break
			} else if at(t) == '\t' {
				break
			} else if at(t) == ':' {
				t++
			} else {
				Errorf("[E::vcf_parse_format_fill5] Invalid character '%c' in '%s' FORMAT field at %s:%d", at(t), h.IDs[z.key], chrom, r.Pos+1)
				r.Errcode |= errChar
				return fmt.Errorf("char")
			}
			if j >= len(fmts) {
				// more fields than FORMAT lists: htslib reads past; treat as ncols error
				Errorf("[E::vcf_parse_format_max3] Incorrect number of FORMAT fields at %s:%d", chrom, r.Pos+1)
				r.Errcode |= errNcols
				return fmt.Errorf("ncols")
			}
		}
		for ; j < len(fmts); j++ {
			z := &fmts[j]
			if z.size == -1 {
				continue
			}
			x := z.buf[z.size*m:]
			switch TypeOf(z.y) {
			case HtStr:
				if z.isGT {
					if z.size > 0 {
						le.PutUint32(x, u32Missing)
					}
					for l := 1; l < z.size>>2; l++ {
						le.PutUint32(x[4*l:], u32VecEnd)
					}
				} else if z.size > 0 {
					x[0] = '.'
					for l := 1; l < z.size; l++ {
						x[l] = 0
					}
				}
			case HtInt:
				le.PutUint32(x, u32Missing)
				for l := 1; l < z.size>>2; l++ {
					le.PutUint32(x[4*l:], u32VecEnd)
				}
			case HtReal:
				le.PutUint32(x, FloatMissing)
				for l := 1; l < z.size>>2; l++ {
					le.PutUint32(x[4*l:], FloatVecEnd)
				}
			}
		}
		t++
	}
	// gt6
	d := r.Indiv[:0]
	if r.NSample > 0 {
		for i := range fmts {
			z := &fmts[i]
			if z.size == -1 {
				continue
			}
			d = encInt1(d, int32(z.key))
			switch {
			case TypeOf(z.y) == HtStr && !z.isGT:
				d = encSize(d, z.size, BtChar)
				d = append(d, z.buf[:z.size*r.NSample]...)
			case TypeOf(z.y) == HtInt || z.isGT:
				n := (z.size >> 2) * r.NSample
				a := make([]int32, n)
				for k := 0; k < n; k++ {
					a[k] = int32(le.Uint32(z.buf[4*k:]))
				}
				d = encVint(d, a, z.size>>2)
			default:
				d = encSize(d, z.size>>2, BtFloat)
				d = append(d, z.buf[:z.size*r.NSample]...)
			}
		}
	}
	n := 0
	for i := range fmts {
		if fmts[i].size != -1 {
			n++
		}
	}
	r.NFmt = n
	r.Indiv = d
	// check7
	if r.NSample != nsamp {
		Errorf("[E::vcf_parse_format_check7] Number of columns at %s:%d does not match the number of samples (%d vs %d)", chrom, r.Pos+1, r.NSample, nsamp)
		r.Errcode |= errNcols
		return fmt.Errorf("ncols")
	}
	return nil
}

func svlenOnRef(a string) bool {
	// svlen_on_ref_for_vcf_alt
	if len(a) < 5 || a[0] != '<' || (a[4] != '>' && a[4] != ':') {
		return false
	}
	switch a[:4] {
	case "<CNV", "<DEL", "<DUP", "<INV":
		return a[len(a)-1] == '>'
	}
	return false
}

// getRlen is get_rlen.
func (h *Header) getRlen(r *Record) int64 {
	r.unpacked = false
	r.Unpack()
	lenRef := int64(0)
	if r.NAllele > 0 {
		lenRef = int64(r.AlLen[0])
	}
	useSvlen, gvcf := false, false
	svl := map[int]bool{}
	for i := 1; i < r.NAllele; i++ {
		a := r.Alleles[i]
		if r.AlLen[i] == 0 || a[0] != '<' {
			continue
		}
		if svlenOnRef(a) {
			svl[i] = true
			useSvlen = true
		} else if a == "<*>" || a == "<NON_REF>" {
			gvcf = true
		}
	}
	var end, lenv int64
	endID := h.ID("END")
	if endID >= 0 {
		if f := r.FindInfo(endID); f != nil && f.Len == 1 {
			switch f.Type {
			case BtInt8, BtInt16, BtInt32, BtInt64:
				v := GetInt(f.Type, f.Data, 0)
				if v == Int32Missing {
					v = 0
				}
				end = v
			}
		}
	}
	if useSvlen {
		if id := h.ID("SVLEN"); id >= 0 {
			if f := r.FindInfo(id); f != nil && f.Len > 0 {
				bad := false
				for i := 0; i < f.Len && i+1 < r.NAllele; i++ {
					if !svl[i+1] {
						continue
					}
					var tmp int64
					switch f.Type {
					case BtInt8, BtInt16, BtInt32, BtInt64:
						tmp = GetInt(f.Type, f.Data, i)
						if tmp == Int32Missing || tmp == Int32VecEnd {
							tmp = 0
						}
					default:
						bad = true
					}
					if bad {
						lenv = 0
						break
					}
					if tmp < 0 {
						tmp = -tmp
					}
					if lenv < tmp {
						lenv = tmp
					}
				}
			}
		}
	}
	if lenv == 0 && end != 0 {
		if end > r.Pos {
			lenv = end - r.Pos - 1
		} else {
			lenv = 0
		}
	}
	endSvlen := r.Pos + lenv + 1
	lenv = 0
	if gvcf {
		if id := h.ID("LEN"); id >= 0 {
			if f := r.FindFmt(id); f != nil {
				for i := 0; i < r.NSample; i++ {
					for j := 0; j < f.N; j++ {
						var tmp int64
						switch f.Type {
						case BtInt8, BtInt16, BtInt32, BtInt64:
							tmp = GetInt(f.Type, f.Data, i*f.N+j)
							if tmp == Int32Missing || tmp == Int32VecEnd {
								tmp = 0
							}
						default:
							tmp = 0
						}
						if lenv < tmp {
							lenv = tmp
						}
					}
				}
			}
		}
	}
	if lenv == 0 && end != 0 {
		if end > r.Pos {
			lenv = end - r.Pos
		} else {
			lenv = 0
		}
	}
	endFmt := r.Pos + lenv
	var hpos int64
	if end < endSvlen {
		hpos = endSvlen
		if endSvlen < endFmt {
			hpos = endFmt
		}
	} else {
		hpos = end
		if end < endFmt {
			hpos = endFmt
		}
	}
	l := hpos - r.Pos
	if l < lenRef {
		return lenRef
	}
	return l
}

// ---- formatting (vcf_format) ----

// FmtArray is bcf_fmt_array.
func FmtArray(s []byte, n, typ int, d []byte) []byte {
	if n == 0 {
		return append(s, '.')
	}
	if typ == BtChar {
		if n >= 8 {
			k := bytes.IndexByte(d[:n], 0)
			if k < 0 {
				k = n
			}
			return append(s, d[:k]...)
		}
		for j := 0; j < n && d[j] != 0; j++ {
			s = append(s, d[j])
		}
		return s
	}
	for j := 0; j < n; j++ {
		switch typ {
		case BtInt8, BtInt16, BtInt32:
			v := GetInt(typ, d, j)
			if v == Int32VecEnd {
				return s
			}
			if j > 0 {
				s = append(s, ',')
			}
			if v == Int32Missing {
				s = append(s, '.')
			} else {
				s = strconv.AppendInt(s, v, 10)
			}
		case BtFloat:
			v := GetFloatBits(d, j)
			if v == FloatVecEnd {
				return s
			}
			if j > 0 {
				s = append(s, ',')
			}
			if v == FloatMissing {
				s = append(s, '.')
			} else {
				s = hts.AppendKputd(s, float64(math.Float32frombits(v)))
			}
		default:
			Errorf("[E::bcf_fmt_array] Unexpected type %d", typ)
			os.Exit(1)
		}
	}
	return s
}

// fmtArray1 is bcf_fmt_array1 (one value).
func fmtArray1(s []byte, typ int, d []byte) []byte {
	switch typ {
	case BtChar:
		if d[0] == strMissing {
			return append(s, '.')
		}
		return append(s, d[0])
	case BtInt8, BtInt16, BtInt32:
		v := GetInt(typ, d, 0)
		if v == Int32VecEnd {
			return s
		}
		if v == Int32Missing {
			return append(s, '.')
		}
		return strconv.AppendInt(s, v, 10)
	case BtFloat:
		v := GetFloatBits(d, 0)
		if v == FloatVecEnd {
			return s
		}
		if v == FloatMissing {
			return append(s, '.')
		}
		return hts.AppendKputd(s, float64(math.Float32frombits(v)))
	}
	Errorf("[E::bcf_fmt_array1] Unexpected type %d", typ)
	return s
}

// FormatGT is bcf_format_gt_v2.
func FormatGT(s []byte, h *Header, f *FmtField, isample int) []byte {
	pos := len(s)
	ploidy, anyUnphased := 1, false
	var val0 int64
	switch f.Type {
	case BtInt8, BtInt16, BtInt32:
		i := 0
		for ; i < f.N; i++ {
			v := GetInt(f.Type, f.Data, isample*f.N+i)
			if v == Int32VecEnd {
				break
			}
			if v == Int32Missing { // htslib compares the raw value with the type's missing
				v = rawMissing(f.Type)
			}
			if i == 0 {
				val0 = v
			} else {
				s = append(s, "/|"[v&1])
				anyUnphased = anyUnphased || v&1 == 0
			}
			if v>>1 == 0 {
				s = append(s, '.')
			} else {
				s = strconv.AppendInt(s, (v>>1)-1, 10)
			}
		}
		if i == 0 {
			s = append(s, '.')
		}
		ploidy = i
	case BtNull:
		s = append(s, '.')
	default:
		Errorf("[E::bcf_format_gt_v2] Unexpected type %d", f.Type)
		return s
	}
	if h != nil && h.Version >= VCF44 {
		ins := func(c byte) {
			s = append(s, 0)
			copy(s[pos+1:], s[pos:])
			s[pos] = c
		}
		if val0&1 != 0 {
			if ploidy > 1 && anyUnphased {
				ins('|')
			} else if ploidy <= 1 && val0>>1 == 0 {
				ins('|')
			}
		} else if (ploidy <= 1 && val0 != 0) || (ploidy > 1 && !anyUnphased) {
			ins('/')
		}
	}
	return s
}

func rawMissing(t int) int64 {
	switch t {
	case BtInt8:
		return Int8Missing
	case BtInt16:
		return Int16Missing
	}
	return Int32Missing
}

// FormatLine is vcf_format (with the newline).
func (h *Header) FormatLine(s []byte, r *Record) ([]byte, error) {
	r.Unpack()
	if r.Rid < 0 || r.Rid >= len(h.Ctgs) || h.Ctgs[r.Rid] == "" {
		Errorf("[E::vcf_format] Invalid BCF, CONTIG id=%d not present in the header", r.Rid)
		return s, fmt.Errorf("contig")
	}
	s = append(s, h.Ctgs[r.Rid]...)
	s = append(s, '\t')
	s = strconv.AppendInt(s, r.Pos+1, 10)
	s = append(s, '\t')
	s = append(s, r.ID...)
	s = append(s, '\t')
	if r.NAllele > 0 {
		s = append(s, r.Alleles[0]...)
	} else {
		s = append(s, '.')
	}
	s = append(s, '\t')
	if r.NAllele > 1 {
		for i := 1; i < r.NAllele; i++ {
			if i > 1 {
				s = append(s, ',')
			}
			s = append(s, r.Alleles[i]...)
		}
	} else {
		s = append(s, '.')
	}
	s = append(s, '\t')
	if r.Qual == FloatMissing {
		s = append(s, '.')
	} else {
		s = hts.AppendKputd(s, float64(r.QualF()))
	}
	s = append(s, '\t')
	if len(r.Flt) > 0 {
		for i, id := range r.Flt {
			if id < 0 || id >= len(h.IDs) || h.IDs[id] == "" {
				Errorf("[E::vcf_format] Invalid BCF, the FILTER tag id=%d at %s:%d not present in the header", id, h.Ctgs[r.Rid], r.Pos+1)
				return s, fmt.Errorf("filter")
			}
			if i > 0 {
				s = append(s, ';')
			}
			s = append(s, h.IDs[id]...)
		}
	} else {
		s = append(s, '.')
	}
	s = append(s, '\t')
	if r.NInfo > 0 {
		first := true
		for i := range r.Info {
			z := &r.Info[i]
			if z.Key < 0 || z.Key >= len(h.IDs) || h.IDs[z.Key] == "" {
				what := "not present in the header"
				if z.Key < 0 {
					what = "negative"
				} else if z.Key >= len(h.IDs) {
					what = "too large"
				}
				Errorf("[E::vcf_format] Invalid BCF, the INFO tag id=%d is %s at %s:%d", z.Key, what, h.Ctgs[r.Rid], r.Pos+1)
				return s, fmt.Errorf("info")
			}
			if !first {
				s = append(s, ';')
			}
			first = false
			s = append(s, h.IDs[z.Key]...)
			if z.Len <= 0 {
				continue
			}
			s = append(s, '=')
			s = FmtArray(s, z.Len, z.Type, z.Data)
		}
		if first {
			s = append(s, '.')
		}
	} else {
		s = append(s, '.')
	}
	if r.NSample > 0 {
		if r.NFmt > 0 {
			gtI := -1
			first := true
			for i := range r.Fmt {
				z := &r.Fmt[i]
				if !first {
					s = append(s, ':')
				} else {
					s = append(s, '\t')
				}
				first = false
				if z.ID < 0 || z.ID >= len(h.IDs) || h.IDs[z.ID] == "" {
					Errorf("[E::vcf_format] Invalid BCF, the FORMAT tag id=%d at %s:%d not present in the header", z.ID, h.Ctgs[r.Rid], r.Pos+1)
					return s, fmt.Errorf("format")
				}
				s = append(s, h.IDs[z.ID]...)
				if h.IDs[z.ID] == "GT" {
					gtI = i
				}
			}
			if first {
				s = append(s, "\t."...)
			}
			for j := 0; j < r.NSample; j++ {
				s = append(s, '\t')
				first = true
				for i := range r.Fmt {
					f := &r.Fmt[i]
					if !first {
						s = append(s, ':')
					}
					first = false
					sz := f.Size()
					if gtI == i {
						s = FormatGT(s, h, f, j)
					} else if f.N == 1 {
						s = fmtArray1(s, f.Type, f.Data[j*sz:])
					} else {
						s = FmtArray(s, f.N, f.Type, f.Data[j*sz:])
					}
				}
				if first {
					s = append(s, '.')
				}
			}
		} else {
			for j := 0; j <= r.NSample; j++ {
				s = append(s, "\t."...)
			}
		}
	}
	return append(s, '\n'), nil
}
