package hts

import (
	"encoding/binary"
	"math"
	"strconv"
	"strings"

	"github.com/gecube/hts-ports/go/internal/expr"
)

// Support for `view -e`: htslib sam.c's bam_sym_lookup and bam_get_library.

// tid2nameC is sam_hdr_tid2name, with ok false where it returns NULL.
func (h *Header) tid2nameC(tid int32) (string, bool) {
	if tid < 0 {
		return "", false
	}
	if h.hrecs != nil && int(tid) < len(h.hrecs.refs) {
		return h.hrecs.refs[tid].name, true
	}
	if int(tid) < len(h.TargetName) {
		return h.TargetName[tid], true
	}
	return "", false
}

// library is bam_get_library: LB of the @RG line whose ID is the record's
// RG value (sam_hdr_find_tag_id, which parses the header if needed).
func (h *Header) library(b *Record) (string, bool) {
	rg := b.auxGet("RG")
	if rg < 0 {
		return "", false
	}
	val := cString(b.Data[rg+1:])
	if h.FillHrecs() != nil {
		return "", false
	}
	// rg_hash: the first @RG line with that ID.
	l := h.hrecs.first
	if l == nil {
		return "", false
	}
	for {
		if l.typ == "RG" {
			if id, ok := findKey(l, "ID"); ok && id == val {
				for _, t := range l.tags {
					if t[:2] == "LB" {
						if len(t) < 4 {
							return "", false
						}
						lb := t[3:]
						if len(lb) > 1023 {
							lb = lb[:1023]
						}
						return lb, true
					}
				}
				return "", false
			}
		}
		l = l.next
		if l == h.hrecs.first {
			return "", false
		}
	}
}

func cString(b []byte) string {
	for i, c := range b {
		if c == 0 {
			return string(b[:i])
		}
	}
	return string(b)
}

// auxToInt is bam_aux2i for the integer types.
func auxToInt(d []byte, t int) int64 {
	le := binary.LittleEndian
	switch d[t] {
	case 'c':
		return int64(int8(d[t+1]))
	case 'C':
		return int64(d[t+1])
	case 's':
		return int64(int16(le.Uint16(d[t+1:])))
	case 'S':
		return int64(le.Uint16(d[t+1:]))
	case 'i':
		return int64(int32(le.Uint32(d[t+1:])))
	case 'I':
		return int64(le.Uint32(d[t+1:]))
	}
	return 0
}

// ExprSym is bam_sym_lookup: it reads the symbol at str[pos:] for record b.
func (h *Header) ExprSym(b *Record, str string, pos int, res *expr.Val) (int, bool) {
	has := func(p string) bool { return strings.HasPrefix(str[min(pos, len(str)):], p) }
	at := func(i int) byte {
		if i < len(str) {
			return str[i]
		}
		return 0
	}
	num := func(n int, v float64) (int, bool) {
		res.D = v
		return pos + n, true
	}
	text := func(n int, s []byte) (int, bool) {
		res.IsStr = true
		res.S.Set(s)
		return pos + n, true
	}
	res.IsStr = false
	switch at(pos) {
	case 'c':
		if has("cigar") {
			var s []byte
			if b.NCigar > 0 {
				for i := 0; i < int(b.NCigar); i++ {
					c := b.Cigar(i)
					s = strconv.AppendUint(s, uint64(c>>4), 10)
					if op := c & 0xf; op < 10 {
						s = append(s, cigarStr[op])
					} else {
						s = append(s, '?')
					}
				}
			} else {
				s = []byte("*")
			}
			return text(5, s)
		}
	case 'e':
		if has("endpos") {
			return num(6, float64(b.EndPos()))
		}
	case 'f':
		if has("flag") {
			p := pos + 4
			if at(p) != '.' {
				return num(4, float64(b.Flag))
			}
			p++
			for _, fl := range []struct {
				name string
				bit  uint16
			}{{"paired", FPaired}, {"proper_pair", FProperPair}, {"unmap", FUnmap},
				{"munmap", FMUnmap}, {"reverse", FReverse}, {"mreverse", FMReverse},
				{"read1", FRead1}, {"read2", FRead2}, {"secondary", FSecondary},
				{"qcfail", FQCFail}, {"dup", FDup}, {"supplementary", FSupplementary}} {
				if strings.HasPrefix(str[min(p, len(str)):], fl.name) {
					res.D = float64(b.Flag & fl.bit)
					return p + len(fl.name), true
				}
			}
			Errorf("bam_sym_lookup] Unrecognised flag string")
			return 0, false
		}
	case 'h':
		if has("hclen") {
			hc := 0
			n := int(b.NCigar)
			if n > 0 && b.Cigar(0)&0xf == 5 {
				hc = int(b.Cigar(0) >> 4)
			}
			if n > 1 && b.Cigar(n-1)&0xf == 5 {
				hc += int(b.Cigar(n-1) >> 4)
			}
			return num(5, float64(hc))
		}
	case 'l':
		if has("library") {
			lib, _ := h.library(b)
			return text(7, []byte(lib))
		}
	case 'm':
		switch {
		case has("mapq"):
			return num(4, float64(b.Qual))
		case has("mpos"):
			return num(4, float64(b.Mpos+1))
		case has("mrname"):
			n, ok := h.tid2nameC(b.Mtid)
			if !ok {
				n = "*"
			}
			return text(6, []byte(n))
		case has("mrefid"):
			return num(6, float64(b.Mtid))
		}
	case 'n':
		if has("ncigar") {
			return num(6, float64(b.NCigar))
		}
	case 'p':
		switch {
		case has("pos"):
			return num(3, float64(b.Pos+1))
		case has("pnext"):
			return num(5, float64(b.Mpos+1))
		}
	case 'q':
		switch {
		case has("qlen"):
			_, q := b.cigar2rqlens()
			return num(4, float64(q))
		case has("qname"):
			return text(5, []byte(b.QnameString()))
		case has("qual"):
			return text(4, b.Data[b.qualOff():b.qualOff()+int(b.LQseq)])
		}
	case 'r':
		switch {
		case has("rlen"):
			r, _ := b.cigar2rqlens()
			return num(4, float64(r))
		case has("rname"):
			n, ok := h.tid2nameC(b.Tid)
			if !ok {
				n = "*"
			}
			return text(5, []byte(n))
		case has("rnext"):
			n, ok := h.tid2nameC(b.Mtid)
			if !ok {
				n = "*"
			}
			return text(5, []byte(n))
		case has("refid"):
			return num(5, float64(b.Tid))
		}
	case 's':
		switch {
		case has("seq"):
			n := int(b.LQseq)
			s := make([]byte, n)
			sq := b.Data[b.seqOff():]
			for i := 0; i < n; i++ {
				x := sq[i>>1]
				if i&1 == 0 {
					x >>= 4
				}
				s[i] = nt16Str[x&0xf]
			}
			return text(3, s)
		case has("sclen"):
			sc, left := 0, 0
			n := int(b.NCigar)
			op := func(i int) uint32 { return b.Cigar(i) & 0xf }
			ln := func(i int) int { return int(b.Cigar(i) >> 4) }
			if n > 0 && op(0) == 4 {
				left, sc = 0, sc+ln(0)
			} else if n > 1 && op(0) == 5 && op(1) == 4 {
				left, sc = 1, sc+ln(1)
			}
			if n-1 > left && op(n-1) == 4 {
				sc += ln(n - 1)
			} else if n-2 > left && op(n-1) == 5 && op(n-2) == 4 {
				sc += ln(n - 2)
			}
			return num(5, float64(sc))
		}
	case 't':
		if has("tlen") {
			return num(4, float64(b.Isize))
		}
	case '[':
		if at(pos+1) != 0 && at(pos+2) != 0 && at(pos+3) == ']' {
			end := pos + 4
			t := b.auxGet(string([]byte{at(pos + 1), at(pos + 2)}))
			if t >= 0 {
				// The truth of a tag is its presence, even if 0.
				res.IsTrue = true
				d := b.Data
				switch d[t] {
				case 'Z', 'H':
					res.IsStr = true
					res.S.Set([]byte(cString(d[t+1:])))
				case 'A':
					res.IsStr = true
					res.S.Set(d[t+1 : t+2])
				case 'i', 'I', 's', 'S', 'c', 'C':
					res.IsStr = false
					res.D = float64(auxToInt(d, t))
				case 'f':
					res.IsStr = false
					res.D = float64(math.Float32frombits(binary.LittleEndian.Uint32(d[t+1:])))
				case 'd':
					res.IsStr = false
					res.D = math.Float64frombits(binary.LittleEndian.Uint64(d[t+1:]))
				default:
					Errorf("bam_sym_lookup] Aux type '%c not yet supported by filters", d[t])
					return end, false
				}
				return end, true
			}
			// Absent (or unreadable) tags are false strings.
			res.IsStr = true
			res.S.Clear()
			res.D = 0
			res.IsTrue = false
			return end, true
		}
	}
	return 0, false
}
