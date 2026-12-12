package hts

import (
	"bytes"
	"slices"
)

// Special tids of hts_itr_query.
const (
	IdxNoCoor = -2
	IdxStart  = -3
	IdxRest   = -4
	IdxNone   = -5
)

const posMax = int64(^uint64(0) >> 1) // HTS_POS_MAX

type offMax struct {
	u, v, max uint64
}

// Iter is hts_itr_t for a single region.
type Iter struct {
	readRest, finished bool
	currOff            uint64
	tid                int
	beg, end           int64
	i                  int
	off                []offMax
}

// itrOff is hts_itr_off.
func (idx *Index) itrOff(tid int) uint64 {
	off0 := ^uint64(0)
	switch tid {
	case IdxStart:
		for i := 0; i < idx.n; i++ {
			b := idx.bidx[i]
			if b == nil {
				continue
			}
			k := b.get(idx.metaBin())
			if k == b.nBuckets || len(b.vals[k].list) < 1 {
				continue
			}
			if off0 > b.vals[k].list[0].u {
				off0 = b.vals[k].list[0].u
			}
		}
		if off0 == ^uint64(0) && idx.nNoCoor != 0 {
			off0 = 0
		}
	case IdxNoCoor:
		for i := 0; i < idx.n; i++ {
			b := idx.bidx[i]
			if b == nil {
				continue
			}
			k := b.get(idx.metaBin())
			if k != b.nBuckets && len(b.vals[k].list) > 0 {
				if off0 == ^uint64(0) || off0 < b.vals[k].list[0].v {
					off0 = b.vals[k].list[0].v
				}
			}
		}
		if off0 == ^uint64(0) && idx.nNoCoor != 0 {
			off0 = 0
		}
	case IdxRest, IdxNone:
		off0 = 0
	}
	return off0
}

// Query is hts_itr_query; nil when the query is invalid.
func (idx *Index) Query(tid int, beg, end int64) *Iter {
	it := &Iter{}
	if tid < 0 {
		off := idx.itrOff(tid)
		if off == ^uint64(0) {
			return nil
		}
		it.readRest = true
		it.currOff = off
		if tid == IdxNone {
			it.finished = true
		}
		return it
	}
	if tid >= idx.n || idx.bidx[tid] == nil {
		it.finished = true
		return it
	}
	b := idx.bidx[tid]
	if beg < 0 {
		beg = 0
	}
	if end < beg {
		return nil
	}
	var unmapped uint32 = 1
	if k := b.get(idx.metaBin()); k != b.nBuckets && len(b.vals[k].list) > 1 {
		unmapped = uint32(b.vals[k].list[1].v)
	}
	it.tid, it.beg, it.end, it.i = tid, beg, end, -1
	if b.size == 0 {
		it.finished = true
		return it
	}
	maxPos := idx.maxPos()
	if beg >= maxPos {
		it.finished = true
		return it
	}
	relOff := uint32(beg >> idx.minShift)
	bin := int(binFirst(idx.nLvls) + relOff)
	k := b.nBuckets
	for {
		k = b.get(uint32(bin))
		if k != b.nBuckets {
			break
		}
		first := ((bin - 1) >> 3 << 3) + 1
		if bin > first {
			bin--
		} else {
			bin = (bin - 1) >> 3
		}
		if bin == 0 {
			break
		}
	}
	if bin == 0 {
		k = b.get(0)
	}
	var minOff uint64
	if k != b.nBuckets {
		minOff = b.vals[k].loff
	}
	l := &idx.lidx[tid]
	if l.offset != nil && int(relOff) < l.n {
		if minOff < l.offset[relOff] {
			minOff = l.offset[relOff]
		}
		if unmapped != 0 {
			tmp := int(int32(relOff - 1))
			for ; tmp >= 0; tmp-- {
				if l.offset[tmp] < minOff {
					minOff = l.offset[tmp]
					break
				}
			}
			if k != b.nBuckets && (minOff < b.vals[k].loff || tmp < 0) {
				minOff = b.vals[k].loff
			}
		}
	} else if unmapped != 0 {
		if k != b.nBuckets {
			minOff = b.vals[k].loff
		}
	}
	var maxOff uint64
	if end <= maxPos {
		bin := int(binFirst(idx.nLvls)) + int((end-1)>>idx.minShift) + 1
		if bin >= idx.nBins {
			bin = 0
		}
		for {
			for bin%8 == 1 {
				bin = (bin - 1) >> 3
			}
			if bin == 0 {
				maxOff = ^uint64(0)
				break
			}
			k := b.get(uint32(bin))
			if k != b.nBuckets && len(b.vals[k].list) > 0 {
				maxOff = b.vals[k].list[0].u
				break
			}
			bin++
		}
	} else {
		maxOff = ^uint64(0)
	}
	// reg2bins
	var binsFound []uint32
	{
		s := idx.minShift + idx.nLvls*3
		e := end
		if e >= int64(1)<<s {
			e = int64(1) << s
		}
		if beg < e {
			e1 := e - 1
			t := 0
			for lv := 0; lv <= idx.nLvls; lv++ {
				bb := t + int(beg>>s)
				ee := t + int(e1>>s)
				for i := bb; i <= ee; i++ {
					if b.get(uint32(i)) != b.nBuckets {
						binsFound = append(binsFound, uint32(i))
					}
				}
				s -= 3
				t += 1 << ((lv << 1) + lv)
			}
		}
	}
	var off []offMax
	for _, bn := range binsFound {
		k := b.get(bn)
		for j, c := range b.vals[k].list {
			if c.v > minOff && c.u < maxOff {
				o := offMax{u: c.u, v: c.v, max: uint64(tid)<<32 | uint64(j)}
				if minOff > c.u {
					o.u = minOff
				}
				if maxOff < c.v {
					o.v = maxOff
				}
				off = append(off, o)
			}
		}
	}
	if len(off) == 0 {
		it.finished = true
		return it
	}
	slices.SortStableFunc(off, func(a, b offMax) int {
		switch {
		case a.u < b.u:
			return -1
		case a.u > b.u:
			return 1
		case a.max < b.max:
			return -1
		case a.max > b.max:
			return 1
		}
		return 0
	})
	li := 0
	for i := 1; i < len(off); i++ {
		if off[li].v < off[i].v {
			li++
			off[li] = off[i]
		}
	}
	off = off[:li+1]
	for i := 1; i < len(off); i++ {
		if off[i-1].v >= off[i].u {
			off[i-1].v = off[i].u
		}
	}
	li = 0
	for i := 1; i < len(off); i++ {
		if off[li].v>>16 == off[i].u>>16 {
			off[li].v = off[i].v
		} else {
			li++
			off[li] = off[i]
		}
	}
	it.off = off[:li+1]
	return it
}

// Next is hts_itr_next with sam_readrec: >= 0 a record, -1 done, < -1 error.
func (it *Iter) Next(in *Input, h *Header, b *Record) int {
	if it == nil || it.finished {
		return -1
	}
	if it.readRest {
		if it.currOff != 0 {
			if in.Seek(it.currOff) != nil {
				return -2
			}
			it.currOff = 0
		}
		ret := in.Read1(h, b)
		if ret < 0 {
			it.finished = true
		}
		return ret
	}
	var ret int
	for {
		if it.currOff == 0 || it.currOff >= it.off[it.i].v {
			if it.i == len(it.off)-1 {
				ret = -1
				break
			}
			if it.i < 0 || it.off[it.i].v != it.off[it.i+1].u {
				if in.Seek(it.off[it.i+1].u) != nil {
					return -2
				}
				it.currOff = in.Tell()
			}
			it.i++
		}
		ret = in.Read1(h, b)
		if ret < 0 {
			break
		}
		it.currOff = in.Tell()
		beg, end := b.Pos, b.EndPos()
		if int(b.Tid) != it.tid || beg >= it.end {
			ret = -1
			break
		} else if end > it.beg && it.end > beg {
			return ret
		}
	}
	it.finished = true
	return ret
}

func isDigit(c byte) bool { return c >= '0' && c <= '9' }
func isSpace(c byte) bool { return c == ' ' || (c >= '\t' && c <= '\r') }

// parseDecimal is hts_parse_decimal with HTS_PARSE_THOUSANDS_SEP when sep;
// it returns the value and the index where parsing stopped (0 when there
// were no digits).
func parseDecimal(str string, sep bool) (int64, int) {
	var n uint64
	digits, decimals, e := 0, 0, 0
	sign, esign := byte('+'), byte('+')
	i := 0
	for i < len(str) && isSpace(str[i]) {
		i++
	}
	s := i
	if s < len(str) && (str[s] == '+' || str[s] == '-') {
		sign = str[s]
		s++
	}
	for s < len(str) {
		if isDigit(str[s]) {
			digits++
			n = 10*n + uint64(str[s]-'0')
			s++
		} else if str[s] == ',' && sep {
			s++
		} else {
			break
		}
	}
	if s < len(str) && str[s] == '.' {
		s++
		for s < len(str) && isDigit(str[s]) {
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
			if s < len(str) && (str[s] == '+' || str[s] == '-') {
				esign = str[s]
				s++
			}
			for s < len(str) && isDigit(str[s]) {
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

// ParseRegion is hts_parse_region with HTS_PARSE_THOUSANDS_SEP and the
// header's name lookup. ok is false when the region is invalid.
func ParseRegion(h *Header, s string) (tid int, beg, end int64, ok bool) {
	getid := func(name string) int { return h.Name2Tid(name) }
	sLen := len(s)
	colon := -1
	quoted := 0
	if sLen > 0 && s[0] == '{' {
		cl := bytes.IndexByte([]byte(s), '}')
		if cl < 0 {
			Errorf("hts_parse_region] Mismatching braces in \"%s\"", s)
			return -1, 0, 0, false
		}
		if cl+1 < len(s) && s[cl+1] == ':' {
			colon = cl + 1
		}
		quoted = 1
		s = s[1:]
		sLen--
		if colon >= 0 {
			colon--
		}
	} else {
		colon = bytes.LastIndexByte([]byte(s), ':')
	}
	if colon < 0 {
		name := s[:sLen-quoted]
		tid = getid(name)
		return tid, 0, posMax, tid >= 0
	}
	if quoted == 0 {
		if tid = getid(s); tid >= 0 {
			if getid(s[:colon]) >= 0 {
				Errorf("hts_parse_region] Range is ambiguous. Use {%s} or {%s}%s instead", s, s[:colon], s[colon:])
				return -1, 0, 0, false
			}
			return tid, 0, posMax, true
		}
		if tid < -1 {
			return tid, 0, 0, false
		}
	}
	tid = getid(s[:colon-quoted])
	if tid < 0 {
		return tid, 0, 0, false
	}
	rest := s[colon+1:]
	v, stop := parseDecimal(rest, true)
	beg = v - 1
	hy := rest[stop:]
	if beg < 0 {
		if beg != -1 && len(hy) > 0 && hy[0] == '-' && len(rest) > 0 {
			Errorf("hts_parse_region] Coordinates must be > 0")
			return tid, 0, 0, false
		}
		if len(hy) == 0 || isDigit(hy[0]) || hy[0] == ',' {
			if beg == -1 {
				end = posMax
			} else {
				end = -(beg + 1)
			}
			return tid, 0, end, true
		} else if beg < -1 {
			Errorf("hts_parse_region] Unexpected string \"%s\" after region", hy)
			return tid, 0, 0, false
		}
	}
	if len(hy) == 0 {
		end = posMax
	} else if hy[0] == '-' {
		v2, stop2 := parseDecimal(hy[1:], true)
		end = v2
		after := hy[1:][stop2:]
		if stop2 == 0 {
			after = hy[1:]
		}
		if len(after) > 0 && after[0] != ',' {
			Errorf("hts_parse_region] Unexpected string \"%s\" after region", after)
			return tid, 0, 0, false
		}
	} else {
		Errorf("hts_parse_region] Unexpected string \"%s\" after region", hy)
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

// QueryString is hts_itr_querys.
func (idx *Index) QueryString(h *Header, reg string) *Iter {
	switch reg {
	case ".":
		return idx.Query(IdxStart, 0, 0)
	case "*":
		return idx.Query(IdxNoCoor, 0, 0)
	}
	tid, beg, end, ok := ParseRegion(h, reg)
	if !ok {
		return nil
	}
	return idx.Query(tid, beg, end)
}
