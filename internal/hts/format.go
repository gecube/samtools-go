package hts

import (
	"encoding/binary"
	"errors"
	"math"
	"strconv"
)

const nt16Str = "=ACMGRSVTWYHKDBN"

var errBadAux = errors.New("corrupted aux data")

// AppendSAM appends the SAM line of b without the newline (sam_format1).
func AppendSAM(dst []byte, h *Header, b *Record) ([]byte, error) {
	d := b.Data
	lq := int(b.LQname) - 1 - int(b.LExtranul)
	if lq < 0 {
		lq = 0
	}
	dst = append(dst, d[:lq]...)
	dst = append(dst, '\t')
	dst = strconv.AppendUint(dst, uint64(b.Flag), 10)
	dst = append(dst, '\t')
	if b.Tid >= 0 {
		dst = append(dst, h.TargetName[b.Tid]...)
		dst = append(dst, '\t')
	} else {
		dst = append(dst, '*', '\t')
	}
	dst = strconv.AppendInt(dst, b.Pos+1, 10)
	dst = append(dst, '\t')
	dst = strconv.AppendUint(dst, uint64(b.Qual), 10)
	dst = append(dst, '\t')
	if b.NCigar > 0 {
		co := b.cigarOff()
		for i := 0; i < int(b.NCigar); i++ {
			c := binary.LittleEndian.Uint32(d[co+4*i:])
			dst = strconv.AppendUint(dst, uint64(c>>4), 10)
			op := c & 0xf
			if op < 10 {
				dst = append(dst, cigarStr[op])
			} else {
				dst = append(dst, '?')
			}
		}
	} else {
		dst = append(dst, '*')
	}
	dst = append(dst, '\t')
	switch {
	case b.Mtid < 0:
		dst = append(dst, '*', '\t')
	case b.Mtid == b.Tid:
		dst = append(dst, '=', '\t')
	default:
		dst = append(dst, h.TargetName[b.Mtid]...)
		dst = append(dst, '\t')
	}
	dst = strconv.AppendInt(dst, b.Mpos+1, 10)
	dst = append(dst, '\t')
	dst = strconv.AppendInt(dst, b.Isize, 10)
	dst = append(dst, '\t')
	if n := int(b.LQseq); n > 0 {
		s := d[b.seqOff():]
		for i := 0; i+1 < n; i += 2 {
			x := s[i>>1]
			dst = append(dst, nt16Str[x>>4], nt16Str[x&0xf])
		}
		if n&1 != 0 {
			dst = append(dst, nt16Str[s[n>>1]>>4])
		}
		dst = append(dst, '\t')
		q := d[b.qualOff():]
		if q[0] == 0xff {
			dst = append(dst, '*')
		} else {
			for _, c := range q[:n] {
				dst = append(dst, c+33)
			}
		}
	} else {
		dst = append(dst, '*', '\t', '*')
	}
	s := b.auxOff()
	end := len(d)
	for end-s >= 4 {
		dst = append(dst, '\t')
		var err error
		dst, s, err = appendAux1(dst, d, s, end)
		if err != nil {
			return dst, err
		}
	}
	return dst, nil
}

// appendAux1 is sam_format_aux1 for the tag starting at d[s] (key, type).
func appendAux1(dst []byte, d []byte, s, end int) ([]byte, int, error) {
	dst = append(dst, d[s], d[s+1], ':')
	typ := d[s+2]
	s += 3
	le := binary.LittleEndian
	switch typ {
	case 'C':
		dst = append(dst, 'i', ':')
		dst = strconv.AppendUint(dst, uint64(d[s]), 10)
		s++
	case 'c':
		dst = append(dst, 'i', ':')
		dst = strconv.AppendInt(dst, int64(int8(d[s])), 10)
		s++
	case 'S':
		if end-s < 2 {
			return dst, s, errBadAux
		}
		dst = append(dst, 'i', ':')
		dst = strconv.AppendUint(dst, uint64(le.Uint16(d[s:])), 10)
		s += 2
	case 's':
		if end-s < 2 {
			return dst, s, errBadAux
		}
		dst = append(dst, 'i', ':')
		dst = strconv.AppendInt(dst, int64(int16(le.Uint16(d[s:]))), 10)
		s += 2
	case 'I':
		if end-s < 4 {
			return dst, s, errBadAux
		}
		dst = append(dst, 'i', ':')
		dst = strconv.AppendUint(dst, uint64(le.Uint32(d[s:])), 10)
		s += 4
	case 'i':
		if end-s < 4 {
			return dst, s, errBadAux
		}
		dst = append(dst, 'i', ':')
		dst = strconv.AppendInt(dst, int64(int32(le.Uint32(d[s:]))), 10)
		s += 4
	case 'A':
		dst = append(dst, 'A', ':', d[s])
		s++
	case 'f':
		if end-s < 4 {
			return dst, s, errBadAux
		}
		dst = append(dst, 'f', ':')
		dst = AppendCG(dst, float64(math.Float32frombits(le.Uint32(d[s:]))))
		s += 4
	case 'd':
		if end-s < 8 {
			return dst, s, errBadAux
		}
		dst = append(dst, 'd', ':')
		dst = AppendCG(dst, math.Float64frombits(le.Uint64(d[s:])))
		s += 8
	case 'Z', 'H':
		// H is printed as stored (biogo's sam.Aux hex-encodes it again:
		// findings/biogo-hex-tag.md).
		dst = append(dst, typ, ':')
		st := s
		for s < end && d[s] != 0 {
			s++
		}
		dst = append(dst, d[st:s]...)
		if s >= end {
			return dst, s, errBadAux
		}
		s++
	case 'B':
		sub := d[s]
		s++
		var size int
		switch sub {
		case 'A', 'c', 'C':
			size = 1
		case 's', 'S':
			size = 2
		case 'i', 'I', 'f':
			size = 4
		}
		if size == 0 || end-s < 4 {
			return dst, s, errBadAux
		}
		n := le.Uint32(d[s:])
		s += 4
		if uint64(end-s)/uint64(size) < uint64(n) {
			return dst, s, errBadAux
		}
		dst = append(dst, 'B', ':', sub)
		switch sub {
		case 'c':
			for i := uint32(0); i < n; i++ {
				dst = append(dst, ',')
				dst = strconv.AppendInt(dst, int64(int8(d[s])), 10)
				s++
			}
		case 'C':
			for i := uint32(0); i < n; i++ {
				dst = append(dst, ',')
				dst = strconv.AppendUint(dst, uint64(d[s]), 10)
				s++
			}
		case 's':
			for i := uint32(0); i < n; i++ {
				dst = append(dst, ',')
				dst = strconv.AppendInt(dst, int64(int16(le.Uint16(d[s:]))), 10)
				s += 2
			}
		case 'S':
			for i := uint32(0); i < n; i++ {
				dst = append(dst, ',')
				dst = strconv.AppendUint(dst, uint64(le.Uint16(d[s:])), 10)
				s += 2
			}
		case 'i':
			for i := uint32(0); i < n; i++ {
				dst = append(dst, ',')
				dst = strconv.AppendInt(dst, int64(int32(le.Uint32(d[s:]))), 10)
				s += 4
			}
		case 'I':
			for i := uint32(0); i < n; i++ {
				dst = append(dst, ',')
				dst = strconv.AppendUint(dst, uint64(le.Uint32(d[s:])), 10)
				s += 4
			}
		case 'f':
			for i := uint32(0); i < n; i++ {
				dst = append(dst, ',')
				dst = AppendKputd(dst, float64(math.Float32frombits(le.Uint32(d[s:]))))
				s += 4
			}
		default:
			return dst, s, errBadAux
		}
	default:
		return dst, s, errBadAux
	}
	return dst, s, nil
}
