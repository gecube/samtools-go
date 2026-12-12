package hts

import "math"

func mathFloat32bits(f float32) uint32 { return math.Float32bits(f) }
func mathFloat64bits(f float64) uint64 { return math.Float64bits(f) }

// SeqOff, QualOff and AuxOff are the offsets of the record's parts in Data.
func (b *Record) SeqOff() int  { return b.seqOff() }
func (b *Record) QualOff() int { return b.qualOff() }
func (b *Record) AuxOff() int  { return b.auxOff() }
func (b *Record) CigarOff() int {
	return b.cigarOff()
}

// SkipAux is htslib's skip_aux from the type byte at s; -1 when corrupt.
func SkipAux(d []byte, s, end int) int { return skipAux(d, s, end) }

// AuxFind is bam_aux_get as samtools sees it: corrupt aux reads as absent.
func (b *Record) AuxFind(tag string) int {
	r := b.auxGet(tag)
	if r < 0 {
		return -1
	}
	return r
}

// AuxAppend is bam_aux_append: tag, type and the raw value bytes.
func (b *Record) AuxAppend(tag string, ty byte, val []byte) {
	b.Data = append(b.Data, tag[0], tag[1], ty)
	b.Data = append(b.Data, val...)
}

// AuxZBytes is bam_aux2Z as bytes (nil, false for other types).
func (b *Record) AuxZBytes(off int) ([]byte, bool) {
	d := b.Data
	if d[off] != 'Z' && d[off] != 'H' {
		return nil, false
	}
	s := d[off+1:]
	for i, c := range s {
		if c == 0 {
			return s[:i], true
		}
	}
	return s, true
}

// Aux2i is bam_aux2i: an integer tag's value, 0 for other types.
func Aux2i(d []byte, s int) int64 {
	switch d[s] {
	case 'c':
		return int64(int8(d[s+1]))
	case 'C':
		return int64(d[s+1])
	case 's':
		return int64(int16(uint16(d[s+1]) | uint16(d[s+2])<<8))
	case 'S':
		return int64(uint16(d[s+1]) | uint16(d[s+2])<<8)
	case 'i':
		return int64(int32(uint32(d[s+1]) | uint32(d[s+2])<<8 | uint32(d[s+3])<<16 | uint32(d[s+4])<<24))
	case 'I':
		return int64(uint32(d[s+1]) | uint32(d[s+2])<<8 | uint32(d[s+3])<<16 | uint32(d[s+4])<<24)
	}
	return 0
}

// AuxUpdateStr is bam_aux_update_str(b, tag, strlen(val)+1, val).
func (b *Record) AuxUpdateStr(tag string, val []byte) bool {
	s := b.auxGet(tag)
	if s == -2 {
		return false
	}
	nv := append(append([]byte{}, val...), 0)
	if s == -1 {
		b.AuxAppend(tag, 'Z', nv)
		return true
	}
	if b.Data[s] != 'Z' {
		Errorf("bam_aux_update_str] Called bam_aux_update_str for type '%c' instead of 'Z'", b.Data[s])
		return false
	}
	e := len(b.Data)
	for i := s + 1; i < len(b.Data); i++ {
		if b.Data[i] == 0 {
			e = i + 1
			break
		}
	}
	rest := append([]byte{}, b.Data[e:]...)
	b.Data = append(append(b.Data[:s+1], nv...), rest...)
	return true
}

// AuxUpdateInt is bam_aux_update_int.
func (b *Record) AuxUpdateInt(tag string, val int64) bool {
	if val < math.MinInt32 || val > math.MaxUint32 {
		return false
	}
	var sz int
	var ty byte
	if val < 0 {
		switch {
		case val >= -128:
			sz, ty = 1, 'c'
		case val >= -32768:
			sz, ty = 2, 's'
		default:
			sz, ty = 4, 'i'
		}
	} else {
		switch {
		case val <= 255:
			sz, ty = 1, 'C'
		case val <= 65535:
			sz, ty = 2, 'S'
		default:
			sz, ty = 4, 'I'
		}
	}
	s := b.auxGet(tag)
	if s == -2 {
		return false
	}
	v := uint64(val)
	if s == -1 {
		b.Data = append(b.Data, tag[0], tag[1], ty)
		for k := 0; k < sz; k++ {
			b.Data = append(b.Data, byte(v>>(8*k)))
		}
		return true
	}
	var osz int
	switch b.Data[s] {
	case 'c', 'C', 'A':
		osz = 1
	case 's', 'S':
		osz = 2
	case 'i', 'I', 'f':
		osz = 4
	default:
		return false
	}
	if osz < sz {
		rest := append([]byte{}, b.Data[s+1+osz:]...)
		b.Data = append(append(b.Data[:s+1], make([]byte, sz)...), rest...)
	} else {
		sz = osz
		if val < 0 {
			ty = "\x00cs\x00i"[osz]
		} else {
			ty = "\x00CS\x00I"[osz]
		}
	}
	b.Data[s] = ty
	for k := 0; k < sz; k++ {
		b.Data[s+1+k] = byte(v >> (8 * k))
	}
	return true
}

// Cigar2RQLens returns the reference and query lengths of the CIGAR.
func (b *Record) Cigar2RQLens() (int64, int64) { return b.cigar2rqlens() }

// Float32At reads a little-endian float32 at d[o].
func Float32At(d []byte, o int) float32 {
	return math.Float32frombits(uint32(d[o]) | uint32(d[o+1])<<8 | uint32(d[o+2])<<16 | uint32(d[o+3])<<24)
}
