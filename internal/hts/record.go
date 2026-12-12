package hts

import (
	"encoding/binary"
)

// Record is htslib's bam1_t: the core fields and the variable data in
// memory layout (qname NUL-padded to a multiple of 4, cigar, seq, qual, aux).
type Record struct {
	Tid       int32
	Pos       int64
	Bin       uint16
	Qual      uint8
	LQname    uint16 // including padding (l_qname + l_extranul)
	LExtranul uint8
	Flag      uint16
	NCigar    uint32
	LQseq     int32
	Mtid      int32
	Mpos      int64
	Isize     int64
	Data      []byte
}

const (
	FPaired        = 0x1
	FProperPair    = 0x2
	FUnmap         = 0x4
	FMUnmap        = 0x8
	FReverse       = 0x10
	FMReverse      = 0x20
	FRead1         = 0x40
	FRead2         = 0x80
	FSecondary     = 0x100
	FQCFail        = 0x200
	FDup           = 0x400
	FSupplementary = 0x800
)

// Cigar op letters, BAM_CIGAR_STR.
const cigarStr = "MIDNSHP=XB"

// cigarType is BAM_CIGAR_TYPE: bit 1 consumes query, bit 2 consumes ref.
func cigarType(op uint32) int {
	return int((0x3C1A7 >> (op << 1)) & 3)
}

func (b *Record) cigarOff() int { return int(b.LQname) }
func (b *Record) seqOff() int   { return int(b.LQname) + int(b.NCigar)*4 }
func (b *Record) qualOff() int  { return b.seqOff() + (int(b.LQseq)+1)>>1 }
func (b *Record) auxOff() int   { return b.qualOff() + int(b.LQseq) }

// Cigar returns the i-th CIGAR word.
func (b *Record) Cigar(i int) uint32 {
	return binary.LittleEndian.Uint32(b.Data[b.cigarOff()+4*i:])
}

// Aux returns the aux bytes.
func (b *Record) Aux() []byte { return b.Data[b.auxOff():] }

// cigar2rqlens is bam_cigar2rqlens.
func (b *Record) cigar2rqlens() (rlen, qlen int64) {
	for k := 0; k < int(b.NCigar); k++ {
		c := b.Cigar(k)
		t := cigarType(c & 0xf)
		l := int64(c >> 4)
		if t&1 != 0 {
			qlen += l
		}
		if t&2 != 0 {
			rlen += l
		}
	}
	return
}

// EndPos is bam_endpos.
func (b *Record) EndPos() int64 {
	var rlen int64
	if b.Flag&FUnmap == 0 {
		rlen, _ = b.cigar2rqlens()
	}
	if rlen == 0 {
		rlen = 1
	}
	return b.Pos + rlen
}

// Reg2Bin is hts_reg2bin.
func Reg2Bin(beg, end int64, minShift, nLvls int) int {
	s, t := minShift, ((1<<((nLvls<<1)+nLvls))-1)/7
	end--
	for l := nLvls; l > 0; {
		if beg>>s == end>>s {
			return t + int(beg>>s)
		}
		l--
		s += 3
		t -= 1 << ((l << 1) + l)
	}
	return 0
}

// Read1 is bam_read1 followed by sam_read1's reference range check. It
// returns the record size (>= 0), -1 at the end of data, < -1 on error.
func (in *Input) Read1(h *Header, b *Record) int {
	var x [32]byte
	n, err := in.Read(x[:4])
	if n != 4 || err != nil {
		if n == 0 && err == nil {
			return -1
		}
		return -2
	}
	blockLen := int32(binary.LittleEndian.Uint32(x[:4]))
	if blockLen < 32 {
		return -4
	}
	if n, err := in.Read(x[:]); n != 32 || err != nil {
		return -3
	}
	b.Tid = int32(binary.LittleEndian.Uint32(x[0:]))
	b.Pos = int64(int32(binary.LittleEndian.Uint32(x[4:])))
	x2 := binary.LittleEndian.Uint32(x[8:])
	b.Bin = uint16(x2 >> 16)
	b.Qual = uint8(x2 >> 8)
	lQname := int(x2 & 0xff)
	extranul := 0
	if lQname%4 != 0 {
		extranul = 4 - lQname%4
	}
	x3 := binary.LittleEndian.Uint32(x[12:])
	b.Flag = uint16(x3 >> 16)
	b.NCigar = x3 & 0xffff
	b.LQseq = int32(binary.LittleEndian.Uint32(x[16:]))
	b.Mtid = int32(binary.LittleEndian.Uint32(x[20:]))
	b.Mpos = int64(int32(binary.LittleEndian.Uint32(x[24:])))
	b.Isize = int64(int32(binary.LittleEndian.Uint32(x[28:])))

	newLData := uint32(blockLen) - 32 + uint32(extranul)
	if newLData > 0x7fffffff || b.LQseq < 0 || lQname < 1 {
		return -4
	}
	if uint64(b.NCigar)<<2+uint64(lQname)+uint64(extranul)+(uint64(b.LQseq)+1)>>1+uint64(b.LQseq) > uint64(newLData) {
		return -4
	}
	if cap(b.Data) < int(newLData) {
		b.Data = make([]byte, newLData, newLData+newLData/4)
	}
	b.Data = b.Data[:newLData]
	if n, err := in.Read(b.Data[:lQname]); n != lQname || err != nil {
		return -4
	}
	if b.Data[lQname-1] != 0 {
		// fixup_missing_qname_nul
		if extranul > 0 {
			b.Data[lQname] = 0
			lQname++
			extranul--
		} else {
			b.Data = append(b.Data, 0, 0, 0, 0)
			b.Data[lQname] = 0
			lQname++
			extranul = 3
		}
	}
	for i := 0; i < extranul; i++ {
		b.Data[lQname+i] = 0
	}
	b.LQname = uint16(lQname + extranul)
	b.LExtranul = uint8(extranul)
	if len(b.Data) < int(b.LQname) {
		return -4
	}
	rest := b.Data[b.LQname:]
	if n, err := in.Read(rest); n != len(rest) || err != nil {
		return -4
	}
	t2c := b.tag2cigar()
	if t2c < 0 {
		return -4
	}
	if b.NCigar > 0 {
		rlen, qlen := b.cigar2rqlens()
		if b.Flag&FUnmap != 0 || rlen == 0 {
			rlen = 1
		}
		b.Bin = uint16(Reg2Bin(b.Pos, b.Pos+rlen, 14, 5))
		if t2c == 0 && b.LQseq > 0 && b.Flag&FUnmap == 0 && qlen != int64(b.LQseq) {
			Errorf("bam_read1] CIGAR and query sequence lengths differ for %s", b.QnameString())
			return -4
		}
	}
	if h != nil {
		nt := int32(len(h.TargetName))
		if b.Tid >= nt || b.Tid < -1 || b.Mtid >= nt || b.Mtid < -1 {
			return -3
		}
	}
	return 4 + int(blockLen)
}

// QnameString returns the read name as a C string.
func (b *Record) QnameString() string {
	q := b.Data[:b.LQname]
	for i, c := range q {
		if c == 0 {
			return string(q[:i])
		}
	}
	return string(q)
}

// auxType2Size is aux_type2size.
func auxType2Size(t byte) int {
	switch t {
	case 'A', 'c', 'C':
		return 1
	case 's', 'S':
		return 2
	case 'i', 'I', 'f':
		return 4
	case 'd':
		return 8
	case 'Z', 'H', 'B':
		return int(t)
	}
	return 0
}

// skipAux is htslib's skip_aux (sam.c): s points at the type byte.
// It returns the offset after the tag, or -1 when malformed.
func skipAux(d []byte, s, end int) int {
	if s >= end {
		return end
	}
	size := auxType2Size(d[s])
	s++
	switch size {
	case 'Z', 'H':
		for s < end && d[s] != 0 {
			s++
		}
		if s < end {
			return s + 1
		}
		return end
	case 'B':
		if end-s < 5 {
			return -1
		}
		size = auxType2Size(d[s])
		s++
		n := binary.LittleEndian.Uint32(d[s:])
		s += 4
		prod := uint32(size) * n // C: int * uint32_t wraps at 32 bits
		if size == 0 || int64(end-s) < int64(prod) {
			return -1
		}
		return s + int(prod)
	case 0:
		return -1
	default:
		if end-s < size {
			return -1
		}
		return s + size
	}
}

// auxGet is bam_aux_get: the offset of the type byte of tag, -1 if absent
// (ENOENT), -2 if the aux data is corrupt (EINVAL).
func (b *Record) auxGet(tag string) int {
	d := b.Data
	end := len(d)
	a := b.auxOff()
	if end-a <= 2 {
		return -1
	}
	s := a + 2
	for {
		if d[s-2] == tag[0] && d[s-1] == tag[1] {
			e := skipAux(d, s, end)
			if e < 0 {
				return -2
			}
			if (d[s] == 'Z' || d[s] == 'H') && d[e-1] != 0 {
				return -2
			}
			return s
		}
		next := skipAux(d, s, end)
		if next < 0 {
			return -2
		}
		if end-next <= 2 {
			return -1
		}
		s = next + 2
	}
}

// tag2cigar is bam_tag2cigar(b, 0, 0).
func (b *Record) tag2cigar() int {
	if b.NCigar == 0 {
		return 0
	}
	testCG := uint32(4) | uint32(b.LQseq)<<4
	if testCG != b.Cigar(0) {
		return 0
	}
	if b.Tid < 0 || b.Pos < 0 {
		return 0
	}
	cg := b.auxGet("CG")
	if cg == -1 {
		return 0
	}
	if cg < 0 {
		return -1
	}
	d := b.Data
	if d[cg] != 'B' || !(d[cg+1] == 'I' || d[cg+1] == 'i') {
		return 0
	}
	cgLen := binary.LittleEndian.Uint32(d[cg+2:])
	if cgLen < b.NCigar || cgLen >= 1<<29 {
		return 0
	}
	cigarSt := b.cigarOff()
	fake := int(b.NCigar) * 4
	n4 := int(cgLen) * 4
	cgSt := cg - 2
	cgEn := cgSt + 8 + n4
	if cgEn > len(d) {
		return -1
	}
	nd := make([]byte, 0, len(d)-fake-8)
	nd = append(nd, d[:cigarSt]...)
	nd = append(nd, d[cgSt+8:cgEn]...)
	nd = append(nd, d[cigarSt+fake:cgSt]...)
	nd = append(nd, d[cgEn:]...)
	b.Data = nd
	b.NCigar = cgLen
	if b.LQseq != 0 && b.NCigar != 0 {
		_, ql := b.cigar2rqlens()
		if ql != int64(b.LQseq) {
			Errorf("bam_tag2cigar] CIGAR and query sequence are of different length")
			return -1
		}
	}
	return 1
}

// AppendBAM appends the record in BAM encoding (bam_write1).
func (b *Record) AppendBAM(dst []byte) []byte {
	lq := int(b.LQname) - int(b.LExtranul)
	blockLen := uint32(len(b.Data) - int(b.LExtranul) + 32)
	if b.NCigar > 0xffff {
		blockLen += 16
	}
	dst = binary.LittleEndian.AppendUint32(dst, blockLen)
	dst = binary.LittleEndian.AppendUint32(dst, uint32(b.Tid))
	dst = binary.LittleEndian.AppendUint32(dst, uint32(b.Pos))
	dst = binary.LittleEndian.AppendUint32(dst, uint32(b.Bin)<<16|uint32(b.Qual)<<8|uint32(lq&0xff))
	if b.NCigar > 0xffff {
		dst = binary.LittleEndian.AppendUint32(dst, uint32(b.Flag)<<16|2)
	} else {
		dst = binary.LittleEndian.AppendUint32(dst, uint32(b.Flag)<<16|b.NCigar&0xffff)
	}
	dst = binary.LittleEndian.AppendUint32(dst, uint32(b.LQseq))
	dst = binary.LittleEndian.AppendUint32(dst, uint32(b.Mtid))
	dst = binary.LittleEndian.AppendUint32(dst, uint32(b.Mpos))
	dst = binary.LittleEndian.AppendUint32(dst, uint32(b.Isize))
	dst = append(dst, b.Data[:lq]...)
	if b.NCigar <= 0xffff {
		return append(dst, b.Data[b.LQname:]...)
	}
	rlen, _ := b.cigar2rqlens()
	dst = binary.LittleEndian.AppendUint32(dst, uint32(b.LQseq)<<4|4)
	dst = binary.LittleEndian.AppendUint32(dst, uint32(rlen)<<4|3)
	cigEnd := b.seqOff()
	dst = append(dst, b.Data[cigEnd:]...)
	dst = append(dst, "CGBI"...)
	dst = binary.LittleEndian.AppendUint32(dst, b.NCigar)
	return append(dst, b.Data[b.LQname:cigEnd]...)
}

// FilterAux is sam_view.c's adjust_tags: keep the aux fields for which
// keep(key) is true. It returns false when the aux data is malformed.
func (b *Record) FilterAux(keep func(key uint16) bool) bool {
	d := b.Data
	end := len(d)
	from := b.auxOff()
	to := from
	for from < end {
		var x uint16 = uint16(d[from]) << 8
		if from+1 < end {
			x |= uint16(d[from+1])
		}
		s := skipAux(d, from+2, end)
		if s < 0 {
			return false
		}
		if keep(x) {
			if to != from {
				copy(d[to:], d[from:s])
			}
			to += s - from
		}
		from = s
	}
	b.Data = d[:to]
	return true
}

// AuxGet is bam_aux_get: the offset of the tag's type byte, -1 when absent,
// -2 when the aux data is corrupt.
func (b *Record) AuxGet(tag string) int { return b.auxGet(tag) }

// AuxZ is bam_aux2Z: the string value of a Z or H tag at off.
func (b *Record) AuxZ(off int) (string, bool) {
	d := b.Data
	if d[off] != 'Z' && d[off] != 'H' {
		return "", false
	}
	s := d[off+1:]
	for i, c := range s {
		if c == 0 {
			return string(s[:i]), true
		}
	}
	return string(s), true
}

// AuxDel is bam_aux_del for the tag whose type byte is at off.
func (b *Record) AuxDel(off int) bool {
	next := skipAux(b.Data, off, len(b.Data))
	if next < 0 {
		return false
	}
	start := off - 2
	b.Data = append(b.Data[:start], b.Data[next:]...)
	return true
}

// AuxAppendZ is bam_aux_append(b, tag, 'Z', len(v)+1, v).
func (b *Record) AuxAppendZ(tag, v string) {
	b.Data = append(b.Data, tag[0], tag[1], 'Z')
	b.Data = append(b.Data, v...)
	b.Data = append(b.Data, 0)
}

// Qname returns the read name bytes (C string).
func (b *Record) Qname() []byte {
	q := b.Data[:b.LQname]
	for i, c := range q {
		if c == 0 {
			return q[:i]
		}
	}
	return q
}
