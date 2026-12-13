package vcf

import (
	"encoding/binary"
	"math"
)

// BCF typed-value types (BCF_BT_*).
const (
	BtNull  = 0
	BtInt8  = 1
	BtInt16 = 2
	BtInt32 = 3
	BtInt64 = 4
	BtFloat = 5
	BtChar  = 7
)

const (
	Int8Missing   = -128
	Int8VecEnd    = -127
	Int16Missing  = -32768
	Int16VecEnd   = -32767
	Int32Missing  = math.MinInt32
	Int32VecEnd   = math.MinInt32 + 1
	FloatMissing  = 0x7F800001
	FloatVecEnd   = 0x7F800002
	maxBtInt8     = 0x7f
	minBtInt8     = -120
	maxBtInt16    = 0x7fff
	minBtInt16    = -32760
	maxBtInt32    = 0x7fffffff
	minBtInt32    = -2147483640
	strMissing    = BtChar
	errCtgUndef   = 1
	errTagUndef   = 2
	errNcols      = 4
	errLimits     = 8
	errChar       = 16
	errCtgInvalid = 32
	errTagInvalid = 64
)

var typeShift = [8]uint{0, 0, 1, 2, 3, 2, 0, 0}

// Record is bcf1_t: the fixed fields and the BCF-encoded blocks.
type Record struct {
	Rid     int
	Pos     int64 // 0-based
	Rlen    int64
	Qual    uint32 // float bits (missing: FloatMissing)
	NAllele int
	NInfo   int
	NFmt    int
	NSample int
	Shared  []byte
	Indiv   []byte
	Errcode int
	// MaxUnpack is bcf1_t.max_unpack: when set, ParseLine stops after the columns it names (UnStr: up to QUAL,
	// UnFlt: FILTER, UnInfo: INFO), as vcf_parse does for bcftools query. Kept across Reset.
	MaxUnpack int

	unpacked bool
	ID       string
	Alleles  []string
	AlLen    []int // raw allele lengths (an empty one prints as ".")
	Flt      []int
	Info     []InfoField
	Fmt      []FmtField
	offInfo  int // offset of INFO in Shared
}

// InfoField is bcf_info_t (raw typed value).
type InfoField struct {
	Key  int
	Type int
	Len  int
	Data []byte // Len values of Type
}

// FmtField is bcf_fmt_t.
type FmtField struct {
	ID   int
	Type int
	N    int    // values per sample
	Data []byte // NSample*N values
}

func (f *FmtField) Size() int { return f.N << typeShift[f.Type] }

// QualF returns QUAL as float32 (NaN-boxed missing included).
func (r *Record) QualF() float32 { return math.Float32frombits(r.Qual) }

// ---- encoding (bcf_enc_*) ----

func encSize(s []byte, size, typ int) []byte {
	if size < 15 {
		return append(s, byte(size<<4|typ))
	}
	s = append(s, byte(15<<4|typ))
	switch {
	case size < 128:
		return append(s, 1<<4|BtInt8, byte(size))
	case size < 32768:
		s = append(s, 1<<4|BtInt16)
		return binary.LittleEndian.AppendUint16(s, uint16(size))
	default:
		s = append(s, 1<<4|BtInt32)
		return binary.LittleEndian.AppendUint32(s, uint32(size))
	}
}

func encInt1(s []byte, x int32) []byte {
	switch {
	case x == Int32VecEnd:
		return append(s, 1<<4|BtInt8, byte(0x81))
	case x == Int32Missing:
		return append(s, 1<<4|BtInt8, byte(0x80))
	case x <= maxBtInt8 && x >= minBtInt8:
		return append(s, 1<<4|BtInt8, byte(int8(x)))
	case x <= maxBtInt16 && x >= minBtInt16:
		s = append(s, 1<<4|BtInt16)
		return binary.LittleEndian.AppendUint16(s, uint16(int16(x)))
	default:
		s = append(s, 1<<4|BtInt32)
		return binary.LittleEndian.AppendUint32(s, uint32(x))
	}
}

// encVint is bcf_enc_vint.
func encVint(s []byte, a []int32, wsize int) []byte {
	n := len(a)
	if n <= 0 {
		return encSize(s, 0, BtNull)
	}
	if n == 1 {
		return encInt1(s, a[0])
	}
	if wsize <= 0 {
		wsize = n
	}
	max, min := int32(math.MinInt32), int32(math.MaxInt32)
	for _, v := range a {
		if max < v {
			max = v
		}
		if min > v && v > math.MinInt32+1 {
			min = v
		}
	}
	switch {
	case max <= maxBtInt8 && min >= minBtInt8:
		s = encSize(s, wsize, BtInt8)
		for _, v := range a {
			switch v {
			case Int32VecEnd:
				s = append(s, 0x81)
			case Int32Missing:
				s = append(s, 0x80)
			default:
				s = append(s, byte(int8(v)))
			}
		}
	case max <= maxBtInt16 && min >= minBtInt16:
		s = encSize(s, wsize, BtInt16)
		for _, v := range a {
			x := int16(v)
			switch v {
			case Int32VecEnd:
				x = Int16VecEnd
			case Int32Missing:
				x = Int16Missing
			}
			s = binary.LittleEndian.AppendUint16(s, uint16(x))
		}
	default:
		s = encSize(s, wsize, BtInt32)
		for _, v := range a {
			s = binary.LittleEndian.AppendUint32(s, uint32(v))
		}
	}
	return s
}

func encVfloat(s []byte, a []uint32) []byte {
	s = encSize(s, len(a), BtFloat)
	for _, v := range a {
		s = binary.LittleEndian.AppendUint32(s, v)
	}
	return s
}

func encVchar(s []byte, a []byte) []byte {
	s = encSize(s, len(a), BtChar)
	return append(s, a...)
}

// ---- decoding ----

func decSize(p []byte) (size, typ, n int) {
	typ = int(p[0] & 0xf)
	size = int(p[0] >> 4)
	if size != 15 {
		return size, typ, 1
	}
	v, m := decTypedInt1(p[1:])
	return int(v), typ, 1 + m
}

func decTypedInt1(p []byte) (int32, int) {
	switch p[0] & 0xf {
	case BtInt8:
		return int32(int8(p[1])), 2
	case BtInt16:
		return int32(int16(binary.LittleEndian.Uint16(p[1:]))), 3
	case BtInt32:
		return int32(binary.LittleEndian.Uint32(p[1:])), 5
	case BtInt64:
		return int32(int64(binary.LittleEndian.Uint64(p[1:]))), 9
	}
	return 0, 1
}

// GetInt returns value i of a typed array as int64 (with missing/vector-end mapped
// to Int32Missing/Int32VecEnd).
func GetInt(typ int, d []byte, i int) int64 {
	switch typ {
	case BtInt8:
		v := int8(d[i])
		if v == Int8Missing {
			return Int32Missing
		}
		if v == Int8VecEnd {
			return Int32VecEnd
		}
		return int64(v)
	case BtInt16:
		v := int16(binary.LittleEndian.Uint16(d[2*i:]))
		if v == Int16Missing {
			return Int32Missing
		}
		if v == Int16VecEnd {
			return Int32VecEnd
		}
		return int64(v)
	case BtInt32:
		return int64(int32(binary.LittleEndian.Uint32(d[4*i:])))
	case BtInt64:
		return int64(binary.LittleEndian.Uint64(d[8*i:]))
	case BtFloat:
		return int64(binary.LittleEndian.Uint32(d[4*i:]))
	case BtChar:
		return int64(d[i])
	}
	return 0
}

func GetFloatBits(d []byte, i int) uint32 { return binary.LittleEndian.Uint32(d[4*i:]) }

// Unpack decodes ID, alleles, FILTER, INFO and FORMAT (bcf_unpack(BCF_UN_ALL)).
func (r *Record) Unpack() {
	if r.unpacked {
		return
	}
	r.unpacked = true
	p := r.Shared
	// ID
	n, t, m := decSize(p)
	p = p[m:]
	ln := n << typeShift[t]
	r.ID = fmtSizedChars(p[:ln], n, t)
	p = p[ln:]
	r.Alleles = r.Alleles[:0]
	r.AlLen = r.AlLen[:0]
	for i := 0; i < r.NAllele; i++ {
		n, t, m = decSize(p)
		p = p[m:]
		ln = n << typeShift[t]
		r.AlLen = append(r.AlLen, n)
		r.Alleles = append(r.Alleles, fmtSizedChars(p[:ln], n, t))
		p = p[ln:]
	}
	r.Flt = r.Flt[:0]
	if len(p) == 0 { // parsed with MaxUnpack UnStr: the shared data ends after the alleles
		r.offInfo = len(r.Shared)
		r.Info = r.Info[:0]
		r.Fmt = r.Fmt[:0]
		return
	}
	if p[0]>>4 != 0 {
		n, t, m = decSize(p)
		p = p[m:]
		for i := 0; i < n; i++ {
			r.Flt = append(r.Flt, int(GetInt(t, p, i)))
		}
		p = p[n<<typeShift[t]:]
	} else {
		p = p[1:]
	}
	r.offInfo = len(r.Shared) - len(p)
	r.Info = r.Info[:0]
	for i := 0; i < r.NInfo; i++ {
		key, m1 := decTypedInt1(p)
		p = p[m1:]
		n, t, m = decSize(p)
		p = p[m:]
		ln = n << typeShift[t]
		r.Info = append(r.Info, InfoField{Key: int(key), Type: t, Len: n, Data: p[:ln]})
		p = p[ln:]
	}
	r.Fmt = r.Fmt[:0]
	q := r.Indiv
	for i := 0; i < r.NFmt && len(q) > 0; i++ {
		id, m1 := decTypedInt1(q)
		q = q[m1:]
		n, t, m = decSize(q)
		q = q[m:]
		ln = r.NSample * (n << typeShift[t])
		r.Fmt = append(r.Fmt, FmtField{ID: int(id), Type: t, N: n, Data: q[:ln]})
		q = q[ln:]
	}
}

// fmtSizedChars is bcf_fmt_array on a sized char array (ID/allele): "." when empty.
func fmtSizedChars(d []byte, n, t int) string {
	b := FmtArray(nil, n, t, d)
	return string(b)
}

// Reset clears a record for reuse.
func (r *Record) Reset() {
	*r = Record{Shared: r.Shared[:0], Indiv: r.Indiv[:0], Alleles: r.Alleles[:0], Flt: r.Flt[:0], Info: r.Info[:0], Fmt: r.Fmt[:0],
		MaxUnpack: r.MaxUnpack}
}

// BCF_UN_* for MaxUnpack.
const (
	UnStr  = 1
	UnFlt  = 2
	UnInfo = 4
	UnFmt  = 8
)

// Clone makes an independent copy (packed form).
func (r *Record) Clone() *Record {
	c := &Record{Rid: r.Rid, Pos: r.Pos, Rlen: r.Rlen, Qual: r.Qual, NAllele: r.NAllele, NInfo: r.NInfo, NFmt: r.NFmt,
		NSample: r.NSample, Errcode: r.Errcode}
	c.Shared = append([]byte(nil), r.Shared...)
	c.Indiv = append([]byte(nil), r.Indiv...)
	return c
}

// Repack rebuilds Shared/Indiv from the unpacked fields (bcf1_sync).
func (r *Record) Repack() {
	var s []byte
	if r.ID == "." || r.ID == "" {
		s = encSize(s, 0, BtChar)
	} else {
		s = encVchar(s, []byte(r.ID))
	}
	for _, a := range r.Alleles {
		s = encVchar(s, []byte(a))
	}
	if len(r.Flt) == 0 {
		s = encSize(s, 0, BtNull)
	} else {
		v := make([]int32, len(r.Flt))
		for i, f := range r.Flt {
			v[i] = int32(f)
		}
		s = encVint(s, v, -1)
	}
	for _, f := range r.Info {
		s = encInt1(s, int32(f.Key))
		s = encSize(s, f.Len, f.Type)
		s = append(s, f.Data...)
	}
	var d []byte
	for _, f := range r.Fmt {
		d = encInt1(d, int32(f.ID))
		d = encSize(d, f.N, f.Type)
		d = append(d, f.Data...)
	}
	r.Shared, r.Indiv = s, d
	r.NAllele, r.NInfo, r.NFmt = len(r.Alleles), len(r.Info), len(r.Fmt)
	r.unpacked = false
	r.Unpack()
}

// FindInfo returns the INFO field with key id, or nil.
func (r *Record) FindInfo(id int) *InfoField {
	for i := range r.Info {
		if r.Info[i].Key == id {
			return &r.Info[i]
		}
	}
	return nil
}

func (r *Record) FindFmt(id int) *FmtField {
	for i := range r.Fmt {
		if r.Fmt[i].ID == id {
			return &r.Fmt[i]
		}
	}
	return nil
}

// ---- BCF binary record I/O ----

// AppendBCF appends the record as BCF bytes (bcf_write1 body).
func (r *Record) AppendBCF(dst []byte) []byte {
	le := binary.LittleEndian
	dst = le.AppendUint32(dst, uint32(len(r.Shared)+24))
	dst = le.AppendUint32(dst, uint32(len(r.Indiv)))
	dst = le.AppendUint32(dst, uint32(int32(r.Rid)))
	dst = le.AppendUint32(dst, uint32(int32(r.Pos)))
	dst = le.AppendUint32(dst, uint32(int32(r.Rlen)))
	dst = le.AppendUint32(dst, r.Qual)
	dst = le.AppendUint32(dst, uint32(r.NInfo)|uint32(r.NAllele)<<16)
	dst = le.AppendUint32(dst, uint32(r.NSample)|uint32(r.NFmt)<<24)
	dst = append(dst, r.Shared...)
	return append(dst, r.Indiv...)
}

var (
	i32VecEnd  int32 = Int32VecEnd
	i32Missing int32 = Int32Missing
	u32VecEnd        = uint32(i32VecEnd)
	u32Missing       = uint32(i32Missing)
)
