package hts

import (
	"encoding/binary"
	"errors"
	"slices"
)

// NewIndex is hts_idx_init(n, fmt, offset0, min_shift, n_lvls) for CSI/TBI.
func NewIndex(n int, offset0 uint64, minShift, nLvls int) *Index {
	idx := &Index{minShift: minShift, nLvls: nLvls}
	idx.nBins = ((1 << (3*idx.nLvls + 3)) - 1) / 7
	idx.z.saveTid, idx.z.lastTid = -1, -1
	idx.z.saveBin, idx.z.lastBin = 0xffffffff, 0xffffffff
	idx.z.saveOff, idx.z.lastOff, idx.z.offBeg, idx.z.offEnd = offset0, offset0, offset0, offset0
	idx.z.lastCoor = 0xffffffff
	idx.n = n
	idx.bidx = make([]*binHash, n)
	idx.lidx = make([]lidx, n)
	return idx
}

// PushAny is hts_idx_push without the BAI range check (CSI/TBI).
func (idx *Index) PushAny(tid int, beg, end int64, offset uint64, isMapped bool) error {
	if tid >= 0 && (beg > idx.maxPos() || end > idx.maxPos()) {
		Errorf("hts_idx_check_range] Region %d..%d cannot be stored in a %s index. Try using a csi index", beg, end,
			map[bool]string{true: "tbi", false: "csi"}[idx.minShift == 14 && idx.nLvls == 5])
		return errors.New("range")
	}
	return idx.Push(tid, beg, end, offset, isMapped)
}

// N is the number of references.
func (idx *Index) N() int { return idx.n }

// AppendCSI writes the uncompressed CSI bytes (hts_idx_save_as, HTS_FMT_CSI).
func (idx *Index) AppendCSI(dst, meta []byte) []byte {
	le := binary.LittleEndian
	dst = append(dst, "CSI\x01"...)
	dst = le.AppendUint32(dst, uint32(idx.minShift))
	dst = le.AppendUint32(dst, uint32(idx.nLvls))
	dst = le.AppendUint32(dst, uint32(len(meta)))
	dst = append(dst, meta...)
	return idx.appendCore(dst, meta, true)
}

// AppendTBI writes the uncompressed TBI bytes (meta is the tabix conf and names).
func (idx *Index) AppendTBI(dst, meta []byte) []byte {
	dst = append(dst, "TBI\x01"...)
	return idx.appendCore(dst, meta, false)
}

func (idx *Index) appendCore(dst, meta []byte, csi bool) []byte {
	le := binary.LittleEndian
	nids := idx.n
	vcf := len(meta) >= 4 && le.Uint32(meta) == 2 // TBX_VCF
	if vcf {
		nids = 0
		for i := 0; i < idx.n; i++ {
			if idx.bidx[i] != nil {
				nids++
			}
		}
	}
	dst = le.AppendUint32(dst, uint32(nids))
	if !csi && len(meta) > 0 {
		dst = append(dst, meta...)
	}
	for i := 0; i < idx.n; i++ {
		b := idx.bidx[i]
		l := &idx.lidx[i]
		if nids == idx.n || b != nil {
			if b == nil {
				dst = le.AppendUint32(dst, 0)
			} else {
				dst = le.AppendUint32(dst, b.size)
			}
		}
		if b != nil {
			for k := uint32(0); k != b.nBuckets; k++ {
				if !b.exist(k) {
					continue
				}
				p := b.vals[k]
				dst = le.AppendUint32(dst, b.keys[k])
				if csi {
					dst = le.AppendUint64(dst, p.loff)
				}
				dst = le.AppendUint32(dst, uint32(len(p.list)))
				for _, c := range p.list {
					dst = le.AppendUint64(dst, c.u)
					dst = le.AppendUint64(dst, c.v)
				}
			}
		}
		if !csi {
			dst = le.AppendUint32(dst, uint32(l.n))
			for j := 0; j < l.n; j++ {
				dst = le.AppendUint64(dst, l.offset[j])
			}
		}
	}
	return le.AppendUint64(dst, idx.nNoCoor)
}

// Loaded is a CSI/TBI index read back for queries: per reference the
// chunks of every bin, the meta block, and (TBI) min_shift/levels.
type Loaded struct {
	MinShift, NLvls int
	Meta            []byte
	Refs            []LoadedRef
	NNoCoor         uint64
	TBI             bool
}

type LoadedRef struct {
	Bins   map[uint32][][2]uint64
	Loff   map[uint32]uint64
	Linear []uint64
	Stats  [2]uint64 // mapped, unmapped from the meta bin
	Has    bool
}

// LoadCSITBI parses decompressed CSI or TBI bytes.
func LoadCSITBI(b []byte) (*Loaded, error) {
	le := binary.LittleEndian
	bad := errors.New("invalid index")
	if len(b) < 8 {
		return nil, bad
	}
	L := &Loaded{}
	p := 4
	u32 := func() (uint32, error) {
		if p+4 > len(b) {
			return 0, bad
		}
		v := le.Uint32(b[p:])
		p += 4
		return v, nil
	}
	u64 := func() (uint64, error) {
		if p+8 > len(b) {
			return 0, bad
		}
		v := le.Uint64(b[p:])
		p += 8
		return v, nil
	}
	csi := false
	switch string(b[:4]) {
	case "CSI\x01":
		csi = true
		ms, _ := u32()
		nl, _ := u32()
		lm, err := u32()
		if err != nil || p+int(lm) > len(b) {
			return nil, bad
		}
		L.MinShift, L.NLvls = int(ms), int(nl)
		L.Meta = b[p : p+int(lm)]
		p += int(lm)
	case "TBI\x01":
		L.TBI = true
		L.MinShift, L.NLvls = 14, 5
	default:
		return nil, bad
	}
	n, err := u32()
	if err != nil {
		return nil, bad
	}
	if L.TBI {
		if p+28 > len(b) {
			return nil, bad
		}
		lnm := int(le.Uint32(b[p+24:]))
		if p+28+lnm > len(b) {
			return nil, bad
		}
		L.Meta = b[p : p+28+lnm]
		p += 28 + lnm
	}
	nBins := uint32(((1 << (3*L.NLvls + 3)) - 1) / 7)
	for i := 0; i < int(n); i++ {
		var r LoadedRef
		r.Bins = map[uint32][][2]uint64{}
		r.Loff = map[uint32]uint64{}
		nb, err := u32()
		if err != nil {
			return nil, bad
		}
		r.Has = nb > 0
		for j := 0; j < int(nb); j++ {
			bin, _ := u32()
			if csi {
				lo, _ := u64()
				r.Loff[bin] = lo
			}
			nc, err := u32()
			if err != nil {
				return nil, bad
			}
			ch := make([][2]uint64, 0, nc)
			for c := 0; c < int(nc); c++ {
				a, _ := u64()
				z, err := u64()
				if err != nil {
					return nil, bad
				}
				ch = append(ch, [2]uint64{a, z})
			}
			if bin == nBins+1 {
				if len(ch) >= 2 {
					r.Stats = [2]uint64{ch[1][0], ch[1][1]}
				}
				continue
			}
			r.Bins[bin] = ch
		}
		if !csi {
			nl, err := u32()
			if err != nil {
				return nil, bad
			}
			for j := 0; j < int(nl); j++ {
				v, _ := u64()
				r.Linear = append(r.Linear, v)
			}
		}
		L.Refs = append(L.Refs, r)
	}
	if p+8 <= len(b) {
		L.NNoCoor = le.Uint64(b[p:])
	}
	return L, nil
}

// MetaBinStats returns (mapped, unmapped) for ref i, and whether it has data.
func (L *Loaded) MetaBinStats(i int) (uint64, uint64, bool) {
	if i < 0 || i >= len(L.Refs) {
		return 0, 0, false
	}
	r := &L.Refs[i]
	return r.Stats[0], r.Stats[1], r.Has
}

// FirstOffset is the smallest chunk start of ref i (where its records begin).
func (L *Loaded) FirstOffset(i int) (uint64, bool) {
	if i < 0 || i >= len(L.Refs) {
		return 0, false
	}
	var best uint64
	ok := false
	for _, ch := range L.Refs[i].Bins {
		for _, c := range ch {
			if !ok || c[0] < best {
				best, ok = c[0], true
			}
		}
	}
	return best, ok
}

// SortedKeys returns the bins of ref i in ascending order (for tests).
func (L *Loaded) SortedKeys(i int) []uint32 {
	var k []uint32
	for b := range L.Refs[i].Bins {
		k = append(k, b)
	}
	slices.Sort(k)
	return k
}

// EOFMarker is the BGZF end-of-file block.
func EOFMarker() []byte { return append([]byte(nil), eofMarker...) }
