package hts

// binHash is klib's khash for KHASH_MAP_INIT_INT(bin, bins_t), ported
// operation by operation: the BAI writer walks the table in bucket order,
// so the bucket layout decides the byte order of the bins in the file.
type binHash struct {
	nBuckets, size, nOccupied, upperBound uint32
	flags                                 []uint32
	keys                                  []uint32
	vals                                  []*bins
}

type bins struct {
	loff uint64
	list []pair64
}

type pair64 struct{ u, v uint64 }

const hashUpper = 0.77

func isEmpty(f []uint32, i uint32) bool  { return (f[i>>4]>>((i&0xf)<<1))&2 != 0 }
func isDel(f []uint32, i uint32) bool    { return (f[i>>4]>>((i&0xf)<<1))&1 != 0 }
func isEither(f []uint32, i uint32) bool { return (f[i>>4]>>((i&0xf)<<1))&3 != 0 }
func setIsEmptyFalse(f []uint32, i uint32) {
	f[i>>4] &^= 2 << ((i & 0xf) << 1)
}
func setIsBothFalse(f []uint32, i uint32) {
	f[i>>4] &^= 3 << ((i & 0xf) << 1)
}
func setIsDelTrue(f []uint32, i uint32) {
	f[i>>4] |= 1 << ((i & 0xf) << 1)
}
func fsize(m uint32) uint32 {
	if m < 16 {
		return 1
	}
	return m >> 4
}

func roundup32(x uint32) uint32 {
	if x == 0 {
		return 0
	}
	x--
	x |= x >> 1
	x |= x >> 2
	x |= x >> 4
	x |= x >> 8
	x |= x >> 16
	if x != 0xffffffff {
		x++
	}
	return x
}

func (h *binHash) get(key uint32) uint32 {
	if h.nBuckets == 0 {
		return 0
	}
	mask := h.nBuckets - 1
	i := key & mask
	last := i
	var step uint32
	for !isEmpty(h.flags, i) && (isDel(h.flags, i) || h.keys[i] != key) {
		step++
		i = (i + step) & mask
		if i == last {
			return h.nBuckets
		}
	}
	if isEither(h.flags, i) {
		return h.nBuckets
	}
	return i
}

func (h *binHash) resize(newN uint32) {
	newN = roundup32(newN)
	if newN < 4 {
		newN = 4
	}
	if h.size >= uint32(float64(newN)*hashUpper+0.5) {
		return
	}
	newFlags := make([]uint32, fsize(newN))
	for i := range newFlags {
		newFlags[i] = 0xaaaaaaaa
	}
	if h.nBuckets < newN {
		k := make([]uint32, newN)
		copy(k, h.keys)
		h.keys = k
		v := make([]*bins, newN)
		copy(v, h.vals)
		h.vals = v
	}
	newMask := newN - 1
	for j := uint32(0); j != h.nBuckets; j++ {
		if isEither(h.flags, j) {
			continue
		}
		key := h.keys[j]
		val := h.vals[j]
		setIsDelTrue(h.flags, j)
		for {
			var step uint32
			i := key & newMask
			for !isEmpty(newFlags, i) {
				step++
				i = (i + step) & newMask
			}
			setIsEmptyFalse(newFlags, i)
			if i < h.nBuckets && !isEither(h.flags, i) {
				h.keys[i], key = key, h.keys[i]
				h.vals[i], val = val, h.vals[i]
				setIsDelTrue(h.flags, i)
			} else {
				h.keys[i] = key
				h.vals[i] = val
				break
			}
		}
	}
	if h.nBuckets > newN {
		h.keys = h.keys[:newN]
		h.vals = h.vals[:newN]
	}
	h.flags = newFlags
	h.nBuckets = newN
	h.nOccupied = h.size
	h.upperBound = uint32(float64(h.nBuckets)*hashUpper + 0.5)
}

// put returns the bucket and 1 (new), 2 (reused deleted) or 0 (present).
func (h *binHash) put(key uint32) (uint32, int) {
	if h.nOccupied >= h.upperBound {
		if h.nBuckets > h.size<<1 {
			h.resize(h.nBuckets - 1)
		} else {
			h.resize(h.nBuckets + 1)
		}
	}
	mask := h.nBuckets - 1
	var step uint32
	x, site := h.nBuckets, h.nBuckets
	i := key & mask
	if isEmpty(h.flags, i) {
		x = i
	} else {
		last := i
		for !isEmpty(h.flags, i) && (isDel(h.flags, i) || h.keys[i] != key) {
			if isDel(h.flags, i) {
				site = i
			}
			step++
			i = (i + step) & mask
			if i == last {
				x = site
				break
			}
		}
		if x == h.nBuckets {
			if isEmpty(h.flags, i) && site != h.nBuckets {
				x = site
			} else {
				x = i
			}
		}
	}
	if isEmpty(h.flags, x) {
		h.keys[x] = key
		setIsBothFalse(h.flags, x)
		h.size++
		h.nOccupied++
		return x, 1
	} else if isDel(h.flags, x) {
		h.keys[x] = key
		setIsBothFalse(h.flags, x)
		h.size++
		return x, 2
	}
	return x, 0
}

func (h *binHash) del(x uint32) {
	if x != h.nBuckets && !isEither(h.flags, x) {
		setIsDelTrue(h.flags, x)
		h.size--
	}
}

func (h *binHash) exist(x uint32) bool { return !isEither(h.flags, x) }
