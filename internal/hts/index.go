package hts

import (
	"encoding/binary"
	"errors"
	"fmt"
	"os"
	"slices"
)

// Index is htslib's hts_idx_t for BAI (min_shift 14, 5 levels), built with
// hts_idx_push / hts_idx_finish and written like idx_save_core, or loaded
// from a .bai file (idx_read_core). biogo's bam.Index is not used: it panics
// on reads crossing a 16 kb tile and lays out the BAI differently.
// findings/biogo-index-tile-boundary-panic.md
// findings/biogo-bai-layout.md
type Index struct {
	minShift, nLvls, nBins int
	n                      int
	bidx                   []*binHash
	lidx                   []lidx
	nNoCoor                uint64

	// building state (idx->z)
	z struct {
		saveTid, lastTid                 int
		saveBin, lastBin                 uint32
		saveOff, lastOff, offBeg, offEnd uint64
		lastCoor                         int64
		nMapped, nUnmapped               uint64
		finished                         bool
	}
}

type lidx struct {
	offset []uint64 // len(offset) == m in C; n entries valid
	n      int
}

const minMarkerDist = 0x10000

func (idx *Index) metaBin() uint32 { return uint32(idx.nBins + 1) }

// NewBAIIndex is hts_idx_init(n, HTS_FMT_BAI, offset0, 14, 5).
func NewBAIIndex(n int, offset0 uint64) *Index {
	idx := &Index{minShift: 14, nLvls: 5}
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

func (idx *Index) maxPos() int64 {
	return int64(1) << (idx.minShift + idx.nLvls*3)
}

func insertToB(b *binHash, bin uint32, beg, end uint64) {
	k, absent := b.put(bin)
	if absent != 0 {
		b.vals[k] = &bins{}
	}
	p := b.vals[k]
	p.list = append(p.list, pair64{beg, end})
}

func insertToL(l *lidx, beg, end int64, offset uint64, minShift int) {
	b := beg >> minShift
	e := (end - 1) >> minShift
	if int64(len(l.offset)) < e+1 {
		newM := int64(len(l.offset)) * 2
		if newM < e+1 {
			newM = e + 1
		}
		no := make([]uint64, newM)
		copy(no, l.offset)
		for i := len(l.offset); i < int(newM); i++ {
			no[i] = ^uint64(0)
		}
		l.offset = no
	}
	for i := b; i <= e; i++ {
		if l.offset[i] == ^uint64(0) {
			l.offset[i] = offset
		}
	}
	if int64(l.n) < e+1 {
		l.n = int(e + 1)
	}
}

// Push is hts_idx_push.
func (idx *Index) Push(tid int, beg, end int64, offset uint64, isMapped bool) error {
	if tid < 0 {
		beg, end = -1, 0
	}
	if tid >= 0 && (beg > idx.maxPos() || end > idx.maxPos()) {
		Errorf("hts_idx_check_range] Region %d..%d cannot be stored in a bai index. Try using a csi index", beg, end)
		return errors.New("range")
	}
	if tid >= idx.n {
		for len(idx.bidx) <= tid {
			idx.bidx = append(idx.bidx, nil)
			idx.lidx = append(idx.lidx, lidx{})
		}
		idx.n = tid + 1
	}
	if idx.z.finished {
		return nil
	}
	if idx.z.lastTid != tid || (idx.z.lastTid >= 0 && tid < 0) {
		if tid >= 0 && idx.nNoCoor != 0 {
			Errorf("hts_idx_push] NO_COOR reads not in a single block at the end %d %d", tid, idx.z.lastTid)
			return errors.New("unsorted")
		}
		if tid >= 0 && idx.bidx[tid] != nil {
			Errorf("hts_idx_push] Chromosome blocks not continuous")
			return errors.New("unsorted")
		}
		idx.z.lastTid = tid
		idx.z.lastBin = 0xffffffff
	} else if tid >= 0 && idx.z.lastCoor > beg {
		Errorf("hts_idx_push] Unsorted positions on sequence #%d: %d followed by %d", tid+1, idx.z.lastCoor+1, beg+1)
		return errors.New("unsorted")
	}
	if end < beg {
		Errorf("hts_idx_push] Invalid record on sequence #%d: end %d < begin %d", tid+1, end, beg+1)
		return errors.New("invalid")
	}
	if tid >= 0 {
		if idx.bidx[tid] == nil {
			idx.bidx[tid] = &binHash{}
		}
		if beg < 0 {
			beg = 0
		}
		if end <= 0 {
			end = 1
		}
		insertToL(&idx.lidx[tid], beg, end, idx.z.lastOff, idx.minShift)
	} else {
		idx.nNoCoor++
	}
	bin := uint32(Reg2Bin(beg, end, idx.minShift, idx.nLvls))
	if idx.z.lastBin != bin {
		if idx.z.saveBin != 0xffffffff {
			insertToB(idx.bidx[idx.z.saveTid], idx.z.saveBin, idx.z.saveOff, idx.z.lastOff)
		}
		if idx.z.lastBin == 0xffffffff && idx.z.saveBin != 0xffffffff {
			idx.z.offEnd = idx.z.lastOff
			insertToB(idx.bidx[idx.z.saveTid], idx.metaBin(), idx.z.offBeg, idx.z.offEnd)
			insertToB(idx.bidx[idx.z.saveTid], idx.metaBin(), idx.z.nMapped, idx.z.nUnmapped)
			idx.z.nMapped, idx.z.nUnmapped = 0, 0
			idx.z.offBeg = idx.z.offEnd
		}
		idx.z.saveOff = idx.z.lastOff
		idx.z.saveBin, idx.z.lastBin = bin, bin
		idx.z.saveTid = tid
	}
	if isMapped {
		idx.z.nMapped++
	} else {
		idx.z.nUnmapped++
	}
	idx.z.lastOff = offset
	idx.z.lastCoor = beg
	return nil
}

func binFirst(l int) uint32     { return uint32(((1 << ((l << 1) + l)) - 1) / 7) }
func binParent(b uint32) uint32 { return (b - 1) >> 3 }

// binLevel is hts_bin_level.
func binLevel(b uint32) int {
	l := 0
	for ; b != 0; b = binParent(b) {
		l++
	}
	return l
}

// binBot is hts_bin_bot.
func binBot(b uint32, nLvls int) int {
	l := binLevel(b)
	return int(int32(b-binFirst(l)) << ((nLvls - l) * 3))
}

func (idx *Index) updateLoff(i int, freeLidx bool) {
	b := idx.bidx[i]
	l := &idx.lidx[i]
	for k := l.n - 2; k >= 0; k-- {
		if l.offset[k] == ^uint64(0) {
			l.offset[k] = l.offset[k+1]
		}
	}
	if b == nil {
		return
	}
	for k := uint32(0); k != b.nBuckets; k++ {
		if !b.exist(k) {
			continue
		}
		if b.keys[k] < uint32(idx.nBins) {
			bot := binBot(b.keys[k], idx.nLvls)
			if bot < l.n {
				b.vals[k].loff = l.offset[bot]
			} else {
				b.vals[k].loff = 0
			}
		} else {
			b.vals[k].loff = 0
		}
	}
	_ = freeLidx
}

func sortPairs(p []pair64) {
	slices.SortFunc(p, func(a, b pair64) int {
		switch {
		case a.u < b.u:
			return -1
		case a.u > b.u:
			return 1
		}
		return 0
	})
}

func (idx *Index) compressBinning(i int) {
	b := idx.bidx[i]
	if b == nil {
		return
	}
	for l := idx.nLvls; l > 0; l-- {
		start := binFirst(l)
		for k := uint32(0); k != b.nBuckets; k++ {
			if !b.exist(k) || b.keys[k] >= uint32(idx.nBins) || b.keys[k] < start {
				continue
			}
			p := b.vals[k]
			if l < idx.nLvls && len(p.list) > 1 {
				sortPairs(p.list)
			}
			if (p.list[len(p.list)-1].v>>16)-(p.list[0].u>>16) < minMarkerDist {
				kp := b.get(binParent(b.keys[k]))
				if kp == b.nBuckets {
					continue
				}
				q := b.vals[kp]
				q.list = append(q.list, p.list...)
				b.vals[k] = nil
				b.del(k)
			}
		}
	}
	if k := b.get(0); k != b.nBuckets {
		sortPairs(b.vals[k].list)
	}
	for k := uint32(0); k != b.nBuckets; k++ {
		if !b.exist(k) || b.keys[k] >= uint32(idx.nBins) {
			continue
		}
		p := b.vals[k]
		m := 0
		for l := 1; l < len(p.list); l++ {
			if p.list[m].v>>16 >= p.list[l].u>>16 {
				if p.list[m].v < p.list[l].v {
					p.list[m].v = p.list[l].v
				}
			} else {
				m++
				p.list[m] = p.list[l]
			}
		}
		p.list = p.list[:m+1]
	}
}

// Finish is hts_idx_finish.
func (idx *Index) Finish(finalOffset uint64) {
	if idx.z.finished {
		return
	}
	if idx.z.saveTid >= 0 {
		insertToB(idx.bidx[idx.z.saveTid], idx.z.saveBin, idx.z.saveOff, finalOffset)
		insertToB(idx.bidx[idx.z.saveTid], idx.metaBin(), idx.z.offBeg, finalOffset)
		insertToB(idx.bidx[idx.z.saveTid], idx.metaBin(), idx.z.nMapped, idx.z.nUnmapped)
	}
	for i := 0; i < idx.n; i++ {
		idx.updateLoff(i, false)
		idx.compressBinning(i)
	}
	idx.z.finished = true
}

// AppendBAI appends the BAI file bytes (hts_idx_write_out + idx_save_core).
func (idx *Index) AppendBAI(dst []byte) []byte {
	le := binary.LittleEndian
	dst = append(dst, "BAI\x01"...)
	dst = le.AppendUint32(dst, uint32(idx.n))
	for i := 0; i < idx.n; i++ {
		b := idx.bidx[i]
		l := &idx.lidx[i]
		if b == nil {
			dst = le.AppendUint32(dst, 0)
		} else {
			dst = le.AppendUint32(dst, b.size)
			for k := uint32(0); k != b.nBuckets; k++ {
				if !b.exist(k) {
					continue
				}
				p := b.vals[k]
				dst = le.AppendUint32(dst, b.keys[k])
				dst = le.AppendUint32(dst, uint32(len(p.list)))
				for _, c := range p.list {
					dst = le.AppendUint64(dst, c.u)
					dst = le.AppendUint64(dst, c.v)
				}
			}
		}
		dst = le.AppendUint32(dst, uint32(l.n))
		for j := 0; j < l.n; j++ {
			dst = le.AppendUint64(dst, l.offset[j])
		}
	}
	return le.AppendUint64(dst, idx.nNoCoor)
}

// LoadBAI reads a .bai file (idx_read for BAI).
func LoadBAI(path string) (*Index, error) {
	data, err := os.ReadFile(path)
	if err != nil {
		return nil, err
	}
	if len(data) < 8 || string(data[:4]) != "BAI\x01" {
		return nil, errors.New("not a BAI file")
	}
	le := binary.LittleEndian
	p := 4
	need := func(k int) bool { return p+k <= len(data) }
	n := le.Uint32(data[p:])
	p += 4
	if n > 0x7fffffff {
		return nil, errors.New("bad index")
	}
	idx := NewBAIIndex(int(n), 0)
	for i := 0; i < int(n); i++ {
		h := &binHash{}
		idx.bidx[i] = h
		if !need(4) {
			return nil, errors.New("truncated index")
		}
		nb := int32(le.Uint32(data[p:]))
		p += 4
		if nb < 0 {
			return nil, errors.New("bad index")
		}
		for j := 0; j < int(nb); j++ {
			if !need(8) {
				return nil, errors.New("truncated index")
			}
			key := le.Uint32(data[p:])
			k, absent := h.put(key)
			if absent == 0 {
				return nil, errors.New("duplicate bin")
			}
			nc := int32(le.Uint32(data[p+4:]))
			p += 8
			if nc < 0 || !need(16*int(nc)) {
				return nil, errors.New("truncated index")
			}
			bb := &bins{list: make([]pair64, nc)}
			for c := range bb.list {
				bb.list[c] = pair64{le.Uint64(data[p:]), le.Uint64(data[p+8:])}
				p += 16
			}
			h.vals[k] = bb
		}
		if !need(4) {
			return nil, errors.New("truncated index")
		}
		ln := int32(le.Uint32(data[p:]))
		p += 4
		if ln < 0 || !need(8*int(ln)) {
			return nil, errors.New("truncated index")
		}
		l := &idx.lidx[i]
		l.n = int(ln)
		l.offset = make([]uint64, ln)
		for j := range l.offset {
			l.offset[j] = le.Uint64(data[p:])
			p += 8
		}
		k := 0
		for j := 0; j < l.n && l.offset[j] == 0; j++ {
			k = j + 1
		}
		for j := l.n - 1; j > k; j-- {
			if l.offset[j-1] == 0 {
				l.offset[j-1] = l.offset[j]
			}
		}
		idx.updateLoff(i, false)
	}
	if need(8) {
		idx.nNoCoor = le.Uint64(data[p:])
	}
	return idx, nil
}

// Stat is hts_idx_get_stat: mapped/unmapped counts from the meta bin.
func (idx *Index) Stat(tid int) (mapped, unmapped uint64, ok bool) {
	if tid < 0 || tid >= idx.n {
		return 0, 0, false
	}
	h := idx.bidx[tid]
	if h == nil {
		return 0, 0, false
	}
	k := h.get(idx.metaBin())
	if k != h.nBuckets && len(h.vals[k].list) > 1 {
		return h.vals[k].list[1].u, h.vals[k].list[1].v, true
	}
	return 0, 0, true
}

// NNoCoor is hts_idx_get_n_no_coor.
func (idx *Index) NNoCoor() uint64 { return idx.nNoCoor }

// FindIndex locates the index of a BAM file as htslib does (fn.csi,
// fn-without-extension.csi, fn.bai, fn-without-extension.bai); only BAI is
// supported.
func FindIndex(fn string) (string, error) {
	try := func(p string) bool {
		fi, err := os.Stat(p)
		return err == nil && fi.Mode().IsRegular()
	}
	noext := func(ext string) string {
		// haddextension(…, replace=1): drop the final ".xxx" of the basename.
		slash := -1
		for i := len(fn) - 1; i >= 0; i-- {
			if fn[i] == '/' {
				slash = i
				break
			}
		}
		for i := len(fn) - 1; i > slash; i-- {
			if fn[i] == '.' {
				return fn[:i] + ext
			}
		}
		return fn + ext
	}
	for _, ext := range []string{".csi", ".bai"} {
		for _, p := range []string{fn + ext, noext(ext)} {
			if try(p) {
				if ext == ".csi" {
					return "", fmt.Errorf("CSI index %s not supported", p)
				}
				return p, nil
			}
		}
	}
	return "", errors.New("could not retrieve index file")
}
