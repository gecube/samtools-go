package main

import (
	"bufio"
	"bytes"
	"errors"
	"fmt"
	"math"
	"os"
	"regexp"
	"strings"
	"time"

	"github.com/gecube/samtools-go/internal/hts"
)

// samtools markdup (bam_markdup.c). The read buffer keeps klist's node pool
// (freed nodes reused last-in first-out), so a duplicate chain that points
// at a read already written behaves as the C code's pointers do.

const (
	oFF            = 2
	oRR            = 3
	oFR            = 5
	oRF            = 7
	rLE            = 11
	rRI            = 13
	bmdWarningMax  = 10
	mdMinQuality   = 15
	markdupNoEntry = -1
)

type mdKey struct {
	thisCoord, otherCoord        int64
	thisRef, otherRef            int32
	barcode, readGroup           int32
	single, leftmost, orientation int8
}

type mdHKey struct {
	thisCoord   int64
	orientation int8
	thisRef     int32
	single      int8
	barcode     int32
	readGroup   int32
	otherCoord  int64
	leftmost    int8
	otherRef    int32
}

func hkeyOf(k *mdKey) mdHKey {
	h := mdHKey{k.thisCoord, k.orientation, k.thisRef, k.single, k.barcode, k.readGroup, 0, 0, 0}
	if k.single == 0 {
		h.otherCoord, h.leftmost, h.otherRef = k.otherCoord, k.leftmost, k.otherRef
	}
	return h
}

type mdEntry struct {
	pairKey, singleKey mdKey
	b                  hts.Record
	duplicate          int
	original           int
	dc                 int
	pos                int64
	dupChecked         bool
	readGroup          int
}

type kList struct {
	nodes      []mdEntry
	next       []int
	free       []int
	head, tail int
}

func newKList() *kList {
	k := &kList{}
	h := k.alloc()
	k.head, k.tail = h, h
	return k
}

func (k *kList) alloc() int {
	if n := len(k.free); n > 0 {
		i := k.free[n-1]
		k.free = k.free[:n-1]
		return i
	}
	k.nodes = append(k.nodes, mdEntry{duplicate: -1, original: -1})
	k.next = append(k.next, -1)
	return len(k.nodes) - 1
}

func (k *kList) pushp() int {
	p := k.alloc()
	k.next[p] = -1
	q := k.tail
	k.next[q] = p
	k.tail = p
	return q
}

func (k *kList) shift() {
	if k.next[k.head] < 0 {
		return
	}
	p := k.head
	k.head = k.next[p]
	k.free = append(k.free, p)
}

type mdStats struct {
	reading, writing, excluded, duplicate, single, pair, singleDup, examined int64
	optical, singleOptical, npDuplicate, npOptDuplicate                     int64
}

type dupMap struct {
	name      []byte
	hasName   bool
	ty        byte
	readGroup int
}

type mdParam struct {
	removeDups, doStats, supp, tag, noPG, clear, modeSeq, writeIndex, includeFails, checkChain bool
	maxLength, optDist                                                                         int
	statsFile                                                                                  string
	argList                                                                                    string
	outFn                                                                                      string
	rgx                                                                                        *regexp.Regexp
	rgxX, rgxY, rgxT                                                                           int
	barcode                                                                                    string
	bcRgx                                                                                      *regexp.Regexp
	readGroups, json, dc, moveUMI                                                              bool
	umiSep                                                                                     byte
	prefix                                                                                     string
}

func doHash(key []byte) uint32 {
	var h uint32
	for _, k := range key {
		h += uint32(k)
		h += h << 10
		h ^= h >> 6
	}
	h += h << 3
	h ^= h >> 11
	h += h << 15
	return h
}

func calcScore(b *hts.Record) int64 {
	qo := b.QualOff()
	var s int64
	for i := 0; i < int(b.LQseq); i++ {
		if q := b.Data[qo+i]; q >= mdMinQuality {
			s += int64(q)
		}
	}
	return s
}

func getMateScore(b *hts.Record) int64 {
	if s := b.AuxFind("ms"); s >= 0 {
		return hts.Aux2i(b.Data, s)
	}
	printError("markdup", "error, no ms score tag. Please run samtools fixmate on file first.\n")
	return -1
}

func opChr(c uint32) byte {
	if op := c & 0xf; op < 10 {
		return "MIDNSHP=XB"[op]
	}
	return '?'
}

func unclippedStart(b *hts.Record) int64 {
	var clipped int64
	for i := 0; i < int(b.NCigar); i++ {
		c := opChr(b.Cigar(i))
		if c == 'S' || c == 'H' {
			clipped += int64(b.Cigar(i) >> 4)
		} else {
			break
		}
	}
	return b.Pos - clipped + 1
}

func unclippedEnd(b *hts.Record) int64 {
	end := b.EndPos()
	var clipped int64
	for i := int(b.NCigar) - 1; i >= 0; i-- {
		c := opChr(b.Cigar(i))
		if c == 'S' || c == 'H' {
			clipped += int64(b.Cigar(i) >> 4)
		} else {
			break
		}
	}
	return end + clipped
}

func cigarNum(c []byte, p *int) int64 {
	if *p < len(c) && c[*p] >= '0' && c[*p] <= '9' {
		v, n := hts.CStrtol(c[*p:], 10)
		*p += n
		return v
	}
	return 1
}

func unclippedOtherStart(op int64, cig []byte) int64 {
	p := 0
	var clipped int64
	for p < len(cig) && cig[p] != '*' {
		num := cigarNum(cig, &p)
		var c byte
		if p < len(cig) {
			c = cig[p]
		}
		if c == 'S' || c == 'H' {
			clipped += num
		} else {
			break
		}
		p++
	}
	return op - clipped + 1
}

func unclippedOtherEnd(op int64, cig []byte) int64 {
	p := 0
	var refpos int64
	skip := true
	for p < len(cig) && cig[p] != '*' {
		num := cigarNum(cig, &p)
		var c byte
		if p < len(cig) {
			c = cig[p]
		}
		switch c {
		case 'M', 'D', 'N', '=', 'X':
			refpos += num
			skip = false
		case 'S', 'H':
			if !skip {
				refpos += num
			}
		}
		p++
	}
	return op + refpos
}

func (p *mdParam) barcodeOf(b *hts.Record, warnings *int64) int32 {
	var bc int32
	if p.barcode != "" {
		if s := b.AuxFind(p.barcode); s >= 0 {
			if v, ok := b.AuxZBytes(s); ok {
				bc = int32(doHash(v))
			} else {
				*warnings++
				if *warnings <= bmdWarningMax {
					printError("markdup", "warning, %s tag wrong type. Aux tag needs to be a string type.\n", p.barcode)
				}
			}
		}
	} else if p.bcRgx != nil {
		qn := b.Qname()
		m := p.bcRgx.FindSubmatchIndex(qn)
		if m != nil {
			if m[2] != -1 {
				bc = int32(doHash(qn[m[2]:m[3]]))
			} else {
				*warnings++
				if *warnings <= bmdWarningMax {
					printError("markdup", "warning, barcode regex unable to match substring on %s.\n", qn)
				}
			}
		} else {
			*warnings++
			if *warnings <= bmdWarningMax {
				printError("markdup", "warning, barcode regex match error \"regexec() failed to match\" on %s.\n", qn)
			}
		}
	}
	return bc
}

func warnCap(w, incoming int64, what string) {
	if w == bmdWarningMax && incoming != w {
		printError("markdup", "warning, %d %s warnings.  New warnings will not be reported.\n", w, what)
	}
}

func (p *mdParam) makePairKey(b *hts.Record, rg int32, warnings *int64) (mdKey, bool) {
	incoming := *warnings
	thisRef, otherRef := b.Tid+1, b.Mtid+1
	thisCoord := unclippedStart(b)
	thisEnd := unclippedEnd(b)
	s := b.AuxFind("MC")
	if s < 0 {
		printError("markdup", "error, no MC tag. Please run samtools fixmate on file first.\n")
		return mdKey{}, false
	}
	cig, ok := b.AuxZBytes(s)
	if !ok {
		printError("markdup", "error, MC tag wrong type. Please use the MC tag provided by samtools fixmate.\n")
		return mdKey{}, false
	}
	otherEnd := unclippedOtherEnd(b.Mpos, cig)
	otherCoord := unclippedOtherStart(b.Mpos, cig)
	rev, mrev := b.Flag&hts.FReverse != 0, b.Flag&hts.FMReverse != 0
	r1 := b.Flag&hts.FRead1 != 0
	var orientation int8
	var leftmost bool
	if !p.modeSeq {
		switch {
		case thisRef != otherRef:
			leftmost = thisRef < otherRef
		case rev == mrev:
			if !rev {
				leftmost = thisCoord <= otherCoord
			} else {
				leftmost = thisEnd <= otherEnd
			}
		case rev:
			leftmost = thisEnd <= otherCoord
		default:
			leftmost = thisCoord <= otherEnd
		}
		if leftmost {
			if rev == mrev {
				otherCoord = otherEnd
				if !rev {
					orientation = oRR
					if r1 {
						orientation = oFF
					}
				} else {
					orientation = oFF
					if r1 {
						orientation = oRR
					}
				}
			} else if !rev {
				orientation = oFR
				otherCoord = otherEnd
			} else {
				orientation = oRF
				thisCoord = thisEnd
			}
		} else if rev == mrev {
			thisCoord = thisEnd
			if !rev {
				orientation = oFF
				if r1 {
					orientation = oRR
				}
			} else {
				orientation = oRR
				if r1 {
					orientation = oFF
				}
			}
		} else if !rev {
			orientation = oRF
			otherCoord = otherEnd
		} else {
			orientation = oFR
			thisCoord = thisEnd
		}
	} else {
		var l int64
		switch {
		case thisRef != otherRef:
			l = int64(thisRef - otherRef)
		case rev == mrev:
			if !rev {
				l = thisCoord - otherCoord
			} else {
				l = thisEnd - otherEnd
			}
		case rev:
			l = thisEnd - otherCoord
		default:
			l = thisCoord - otherEnd
		}
		switch {
		case l < 0:
			leftmost = true
		case l > 0:
			leftmost = false
		case b.Pos == b.Mpos:
			leftmost = r1
		default:
			leftmost = b.Pos < b.Mpos
		}
		if leftmost {
			if rev == mrev {
				orientation = oFF
				if rev {
					orientation = oRR
				}
			} else if !rev {
				orientation = oFR
			} else {
				orientation = oRF
			}
		} else if rev == mrev {
			orientation = oRR
			if rev {
				orientation = oFF
			}
		} else if !rev {
			orientation = oRF
		} else {
			orientation = oFR
		}
		if !rev {
			thisCoord = unclippedStart(b)
		} else {
			thisCoord = unclippedEnd(b)
		}
		if !mrev {
			otherCoord = unclippedOtherStart(b.Mpos, cig)
		} else {
			otherCoord = unclippedOtherEnd(b.Mpos, cig)
		}
	}
	bc := p.barcodeOf(b, warnings)
	warnCap(*warnings, incoming, "barcode read")
	lm := int8(rRI)
	if leftmost {
		lm = rLE
	}
	return mdKey{thisCoord: thisCoord, otherCoord: otherCoord, thisRef: thisRef, otherRef: otherRef,
		barcode: bc, readGroup: rg, single: 0, leftmost: lm, orientation: orientation}, true
}

func (p *mdParam) makeSingleKey(b *hts.Record, rg int32, warnings *int64) mdKey {
	incoming := *warnings
	var coord int64
	var o int8
	if b.Flag&hts.FReverse != 0 {
		coord, o = unclippedEnd(b), oRR
	} else {
		coord, o = unclippedStart(b), oFF
	}
	bc := p.barcodeOf(b, warnings)
	warnCap(*warnings, incoming, "barcode read")
	return mdKey{single: 1, thisRef: b.Tid + 1, thisCoord: coord, orientation: o, barcode: bc, readGroup: rg}
}

func hasMate(b *hts.Record) bool {
	return b.Flag&hts.FPaired != 0 && b.Flag&hts.FMUnmap == 0 && !(b.Mtid == -1 && b.Mpos == -1)
}

func absI(v int64) int64 {
	if v < 0 {
		return -v
	}
	return v
}

// getCoordinates: (tBeg, tEnd, x, y, 0) or a failure code (1 a warning, -1 a regex miss).
func (p *mdParam) getCoordinates(name []byte, warnings *int64) (int, int, int64, int64, int) {
	warn := func(format string, a ...any) {
		*warnings++
		if *warnings <= bmdWarningMax {
			printError("markdup", format, a...)
		}
	}
	if p.rgx == nil {
		sep, xpos, ypos := 0, 0, 0
		for pos, c := range name {
			if c == ':' {
				sep++
				switch sep {
				case 2:
					xpos = pos + 1
				case 3:
					ypos = pos + 1
				case 4:
					xpos = ypos
					ypos = pos + 1
				case 5:
					xpos = pos + 1
				case 6:
					ypos = pos + 1
				}
			}
		}
		if !(sep == 3 || sep == 4 || sep == 6 || sep == 7) {
			warn("warning, cannot decipher read name %s for optical duplicate marking.\n", name)
			return 0, 0, 0, 0, 1
		}
		x, n := hts.CStrtol(name[xpos:], 10)
		if n == 0 {
			warn("warning, cannot decipher x coordinate in %s .\n", name)
			return 0, 0, 0, 0, 1
		}
		y, n := hts.CStrtol(name[ypos:], 10)
		if n == 0 {
			warn("warning, cannot decipher y coordinate in %s .\n", name)
			return 0, 0, 0, 0, 1
		}
		return 0, xpos, x, y, 0
	}
	m := p.rgx.FindSubmatchIndex(name)
	if m == nil {
		return 0, 0, 0, 0, -1
	}
	get := func(g int) (int, int) {
		if 2*g+1 < len(m) {
			return m[2*g], m[2*g+1]
		}
		return -1, -1
	}
	xs, xe := get(p.rgxX)
	ys, ye := get(p.rgxY)
	tb, te := 0, 0
	if p.rgxT != 0 {
		tb, te = get(p.rgxT)
	}
	if xs == -1 || ys == -1 || tb == -1 {
		return 0, 0, 0, 0, -1
	}
	if xe-xs > 254 {
		warn("warning, x coordinate string longer than allowed qname length in %s (%d long).\n", name, xe-xs)
		return 0, 0, 0, 0, 1
	}
	x, n := hts.CStrtol(name[xs:xe], 10)
	if n == 0 {
		warn("warning, cannot decipher x coordinate in %s (%s).\n", name, name[xs:xe])
		return 0, 0, 0, 0, 1
	}
	if ye-ys > 254 {
		warn("warning, y coordinate string longer than allowed qname length in %s (%d long).\n", name, ye-ys)
		return 0, 0, 0, 0, 1
	}
	y, n := hts.CStrtol(name[ys:ye], 10)
	if n == 0 {
		warn("warning, cannot decipher y coordinate in %s (%s).\n", name, name[ys:ye])
		return 0, 0, 0, 0, 1
	}
	return tb, te, x, y, 0
}

func slicePart(s []byte, a, b int) ([]byte, bool) {
	if a < 0 || b > len(s) || a > b {
		return nil, false
	}
	return s[a:b], true
}

func (p *mdParam) isOpticalDuplicate(ori, dup *hts.Record, maxDist int64, warnings *int64) bool {
	o, d := ori.Qname(), dup.Qname()
	ob, oe, ox, oy, r := p.getCoordinates(o, warnings)
	if r != 0 {
		return false
	}
	db, de, dx, dy, r := p.getCoordinates(d, warnings)
	if r != 0 {
		return false
	}
	op, ok1 := slicePart(o, ob, oe)
	dp, ok2 := slicePart(d, db, de)
	return oe-ob == de-db && ok1 == ok2 && bytes.Equal(op, dp) && absI(ox-dx) <= maxDist && absI(oy-dy) <= maxDist
}

type mdCheck struct {
	node              int
	score, mateScore  int64
	x, y              int64
	opt               bool
	beg, end          int
	len               int32
}

type mdState struct {
	p          *mdParam
	kl         *kList
	pairHash   map[mdHKey]int
	singleHash map[mdHKey]int
	dupHash    map[string]*dupMap
	stats      []mdStats
	warnBC     int64
	warnOpt    int64
}

func (st *mdState) markDuplicates(ori, dupNode, rg int, pairOpt bool) error {
	p := st.p
	var dupType byte
	incoming := st.warnOpt
	oriName := append([]byte{}, st.kl.nodes[ori].b.Qname()...)
	d := &st.kl.nodes[dupNode].b
	d.Flag |= hts.FDup
	if p.tag && !d.AuxUpdateStr("do", oriName) {
		printError("markdup", "error, unable to append 'do' tag.\n")
		return errFail
	}
	if p.optDist != 0 {
		if p.isOpticalDuplicate(&st.kl.nodes[ori].b, d, int64(p.optDist), &st.warnOpt) {
			d.AuxUpdateStr("dt", []byte("SQ"))
			dupType = 'O'
			if pairOpt {
				st.stats[rg].optical++
			} else {
				st.stats[rg].singleOptical++
			}
		} else {
			d.AuxUpdateStr("dt", []byte("LB"))
		}
	}
	warnCap(st.warnOpt, incoming, "decipher read name")
	if p.supp && (d.AuxFind("SA") >= 0 || d.Flag&hts.FMUnmap != 0 || d.AuxFind("XA") >= 0) {
		name := string(d.Qname())
		if _, ok := st.dupHash[name]; !ok {
			st.dupHash[name] = &dupMap{name: oriName, hasName: p.tag, ty: dupType, readGroup: rg}
		}
	}
	return nil
}

func (st *mdState) opticalRetag(node int, paired bool, rg int) error {
	var err error
	b := &st.kl.nodes[node].b
	if !b.AuxUpdateStr("dt", []byte("SQ")) {
		printError("markdup", "error, unable to update 'dt' tag.\n")
		err = errFail
	}
	if paired {
		st.stats[rg].optical++
	} else {
		st.stats[rg].singleOptical++
	}
	if st.p.supp && (b.AuxFind("SA") >= 0 || b.Flag&hts.FMUnmap != 0 || b.AuxFind("XA") >= 0) {
		d, ok := st.dupHash[string(b.Qname())]
		if !ok {
			printError("markdup", "error, duplicate name %s not found in hash.\n", b.Qname())
			err = errFail
		} else {
			d.ty = 'O'
		}
	}
	return err
}

func (st *mdState) checkChainAgainstOriginal(ori int, list *[]mdCheck, rg int) int {
	p := st.p
	ret := 0
	oriName := append([]byte{}, st.kl.nodes[ori].b.Qname()...)
	cur := st.kl.nodes[ori].duplicate
	var tb, te int
	var x, y int64
	coordFail := 0
	if p.optDist != 0 {
		tb, te, x, y, coordFail = p.getCoordinates(oriName, &st.warnOpt)
	}
	*list = (*list)[:0]
	for cur >= 0 {
		c := mdCheck{node: cur, x: -1, y: -1, len: -1}
		e := &st.kl.nodes[cur]
		e.dupChecked = true
		if p.tag {
			if s := e.b.AuxFind("do"); s >= 0 {
				old, ok := e.b.AuxZBytes(s)
				if !ok {
					printError("markdup", "error, 'do' tag has wrong type for read %s.\n", e.b.Qname())
					ret = -1
					break
				}
				if !bytes.Equal(old, oriName) && !e.b.AuxUpdateStr("do", oriName) {
					printError("markdup", "error, unable to update 'do' tag.\n")
					ret = -1
					break
				}
			}
		}
		if p.optDist != 0 && coordFail == 0 {
			curPaired := hasMate(&e.b)
			if s := e.b.AuxFind("dt"); s >= 0 {
				if v, ok := e.b.AuxZBytes(s); ok && string(v) == "SQ" {
					c.opt = true
				}
			}
			isOpt := false
			dname := append([]byte{}, e.b.Qname()...)
			db, de, dx, dy, r := p.getCoordinates(dname, &st.warnOpt)
			if r == 0 {
				op, ok1 := slicePart(oriName, tb, te)
				dp, ok2 := slicePart(dname, db, de)
				if te-tb == de-db && ok1 == ok2 && bytes.Equal(op, dp) && absI(x-dx) <= int64(p.optDist) && absI(y-dy) <= int64(p.optDist) {
					isOpt = true
				}
				c.x, c.y, c.beg, c.end, c.len = dx, dy, db, de, int32(de-db)
			}
			if !c.opt && isOpt {
				if st.opticalRetag(cur, curPaired, rg) != nil {
					ret = -1
					break
				}
				c.opt = true
			}
			c.score = calcScore(&st.kl.nodes[cur].b)
			if curPaired {
				if c.mateScore = getMateScore(&st.kl.nodes[cur].b); c.mateScore == -1 {
					printError("markdup", "error, no ms score tag. Please run samtools fixmate on file first.\n")
					ret = -1
					break
				}
			}
		}
		cur = st.kl.nodes[cur].duplicate
		*list = append(*list, c)
	}
	if ret == 0 && coordFail != 0 {
		ret = coordFail
	}
	st.kl.nodes[ori].dupChecked = true
	return ret
}

// bsdQsort is the macOS libc qsort order for elements a..a+n: Bentley &
// McIlroy as in FreeBSD's qsort.c, insertion sort below 8 elements, the
// smaller partition first.
func bsdQsort(a, n int, cmp func(i, j int) int, swap func(i, j int)) {
	med3 := func(x, y, z int) int {
		if cmp(x, y) < 0 {
			if cmp(y, z) < 0 {
				return y
			}
			if cmp(x, z) < 0 {
				return z
			}
			return x
		}
		if cmp(y, z) > 0 {
			return y
		}
		if cmp(x, z) < 0 {
			return x
		}
		return z
	}
	for {
		if n < 8 {
			for pm := a + 1; pm < a+n; pm++ {
				for pl := pm; pl > a && cmp(pl-1, pl) > 0; pl-- {
					swap(pl, pl-1)
				}
			}
			return
		}
		pm := a + n/2
		pl, pn := a, a+n-1
		if n > 40 {
			d := n / 8
			pl = med3(pl, pl+d, pl+2*d)
			pm = med3(pm-d, pm, pm+d)
			pn = med3(pn-2*d, pn-d, pn)
		}
		pm = med3(pl, pm, pn)
		swap(a, pm)
		pa, pb := a+1, a+1
		pc, pd := a+n-1, a+n-1
		for {
			for pb <= pc {
				r := cmp(pb, a)
				if r > 0 {
					break
				}
				if r == 0 {
					swap(pa, pb)
					pa++
				}
				pb++
			}
			for pb <= pc {
				r := cmp(pc, a)
				if r < 0 {
					break
				}
				if r == 0 {
					swap(pc, pd)
					pd--
				}
				pc--
			}
			if pb > pc {
				break
			}
			swap(pb, pc)
			pb++
			pc--
		}
		end := a + n
		d1 := min(pa-a, pb-pa)
		for i := 0; i < d1; i++ {
			swap(a+i, pb-d1+i)
		}
		d1 = min(pd-pc, end-pd-1)
		for i := 0; i < d1; i++ {
			swap(pb+i, end-d1+i)
		}
		d1 = pb - pa
		d2 := pd - pc
		if d1 <= d2 {
			if d1 > 1 {
				bsdQsort(a, d1, cmp, swap)
			}
			if d2 <= 1 {
				return
			}
			a, n = end-d2, d2
		} else {
			if d2 > 1 {
				bsdQsort(end-d2, d2, cmp, swap)
			}
			if d1 <= 1 {
				return
			}
			n = d1
		}
	}
}

func (st *mdState) checkDuplicateChain(list []mdCheck, rg int) error {
	p := st.p
	nodes := st.kl.nodes
	qn := func(c *mdCheck) []byte { return nodes[c.node].b.Qname() }
	bsdQsort(0, len(list), func(i, j int) int {
		a, b := &list[i], &list[j]
		if r := a.len - b.len; r != 0 {
			return int(r)
		}
		if a.len > 0 {
			an, _ := slicePart(qn(a), a.beg, a.beg+int(a.len))
			bn, _ := slicePart(qn(b), b.beg, b.beg+int(a.len))
			if c := bytes.Compare(an, bn); c != 0 {
				return c
			}
		}
		return int(int32(a.x - b.x))
	}, func(i, j int) { list[i], list[j] = list[j], list[i] })
	n := len(list)
	curr := 0
	for curr < n-1 {
		base := list[curr]
		baseName := append([]byte{}, qn(&base)...)
		end := curr
		for {
			end++
			if end >= n {
				break
			}
			chk := &list[end]
			bp, _ := slicePart(baseName, base.beg, base.beg+int(base.len))
			cp, _ := slicePart(qn(chk), chk.beg, chk.beg+int(base.len))
			if base.len != chk.len || (base.len > 0 && !bytes.Equal(bp, cp)) {
				break
			}
		}
		if base.len < 0 {
			curr = end
			continue
		}
		for curr < end {
			count := curr
			curPaired := hasMate(&st.kl.nodes[list[curr].node].b)
			for {
				count++
				if !(count < end && list[count].x-list[curr].x <= int64(p.optDist)) {
					break
				}
				if list[curr].opt && list[count].opt {
					continue
				}
				if absI(list[curr].y-list[count].y) > int64(p.optDist) {
					continue
				}
				chkDup := false
				chkPaired := hasMate(&st.kl.nodes[list[count].node].b)
				if curPaired != chkPaired {
					if !chkPaired {
						chkDup = true
					}
				} else {
					cb, kb := &st.kl.nodes[list[curr].node].b, &st.kl.nodes[list[count].node].b
					var cs, ks int64
					if cb.Flag&hts.FQCFail != kb.Flag&hts.FQCFail {
						if cb.Flag&hts.FQCFail != 0 {
							cs, ks = 0, 1
						} else {
							cs, ks = 1, 0
						}
					} else {
						cs, ks = list[curr].score, list[count].score
						if curPaired {
							ks += list[count].mateScore
							cs += list[curr].mateScore
						}
					}
					if cs == ks {
						if bytes.Compare(kb.Qname(), cb.Qname()) < 0 {
							ks++
						} else {
							ks--
						}
					}
					if cs > ks {
						chkDup = true
					}
				}
				if chkDup {
					if !list[count].opt {
						if st.opticalRetag(list[count].node, chkPaired, rg) != nil {
							return errFail
						}
						list[count].opt = true
					}
				} else if !list[curr].opt {
					if st.opticalRetag(list[curr].node, curPaired, rg) != nil {
						return errFail
					}
					list[curr].opt = true
				}
			}
			curr++
		}
	}
	return nil
}

func (st *mdState) findDuplicateChains(node int, list *[]mdCheck) error {
	n := node
	for st.kl.nodes[n].original >= 0 {
		n = st.kl.nodes[n].original
	}
	rg := st.kl.nodes[n].readGroup
	if r := st.checkChainAgainstOriginal(n, list, rg); r != 0 {
		if r < 0 {
			return errFail
		}
		return nil
	}
	if st.p.optDist != 0 {
		return st.checkDuplicateChain(*list, rg)
	}
	return nil
}

func (st *mdState) testForDuplication(node int) error {
	p := st.p
	kn := st.kl.nodes
	rg := kn[node].readGroup
	if hasMate(&kn[node].b) {
		pairKey, ok := p.makePairKey(&kn[node].b, int32(rg), &st.warnBC)
		if !ok {
			printError("markdup", "error, unable to assign pair hash key.\n")
			return errFail
		}
		singleKey := p.makeSingleKey(&kn[node].b, int32(rg), &st.warnBC)
		st.stats[rg].pair++
		kn[node].pos = singleKey.thisCoord
		sk := hkeyOf(&singleKey)
		if bp, ok := st.singleHash[sk]; !ok {
			st.singleHash[sk] = node
			kn[node].singleKey = singleKey
		} else if !hasMate(&kn[bp].b) {
			if p.checkChain {
				kn[node].duplicate = bp
				kn[bp].original = node
			}
			st.singleHash[sk] = node
			kn[node].dc++
			if st.markDuplicates(node, bp, rg, false) != nil {
				return errFail
			}
			st.stats[rg].singleDup++
		}
		pk := hkeyOf(&pairKey)
		bp, ok := st.pairHash[pk]
		if !ok {
			st.pairHash[pk] = node
			kn[node].pairKey = pairKey
			return nil
		}
		ob, nb := &kn[bp].b, &kn[node].b
		var oldScore, newScore int64
		if ob.Flag&hts.FQCFail != nb.Flag&hts.FQCFail {
			if ob.Flag&hts.FQCFail != 0 {
				oldScore, newScore = 0, 1
			} else {
				oldScore, newScore = 1, 0
			}
		} else {
			m := getMateScore(ob)
			if m == -1 {
				printError("markdup", "error, no ms score tag. Please run samtools fixmate on file first.\n")
				return errFail
			}
			oldScore = calcScore(ob) + m
			m = getMateScore(nb)
			if m == -1 {
				printError("markdup", "error, no ms score tag. Please run samtools fixmate on file first.\n")
				return errFail
			}
			newScore = calcScore(nb) + m
		}
		var tie int64
		if newScore == oldScore {
			if bytes.Compare(nb.Qname(), ob.Qname()) < 0 {
				tie = 1
			} else {
				tie = -1
			}
		}
		var dup, orig int
		if newScore+tie > oldScore {
			dup = bp
			kn[node].dc += kn[bp].dc
			if p.checkChain {
				if c := kn[node].duplicate; c >= 0 {
					for kn[c].duplicate >= 0 {
						c = kn[c].duplicate
					}
					kn[c].duplicate = bp
				} else {
					kn[node].duplicate = bp
				}
				kn[bp].original = node
			}
			st.pairHash[pk] = node
			orig = node
		} else {
			if p.checkChain {
				if bd := kn[bp].duplicate; bd >= 0 {
					if nd := kn[node].duplicate; nd >= 0 {
						c := bd
						for kn[c].duplicate >= 0 {
							c = kn[c].duplicate
						}
						kn[c].duplicate = nd
					}
					kn[node].duplicate = bd
				}
				kn[bp].duplicate = node
				kn[node].original = bp
			}
			dup = node
			kn[bp].dc++
			orig = bp
		}
		if st.markDuplicates(orig, dup, rg, true) != nil {
			return errFail
		}
		st.stats[rg].duplicate++
		return nil
	}
	singleKey := p.makeSingleKey(&kn[node].b, int32(rg), &st.warnBC)
	st.stats[rg].single++
	kn[node].pos = singleKey.thisCoord
	sk := hkeyOf(&singleKey)
	bp, ok := st.singleHash[sk]
	if !ok {
		st.singleHash[sk] = node
		kn[node].singleKey = singleKey
		return nil
	}
	if hasMate(&kn[bp].b) {
		if p.checkChain {
			if bd := kn[bp].duplicate; bd >= 0 {
				kn[node].duplicate = bd
			}
			kn[bp].duplicate = node
			kn[node].original = bp
		}
		kn[bp].dc++
		if st.markDuplicates(bp, node, rg, false) != nil {
			return errFail
		}
	} else {
		var dup, orig int
		if calcScore(&kn[node].b) > calcScore(&kn[bp].b) {
			dup = bp
			kn[node].dc += kn[bp].dc
			if p.checkChain {
				kn[node].duplicate = bp
				kn[bp].original = node
			}
			st.singleHash[sk] = node
			orig = node
		} else {
			if p.checkChain {
				if bd := kn[bp].duplicate; bd >= 0 {
					kn[node].duplicate = bd
				}
				kn[bp].duplicate = node
				kn[node].original = bp
			}
			kn[bp].dc++
			dup = node
			orig = bp
		}
		if st.markDuplicates(orig, dup, rg, false) != nil {
			return errFail
		}
	}
	st.stats[rg].singleDup++
	return nil
}

func markdupUsage() int {
	fmt.Fprint(os.Stderr, "\nUsage:  samtools markdup <input.bam> <output.bam>\n\n")
	return 1
}

func mainMarkdup(args []string) int {
	long := append(globalLongs('@', 'O'),
		longOpt{"include-fails", noArg, 1001}, longOpt{"no-PG", noArg, 1002}, longOpt{"mode", reqArg, 'm'},
		longOpt{"no-multi-dup", noArg, 1003}, longOpt{"read-coords", reqArg, 1004},
		longOpt{"coords-order", reqArg, 1005}, longOpt{"barcode-tag", reqArg, 1006},
		longOpt{"barcode-name", noArg, 1007}, longOpt{"barcode-rgx", reqArg, 1008},
		longOpt{"use-read-groups", noArg, 1009}, longOpt{"json", noArg, 1010},
		longOpt{"duplicate-count", noArg, 1011}, longOpt{"move-umi-to-tag", noArg, 1012},
		longOpt{"umi-separator", reqArg, 1013})
	opts, ops := getopt(args, "rsl:StT:O:@:f:d:cm:u", long)
	p := &mdParam{maxLength: 300, checkChain: true, umiSep: ':', argList: pgCL("markdup", args)}
	tmpprefix := ""
	uncompressed := false
	regex, bcRegex, regexOrder := "", "", "txy"
	haveRegex, haveBCRegex, bcName := false, false, false
	outFmt, haveFmt := "", false
	threads := 0
	for _, o := range opts {
		a := o.arg
		switch o.code {
		case 'r':
			p.removeDups = true
		case 'l':
			p.maxLength = atoi(a)
		case 's':
			p.doStats = true
		case 'T':
			tmpprefix += a
		case 'S':
			p.supp = true
		case 't':
			p.tag = true
		case 'f':
			p.statsFile, p.doStats = a, true
		case 'd':
			p.optDist = atoi(a)
		case 'c':
			p.clear = true
		case 'm':
			switch a {
			case "t":
				p.modeSeq = false
			case "s":
				p.modeSeq = true
			default:
				printError("markdup", "error, unknown mode '%s'.\n", a)
				return markdupUsage()
			}
		case 'u':
			uncompressed = true
		case 1001:
			p.includeFails = true
		case 1002:
			p.noPG = true
		case 1003:
			p.checkChain = false
		case 1004:
			regex, haveRegex = a, true
		case 1005:
			regexOrder = a
		case 1006:
			p.barcode = tag2(a)
		case 1007:
			bcName = true
		case 1008:
			bcName, bcRegex, haveBCRegex = true, a, true
		case 1009:
			p.readGroups = true
		case 1010:
			p.json, p.doStats = true, true
		case 1011:
			p.dc = true
		case 1012:
			p.moveUMI = true
		case 1013:
			if a != "" {
				p.umiSep = a[0]
			} else {
				p.umiSep = 0
			}
		case 2007:
			p.writeIndex = true
		case '@':
			n, ok := threadsArg(a)
			if !ok {
				return markdupUsage()
			}
			threads = n
		case 'O':
			f, ok := outFmtArg(a)
			if !ok {
				printError("markdup", "output format not supported by this port")
				return 1
			}
			outFmt, haveFmt = f, true
		case 2001, 2002, 2004, 2005, 2008:
		default:
			return markdupUsage()
		}
	}
	if len(ops) < 2 {
		return markdupUsage()
	}
	if p.barcode != "" && bcName {
		printError("markdup", "error, cannot specify --barcode-tag and --barcode-name (or --barcode-rgx) at same time.\n")
		return 1
	}
	if p.moveUMI && !bcName {
		printError("markdup", "error, --move-umi-to-tag requires --barcode-name or --barcode-rgx.\n")
		return 1
	}
	if p.moveUMI && p.barcode != "" {
		printError("markdup", "error, --move-umi-to-tag cannot be used with --barcode-tag (UMI is already in a tag).\n")
		return 1
	}
	if p.optDist < 0 {
		p.optDist = 0
	}
	if p.maxLength < 0 {
		p.maxLength = 300
	}
	if haveRegex {
		st := func(k string) bool { return strings.HasPrefix(regexOrder, k) }
		switch {
		case st("txy") || st("tyx"):
			p.rgxT, p.rgxX, p.rgxY = 1, 2, 3
		case st("xyt") || st("yxt"):
			p.rgxX, p.rgxY, p.rgxT = 1, 2, 3
		case st("xty") || st("ytx"):
			p.rgxX, p.rgxT, p.rgxY = 1, 2, 3
		case st("xy") || st("yx"):
			p.rgxX, p.rgxY, p.rgxT = 1, 2, 0
		default:
			printError("markdup", "error,  could not recognise regex coordinate order \"%s\".\n", regexOrder)
			return 1
		}
		re, err := regexp.CompilePOSIX(regex)
		if err != nil {
			printError("markdup", "error, regex fail \"%v\"\n", err)
			return 1
		}
		p.rgx = re
	}
	if bcName {
		r := "[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:([!-?A-~]+)"
		if haveBCRegex {
			r = bcRegex
		}
		re, err := regexp.CompilePOSIX(r)
		if err != nil {
			printError("markdup", "error, barcode regex fail \"%v\"\n", err)
			return 1
		}
		p.bcRgx = re
	}
	in, err := hts.OpenAln(ops[0], readThreads(threads))
	if err != nil {
		printError("markdup", "error, failed to open \"%s\" for input: No such file or directory", ops[0])
		return 1
	}
	defer in.Close()
	format := "b"
	if f, ok := extFormat(ops[1]); ok && f == "" {
		format = ""
	}
	if haveFmt {
		format = outFmt
	}
	level := -1
	if uncompressed {
		level = 0
	}
	outPath, idxPath, hasIdx := strings.Cut(ops[1], "##idx##")
	out, err := openAlignOut(outPath, format, level, threads)
	if err != nil {
		printError("markdup", "error, failed to open \"%s\" for output: %v", ops[1], err)
		return 1
	}
	if tmpprefix == "" {
		if ops[1] != "-" {
			tmpprefix = ops[1] + "."
		} else {
			tmpprefix = "."
		}
	}
	if fi, err := os.Stat(tmpprefix); err == nil && fi.IsDir() && !strings.HasSuffix(tmpprefix, "/") {
		tmpprefix += "/"
	}
	tmpprefix += fmt.Sprintf("samtools.%d.%d.tmp", os.Getpid(), uint32(time.Now().Unix())%10000)
	p.prefix = tmpprefix
	p.outFn = ops[1]
	ret := markDuplicatesRun(p, in, out)
	if out.close() != nil {
		printError("markdup", "error closing output file.\n")
		ret = 1
	}
	if ret == 0 && p.writeIndex {
		name := outPath + ".csi"
		if hasIdx {
			name = idxPath
		}
		if !strings.HasSuffix(name, ".bai") {
			printError("markdup", "CSI index output is not supported by this port")
			return 1
		}
		if indexBuild(outPath, name, threads) != 0 {
			printError("markdup", "error, writing index failed")
			return 1
		}
	}
	return ret
}

func writeStats(w *bytes.Buffer, title, con string, st *mdStats) {
	els := estimateLibrarySize(uint64(st.pair), uint64(st.duplicate), uint64(st.optical))
	if title != "" {
		w.WriteString(title + con + "\n")
	}
	fmt.Fprintf(w, "READ: %d\nWRITTEN: %d\nEXCLUDED: %d\nEXAMINED: %d\nPAIRED: %d\nSINGLE: %d\nDUPLICATE PAIR: %d\nDUPLICATE SINGLE: %d\nDUPLICATE PAIR OPTICAL: %d\nDUPLICATE SINGLE OPTICAL: %d\nDUPLICATE NON PRIMARY: %d\nDUPLICATE NON PRIMARY OPTICAL: %d\nDUPLICATE PRIMARY TOTAL: %d\nDUPLICATE TOTAL: %d\nESTIMATED_LIBRARY_SIZE: %d\n",
		st.reading, st.writing, st.excluded, st.examined, st.pair, st.single, st.duplicate, st.singleDup,
		st.optical, st.singleOptical, st.npDuplicate, st.npOptDuplicate, st.singleDup+st.duplicate,
		st.singleDup+st.duplicate+st.npDuplicate, int64(els))
}

func writeJSONStats(w *bytes.Buffer, off, group string, haveGroup bool, st *mdStats, end string) {
	els := estimateLibrarySize(uint64(st.pair), uint64(st.duplicate), uint64(st.optical))
	if haveGroup {
		fmt.Fprintf(w, "%s\"READ GROUP\": \"%s\",\n", off, group)
	}
	rows := []struct {
		k string
		v int64
	}{{"READ", st.reading}, {"WRITTEN", st.writing}, {"EXCLUDED", st.excluded}, {"EXAMINED", st.examined},
		{"PAIRED", st.pair}, {"SINGLE", st.single}, {"DUPLICATE PAIR", st.duplicate},
		{"DUPLICATE SINGLE", st.singleDup}, {"DUPLICATE PAIR OPTICAL", st.optical},
		{"DUPLICATE SINGLE OPTICAL", st.singleOptical}, {"DUPLICATE NON PRIMARY", st.npDuplicate},
		{"DUPLICATE NON PRIMARY OPTICAL", st.npOptDuplicate}, {"DUPLICATE PRIMARY TOTAL", st.singleDup + st.duplicate},
		{"DUPLICATE TOTAL", st.singleDup + st.duplicate + st.npDuplicate}, {"ESTIMATED_LIBRARY_SIZE", int64(els)}}
	for i, r := range rows {
		if i < len(rows)-1 {
			fmt.Fprintf(w, "%s\"%s\": %d,\n", off, r.k, r.v)
		} else {
			fmt.Fprintf(w, "%s\"%s\": %d", off, r.k, r.v)
		}
	}
	w.WriteString(end)
}

func coverageEquation(x, c, n float64) float64 { return c/x - 1 + math.Exp(-n/x) }

func estimateLibrarySize(pairs, dups, optical uint64) uint64 {
	nonOptical := (pairs - optical) / 2
	unique := (pairs - dups) / 2
	dupPairs := (dups - optical) / 2
	if nonOptical != 0 && dupPairs != 0 && unique != 0 && nonOptical > dupPairs {
		m, M := 1.0, 100.0
		u, n := float64(unique), float64(nonOptical)
		if coverageEquation(m*u, u, n) < 0 {
			printError("markdup", "warning, unable to calculate estimated library size.\n")
			return 0
		}
		for coverageEquation(M*u, u, n) > 0 {
			M *= 10
		}
		for i := 0; i < 40; i++ {
			r := (m + M) / 2
			v := coverageEquation(r*u, u, n)
			if v > 0 {
				m = r
			} else if v < 0 {
				M = r
			} else {
				break
			}
		}
		return uint64(float64(unique) * (m + M) / 2)
	}
	printError("markdup", "warning, unable to calculate estimated library size. Read pairs %d should be greater than duplicate pairs %d, which should both be non zero.\n", int64(nonOptical), int64(dupPairs))
	return 0
}

func moveUMIToTag(p *mdParam, b *hts.Record) error {
	if p.bcRgx == nil {
		return nil
	}
	qn := append([]byte{}, b.Qname()...)
	m := p.bcRgx.FindSubmatchIndex(qn)
	if m == nil || m[2] == -1 {
		return nil
	}
	bs, be := m[2], m[3]
	if !b.AuxUpdateStr("RX", qn[bs:be]) {
		printError("markdup", "error, unable to add RX tag.\n")
		return errFail
	}
	rs, re := bs, be
	lq := int(b.LQname)
	if rs > 0 && b.Data[rs-1] == p.umiSep {
		rs--
	} else if re < lq-1 && b.Data[re] == p.umiSep {
		re++
	}
	delta := re - rs
	if delta > 0 {
		oldExt := lq - int(b.LExtranul)
		copy(b.Data[rs:], b.Data[re:oldExt])
		newExt := oldExt - delta
		newLQ := (newExt + 3) &^ 3
		for i := newExt; i < newLQ; i++ {
			b.Data[i] = 0
		}
		if pad := lq - newLQ; pad > 0 {
			b.Data = append(b.Data[:newLQ], b.Data[lq:]...)
			b.LQname = uint16(newLQ)
			b.LExtranul = uint8(newLQ - newExt)
		} else {
			b.LExtranul += uint8(delta)
		}
	}
	return nil
}

func markDuplicatesRun(p *mdParam, in *hts.AlnIn, out recordWriter) int {
	h, err := in.ReadHeader()
	if err != nil {
		printError("markdup", "error reading header\n")
		return 1
	}
	if so, r := h.FindTagPos("HD", 0, "SO"); r == 0 && so == "queryname" {
		printError("markdup", "error, queryname sorted, must be sorted by coordinate.\n")
		return 1
	}
	if !p.noPG && h.AddPG("1.25", p.argList) != nil {
		printError("markdup", "warning, unable to add @PG line to header.\n")
	}
	if out.writeHeader(h) != nil {
		printError("markdup", "error writing header.\n")
		return 1
	}
	if p.writeIndex && (p.outFn == "" || p.outFn == "-") {
		return 1
	}
	rgIDs := map[string]int{}
	var rgNames []string
	numGroups := 0
	if p.readGroups {
		ok := true
		n := h.CountLines("RG")
		if n <= 0 {
			printError("markdup", "error, no read groups found.\n")
			ok = false
		}
		for i := 0; i < n && ok; i++ {
			id, found := h.LineName("RG", i)
			if !found {
				ok = false
				break
			}
			if _, dup := rgIDs[id]; dup {
				printError("markdup", "error, duplicate read group ids %s.Read groups will not be used\n", id)
				ok = false
				break
			}
			rgIDs[id] = i + 1
			rgNames = append(rgNames, id)
		}
		numGroups = n
		if !ok {
			printError("markdup", "error, read groups will not be used.\n")
			p.readGroups = false
			numGroups = 0
		}
	}
	if numGroups < 0 {
		numGroups = 0
	}
	st := &mdState{p: p, kl: newKList(), pairHash: map[mdHKey]int{}, singleHash: map[mdHKey]int{},
		dupHash: map[string]*dupMap{}, stats: make([]mdStats, numGroups+1)}
	inRead := st.kl.pushp()
	var tmpPath string
	var tmpF *os.File
	var tmpBW *bufio.Writer
	var tmpBG *hts.BGZFWriter
	var tmpBuf []byte
	if p.supp {
		for count := 0; ; count++ {
			name := fmt.Sprintf("%s.%d", p.prefix, count)
			f, err := os.OpenFile(name, os.O_RDWR|os.O_CREATE|os.O_EXCL, 0600)
			if errors.Is(err, os.ErrExist) && count < 100000 {
				continue
			}
			if err != nil {
				fmt.Fprintf(os.Stderr, "[tmp_file] Error: unable to create tmp file %s.\n", name)
				printError("markdup", "error, unable to open tmp file %s.\n", p.prefix)
				return 1
			}
			tmpPath, tmpF = name, f
			tmpBW = bufio.NewWriterSize(f, 1<<16)
			tmpBG = hts.NewBGZFWriter(tmpBW, 1, 0)
			// A header first, so the records read back as an ordinary BAM.
			if _, err := tmpBG.Write(h.AppendBAM(nil)); err != nil {
				return 1
			}
			break
		}
	}
	fail := func() int {
		if tmpF != nil {
			tmpF.Close()
			os.Remove(tmpPath)
		}
		return 1
	}
	if p.checkChain && !(p.tag || p.optDist != 0) {
		p.checkChain = false
	}
	var prevTid int32
	var prevCoord int64
	var dupList []mdCheck
	var exclude uint16
	writeRec := func(node int) error {
		e := &st.kl.nodes[node]
		if p.dc && e.b.Flag&hts.FDup == 0 {
			e.b.AuxUpdateInt("dc", int64(e.dc))
		}
		if p.moveUMI {
			if moveUMIToTag(p, &e.b) != nil {
				return errFail
			}
		}
		if tmpBG != nil {
			tmpBuf = e.b.AppendBAM(tmpBuf[:0])
			if _, err := tmpBG.Write(tmpBuf); err != nil {
				printError("markdup", "error, writing temp output failed on final write.\n")
				return err
			}
		} else if out.write(h, &e.b) != nil {
			printError("markdup", "error, writing output failed on final write.\n")
			return errFail
		}
		st.stats[e.readGroup].writing++
		return nil
	}
	chainCheck := func(node int) error {
		e := &st.kl.nodes[node]
		if p.checkChain && !e.dupChecked && (e.original >= 0 || e.duplicate >= 0) {
			if st.findDuplicateChains(node, &dupList) != nil {
				printError("markdup", "error, duplicate checking failed.\n")
				return errFail
			}
		}
		return nil
	}
	for {
		r := in.Read(h, &st.kl.nodes[inRead].b)
		if r == -1 {
			break
		}
		if r < -1 {
			printError("markdup", "error, truncated input file.\n")
			return fail()
		}
		e := &st.kl.nodes[inRead]
		tid, pos := e.b.Tid, e.b.Pos
		if tid >= 0 && (tid < prevTid || (tid == prevTid && pos < prevCoord)) {
			printError("markdup", "error, not in coordinate sorted order.\n")
			return fail()
		}
		prevCoord, prevTid = pos, tid
		e.pos = pos
		e.pairKey.single = 1
		e.singleKey.single = 0
		e.duplicate, e.original = -1, -1
		e.dupChecked = false
		e.readGroup = 0
		e.dc = 1
		if p.readGroups {
			if s := e.b.AuxFind("RG"); s >= 0 {
				if v, ok := e.b.AuxZBytes(s); ok {
					if g, ok := rgIDs[string(v)]; ok {
						e.readGroup = g
					}
				}
			}
		}
		rg := e.readGroup
		st.stats[rg].reading++
		if p.clear && e.b.Flag&hts.FDup != 0 {
			e.b.Flag ^= hts.FDup
			if s := e.b.AuxFind("dt"); s >= 0 {
				e.b.AuxDel(s)
			}
			if s := e.b.AuxFind("do"); s >= 0 {
				e.b.AuxDel(s)
			}
		}
		exclude |= hts.FSecondary | hts.FSupplementary | hts.FUnmap
		if !p.includeFails {
			exclude |= hts.FQCFail
		}
		if e.b.Flag&exclude == 0 {
			st.stats[rg].examined++
			if st.testForDuplication(inRead) != nil {
				return fail()
			}
		} else {
			st.stats[rg].excluded++
		}
		for {
			rq := st.kl.head
			if rq == st.kl.tail {
				break
			}
			q := &st.kl.nodes[rq]
			if q.pos+int64(p.maxLength) > prevCoord && q.b.Tid == prevTid && (prevTid != -1 || prevCoord != -1) {
				break
			}
			if chainCheck(rq) != nil {
				return fail()
			}
			q = &st.kl.nodes[rq]
			if !p.removeDups || q.b.Flag&hts.FDup == 0 {
				if writeRec(rq) != nil {
					return fail()
				}
			}
			q = &st.kl.nodes[rq]
			if q.pairKey.single == 0 {
				delete(st.pairHash, hkeyOf(&q.pairKey))
			}
			if q.singleKey.single == 1 {
				delete(st.singleHash, hkeyOf(&q.singleKey))
			}
			st.kl.shift()
		}
		inRead = st.kl.pushp()
		st.kl.nodes[inRead].b = hts.Record{}
	}
	for {
		rq := st.kl.head
		if rq == st.kl.tail {
			break
		}
		if len(st.kl.nodes[rq].b.Data) > 0 {
			if chainCheck(rq) != nil {
				return fail()
			}
			q := &st.kl.nodes[rq]
			if !p.removeDups || q.b.Flag&hts.FDup == 0 {
				if writeRec(rq) != nil {
					return fail()
				}
			}
		}
		st.kl.shift()
	}
	if tmpBG != nil {
		if tmpBG.Close() != nil || tmpBW.Flush() != nil {
			printError("markdup", "error, unable to end tmp writing.\n")
			return fail()
		}
		tmpF.Close()
		tin, err := hts.Open(tmpPath, 0)
		if err != nil {
			return fail()
		}
		os.Remove(tmpPath)
		if _, err := tin.ReadHeader(); err != nil {
			return 1
		}
		var b hts.Record
		for {
			r := tin.Read1(nil, &b)
			if r == -1 {
				break
			}
			if r < -1 {
				printError("markdup", "error, failed to read tmp file.\n")
				return 1
			}
			if b.Flag&(hts.FSupplementary|hts.FUnmap|hts.FSecondary) != 0 {
				if d, ok := st.dupHash[string(b.Qname())]; ok {
					b.Flag |= hts.FDup
					st.stats[d.readGroup].npDuplicate++
					if p.tag && d.hasName && !b.AuxUpdateStr("do", d.name) {
						printError("markdup", "error, unable to append supplementary 'do' tag.\n")
						return 1
					}
					if p.optDist != 0 {
						if d.ty != 0 {
							b.AuxUpdateStr("dt", []byte("SQ"))
							st.stats[d.readGroup].npOptDuplicate++
						} else {
							b.AuxUpdateStr("dt", []byte("LB"))
						}
					}
				}
			}
			if !p.removeDups || b.Flag&hts.FDup == 0 {
				if p.dc && b.Flag&hts.FDup != 0 {
					if s := b.AuxFind("dc"); s >= 0 {
						b.AuxDel(s)
					}
				}
				if out.write(h, &b) != nil {
					printError("markdup", "error, writing final output failed.\n")
					return 1
				}
			}
		}
		tin.Close()
	}
	if st.warnOpt != 0 {
		printError("markdup", "warning, number of failed attempts to get coordinates from read names = %d\n", st.warnOpt)
	}
	if st.warnBC != 0 {
		printError("markdup", "warning, number of failed attempts to get barcodes = %d\n", st.warnBC)
	}
	if p.doStats {
		var text bytes.Buffer
		total := st.stats[0]
		if p.readGroups {
			for _, s := range st.stats[1 : numGroups+1] {
				total.reading += s.reading
				total.writing += s.writing
				total.excluded += s.excluded
				total.duplicate += s.duplicate
				total.single += s.single
				total.pair += s.pair
				total.singleDup += s.singleDup
				total.examined += s.examined
				total.optical += s.optical
				total.singleOptical += s.singleOptical
				total.npDuplicate += s.npDuplicate
				total.npOptDuplicate += s.npOptDuplicate
			}
		}
		if !p.json {
			writeStats(&text, "COMMAND: ", p.argList, &total)
			text.WriteByte('\n')
			if p.readGroups {
				if st.stats[0].reading != 0 {
					writeStats(&text, "READ GROUP: ", "ungrouped", &st.stats[0])
					text.WriteByte('\n')
				}
				for i := 0; i < numGroups; i++ {
					writeStats(&text, "READ GROUP: ", rgNames[i], &st.stats[i+1])
					text.WriteByte('\n')
				}
			}
		} else {
			s4, s8, s12 := "    ", "        ", "            "
			text.WriteString("{\n")
			fmt.Fprintf(&text, "%s\"COMMAND\": \"%s\",\n", s4, p.argList)
			end := "\n"
			if p.readGroups {
				end = ",\n"
			}
			writeJSONStats(&text, s4, "", false, &total, end)
			if p.readGroups {
				fmt.Fprintf(&text, "%s\"READ GROUPS\": [\n", s4)
				if st.stats[0].reading != 0 {
					fmt.Fprintf(&text, "%s{\n", s8)
					writeJSONStats(&text, s12, "ungrouped", true, &st.stats[0], "\n")
					fmt.Fprintf(&text, "%s},\n", s8)
				}
				for i := 0; i < numGroups; i++ {
					fmt.Fprintf(&text, "%s{\n", s8)
					writeJSONStats(&text, s12, rgNames[i], true, &st.stats[i+1], "\n")
					if i+1 < numGroups {
						fmt.Fprintf(&text, "%s},\n", s8)
					} else {
						fmt.Fprintf(&text, "%s}\n", s8)
					}
				}
				fmt.Fprintf(&text, "%s]\n", s4)
			}
			text.WriteString("}\n")
		}
		done := false
		if p.statsFile != "" {
			if f, err := os.Create(p.statsFile); err == nil {
				f.Write(text.Bytes())
				f.Close()
				done = true
			} else {
				printError("markdup", "warning, cannot write stats to %s.\n", p.statsFile)
			}
		}
		if !done {
			os.Stderr.Write(text.Bytes())
		}
	}
	return 0
}
