package main

import (
	"cmp"
	"fmt"
	"io"
	"os"
	"runtime/debug"
	"slices"
	"strings"
	"sync"
	"time"

	"github.com/gecube/samtools-go/internal/hts"
)

// Sort orders of bam_sort.c this port implements.
type samOrder int

const (
	orderCoordinate samOrder = iota
	orderQueryName
)

// pgCL is stringify_argv(argc+1, argv-1) for a subcommand: argv[0], the
// command and its arguments, TABs turned into spaces.
func pgCL(cmd string, args []string) string {
	return strings.ReplaceAll(strings.Join(append([]string{os.Args[0], cmd}, args...), " "), "\t", " ")
}

// outFormat is sam_open_mode on a file name: "b", "c", "" (SAM), "z", or
// def when the extension is not a known format.
func outFormat(fn, def string) string {
	if fn == "-" {
		return def
	}
	base := fn
	if i := strings.LastIndexByte(base, '/'); i >= 0 {
		base = base[i+1:]
	}
	i := strings.LastIndexByte(base, '.')
	if i < 0 {
		return def
	}
	ext := strings.ToLower(base[i+1:])
	if ext == "gz" || ext == "bgz" || ext == "bgzf" {
		if j := strings.LastIndexByte(base[:i], '.'); j >= 0 && strings.ToLower(base[j+1:i]) == "sam" {
			return "z"
		}
	}
	switch ext {
	case "bam":
		return "b"
	case "cram":
		return "c"
	case "sam":
		return ""
	}
	return def
}

// openAlignOut opens an alignment output ("-" is stdout) in the format of
// outFormat; level < 0 is the default compression.
func openAlignOut(fn, format string, level, threads int) (recordWriter, error) {
	var f *os.File
	if fn == "-" {
		f = os.Stdout
	} else {
		var err error
		if f, err = os.Create(fn); err != nil {
			return nil, err
		}
	}
	switch format {
	case "b":
		return newBAMWriter(f, level, writeThreads(threads))
	case "":
		var c io.Closer
		if f != os.Stdout {
			c = f
		}
		return &samWriter{w: bufioWriter(f), c: c}, nil
	}
	if f != os.Stdout {
		f.Close()
	}
	return nil, fmt.Errorf("output format of %q is not supported by this port", fn)
}

// strnumCmp is bam_sort.c's strnum_cmp (natural order) or strcmp. a and b
// are NUL-terminated (the record's qname with its padding).
func strnumCmp(a, b []byte, natural bool) int {
	pa, pb := 0, 0
	if !natural {
		for a[pa] != 0 && a[pa] == b[pb] {
			pa++
			pb++
		}
		return int(a[pa]) - int(b[pb])
	}
	for a[pa] != 0 && b[pb] != 0 {
		ca, cb := a[pa], b[pb]
		if ca < '0' || ca > '9' || cb < '0' || cb > '9' {
			if ca != cb {
				return int(ca) - int(cb)
			}
			pa++
			pb++
			continue
		}
		for a[pa] == '0' {
			pa++
		}
		for b[pb] == '0' {
			pb++
		}
		for a[pa] >= '0' && a[pa] <= '9' && a[pa] == b[pb] {
			pa++
			pb++
		}
		diff := int(a[pa]) - int(b[pb])
		for a[pa] >= '0' && a[pa] <= '9' && b[pb] >= '0' && b[pb] <= '9' {
			pa++
			pb++
		}
		switch {
		case a[pa] >= '0' && a[pa] <= '9':
			return 1
		case b[pb] >= '0' && b[pb] <= '9':
			return -1
		case diff != 0:
			return diff
		}
	}
	switch {
	case a[pa] != 0:
		return 1
	case b[pb] != 0:
		return -1
	}
	return 0
}

// cname is a record's qname with its terminating NUL.
func cname(b *hts.Record) []byte { return b.Data[:b.LQname] }

// flagKey orders READ1, READ2, (primary), SUPPLEMENTARY, SECONDARY.
func flagKey(f uint16) int {
	x := int(f)
	return ((x & 0xc0) << 8) | ((x & 0x100) << 3) | ((x & 0x800) >> 3)
}

// sortItem is a record with its sort key.
type sortItem struct {
	b    *hts.Record
	tid  uint32 // heap_lt: core.tid as unsigned, so -1 sorts last
	pos  uint64 // (pos+1)<<1 | reverse
	name []byte // NUL-terminated qname
	src  int    // merge: index of the source (temp files first)
}

func makeItem(b *hts.Record, order samOrder) sortItem {
	it := sortItem{b: b}
	if order == orderQueryName {
		it.name = cname(b)
	} else {
		it.tid = uint32(b.Tid)
		it.pos = uint64(b.Pos+1) << 1
		if b.Flag&hts.FReverse != 0 {
			it.pos |= 1
		}
	}
	return it
}

func itemCmp(order samOrder, natural bool) func(a, b sortItem) int {
	if order == orderQueryName {
		return func(a, b sortItem) int {
			if t := strnumCmp(a.name, b.name, natural); t != 0 {
				return t
			}
			return flagKey(a.b.Flag) - flagKey(b.b.Flag)
		}
	}
	return func(a, b sortItem) int {
		if c := cmp.Compare(a.tid, b.tid); c != 0 {
			return c
		}
		return cmp.Compare(a.pos, b.pos)
	}
}

// stableSort sorts like samtools sort_blocks: the block is cut in nthreads
// chunks, each stably sorted (ks_radixsort / ks_mergesort) on its own
// goroutine, then merged with ties going to the earlier chunk, so the result
// is a stable sort. scratch is reused between blocks.
func stableSort(items, scratch []sortItem, f func(a, b sortItem) int, coord bool, nthreads int) ([]sortItem, []sortItem) {
	nch := max(1, nthreads)
	if len(items) < nch*64 {
		nch = 1
	}
	if cap(scratch) < len(items) {
		scratch = make([]sortItem, len(items))
	}
	chunkSort := func(c, tmp []sortItem) {
		if coord {
			radixSort(c, tmp)
		} else {
			slices.SortStableFunc(c, f)
		}
	}
	if nch == 1 {
		chunkSort(items, scratch)
		return items, scratch
	}
	bounds := make([]int, nch+1)
	pos, rest := 0, len(items)
	var wg sync.WaitGroup
	for i := 0; i < nch; i++ {
		n := rest / (nch - i)
		bounds[i], bounds[i+1] = pos, pos+n
		wg.Add(1)
		go func(c, tmp []sortItem) {
			defer wg.Done()
			chunkSort(c, tmp)
		}(items[pos:pos+n], scratch[pos:pos+n])
		pos += n
		rest -= n
	}
	wg.Wait()
	src, dst := items, scratch[:len(items)]
	for len(bounds) > 2 {
		var nb []int
		var mwg sync.WaitGroup
		for i := 0; i+1 < len(bounds); i += 2 {
			lo := bounds[i]
			if i+2 >= len(bounds) {
				copy(dst[lo:bounds[i+1]], src[lo:bounds[i+1]])
				nb = append(nb, lo)
				continue
			}
			mid, hi := bounds[i+1], bounds[i+2]
			nb = append(nb, lo)
			mwg.Add(1)
			go func(a, b, out []sortItem) {
				defer mwg.Done()
				k := 0
				for len(a) > 0 && len(b) > 0 {
					if f(b[0], a[0]) < 0 {
						out[k] = b[0]
						b = b[1:]
					} else {
						out[k] = a[0]
						a = a[1:]
					}
					k++
				}
				k += copy(out[k:], a)
				copy(out[k:], b)
			}(src[lo:mid], src[mid:hi], dst[lo:hi])
		}
		mwg.Wait()
		bounds = append(nb, len(items))
		src, dst = dst, src
	}
	return src, dst
}

// setSortOrder is bam_sort.c's set_sort_order for coordinate and queryname.
func setSortOrder(h *hts.Header, order samOrder, natural bool) bool {
	kv := []string{"SO", "coordinate"}
	if order == orderQueryName {
		ss := "queryname:natural"
		if !natural {
			ss = "queryname:lexicographical"
		}
		kv = []string{"SO", "queryname", "SS", ss}
	}
	if h.UpdateHD(kv...) == -1 && h.AddLine("HD", append([]string{"VN", "1.6"}, kv...)...) == -1 {
		printError("sort", "failed to change sort order header to 'SO:%s'\n", kv[1])
		return false
	}
	if h.RemoveTagHD("GO") == -1 {
		printError("sort", "failed to delete group order in header\n")
		return false
	}
	if order == orderCoordinate && h.RemoveTagHD("SS") == -1 {
		printError("sort", "failed to delete sub sort in header\n")
		return false
	}
	return true
}

func sortUsage(w io.Writer) {
	fmt.Fprint(w, "Usage: samtools sort [options...] [in.bam]\n")
}

// bam1Size is sizeof(bam1_t), counted per record against -m.
const bam1Size = 80

// sortBlock is samtools sort's in-memory buffer: up to max_mem bytes of
// records, accounted as bam_sort_core_ext does (sizeof(bam1_t) + l_data,
// 8-aligned). The data live in reusable chunks allocated as needed.
type sortBlock struct {
	limit   int64
	used    int64 // bam_mem_offset
	chunks  [][]byte
	cur     int // chunk being filled
	curEnd  int
	recs    []hts.Record
	over    []byte // data of the record that did not fit
	items   []sortItem
	scratch []sortItem
}

const arenaChunk = 16 << 20

// alloc returns n bytes of block storage.
func (sb *sortBlock) alloc(n int) []byte {
	for {
		if sb.cur < len(sb.chunks) {
			c := sb.chunks[sb.cur]
			if sb.curEnd+n <= len(c) {
				b := c[sb.curEnd : sb.curEnd+n : sb.curEnd+n]
				sb.curEnd += n
				return b
			}
			if sb.curEnd == 0 && n > len(c) {
				sb.chunks[sb.cur] = make([]byte, n)
				continue
			}
			sb.cur++
			sb.curEnd = 0
			continue
		}
		sz := int(min(int64(arenaChunk), sb.limit))
		sb.chunks = append(sb.chunks, make([]byte, max(sz, n)))
	}
}

// add stores a copy of r; it returns true when the block is full (the
// record was still added, as samtools does).
func (sb *sortBlock) add(r *hts.Record) bool {
	n := len(r.Data)
	full := !(sb.used+bam1Size+int64(n) < sb.limit)
	rec := *r
	if !full {
		rec.Data = sb.alloc(n)
		copy(rec.Data, r.Data)
		sb.used = (sb.used + bam1Size + int64(n) + 7) &^ 7
	} else {
		sb.over = append(sb.over[:0], r.Data...)
		rec.Data = sb.over
	}
	sb.recs = append(sb.recs, rec)
	return full
}

func (sb *sortBlock) reset() {
	sb.recs = sb.recs[:0]
	sb.used, sb.cur, sb.curEnd = 0, 0, 0
}

// sorted returns the block's records in sort order.
func (sb *sortBlock) sorted(order samOrder, f func(a, b sortItem) int, nthreads int) []sortItem {
	sb.items = sb.items[:0]
	for i := range sb.recs {
		sb.items = append(sb.items, makeItem(&sb.recs[i], order))
	}
	out, other := stableSort(sb.items, sb.scratch, f, order == orderCoordinate, nthreads)
	sb.items, sb.scratch = out, other
	return out
}

// sorter holds samtools sort's temporary files (bam_sort_core_ext).
type sorter struct {
	order    samOrder
	cmpf     func(a, b sortItem) int
	h        *hts.Header
	prefix   string
	nthreads int
	files    []string
	nBig     int
	counter  int
}

// mergeTo is bam_merge_simple: the records of files, then of the sorted
// in-memory block, merged by heap_lt (key, then source, then position) and
// written to w.
func (s *sorter) mergeTo(w recordWriter, files []string, block []sortItem) error {
	var heads []sortItem
	ins := make([]*hts.Input, len(files))
	defer func() {
		for _, in := range ins {
			if in != nil {
				in.Close()
			}
		}
	}()
	for i, fn := range files {
		in, err := hts.Open(fn, readThreads(s.nthreads))
		if err != nil {
			return err
		}
		ins[i] = in
		if _, err := in.ReadHeader(); err != nil {
			return err
		}
		in.Stream()
		b := &hts.Record{}
		r := in.Read1(s.h, b)
		if r < -1 {
			return fmt.Errorf("failed to read %s", fn)
		}
		if r >= 0 {
			it := makeItem(b, s.order)
			it.src = i
			heads = append(heads, it)
		}
	}
	memSrc := len(files)
	bi := 0
	if len(block) > 0 {
		it := block[0]
		it.src = memSrc
		heads = append(heads, it)
		bi = 1
	}
	less := func(a, b sortItem) bool {
		if c := s.cmpf(a, b); c != 0 {
			return c < 0
		}
		return a.src < b.src
	}
	// binary heap of the current record of each source
	down := func(i int) {
		n := len(heads)
		for {
			l := 2*i + 1
			if l >= n {
				return
			}
			m := l
			if r := l + 1; r < n && less(heads[r], heads[l]) {
				m = r
			}
			if !less(heads[m], heads[i]) {
				return
			}
			heads[i], heads[m] = heads[m], heads[i]
			i = m
		}
	}
	for i := len(heads)/2 - 1; i >= 0; i-- {
		down(i)
	}
	for len(heads) > 0 {
		top := heads[0]
		if err := w.write(s.h, top.b); err != nil {
			return err
		}
		have := false
		if top.src == memSrc {
			if bi < len(block) {
				it := block[bi]
				it.src = memSrc
				heads[0] = it
				bi++
				have = true
			}
		} else {
			r := ins[top.src].Read1(s.h, top.b)
			if r < -1 {
				return fmt.Errorf("failed to read %s", files[top.src])
			}
			if r >= 0 {
				it := makeItem(top.b, s.order)
				it.src = top.src
				heads[0] = it
				have = true
			}
		}
		if !have {
			heads[0] = heads[len(heads)-1]
			heads = heads[:len(heads)-1]
		}
		down(0)
	}
	return nil
}

// spill writes a full block (merged with the newest temporary files when
// there are too many, as samtools does) to <prefix>.NNNN.bam.
func (s *sorter) spill(block []sortItem) error {
	const maxTmpFiles = 64
	cf := len(s.files)
	if len(s.files)-s.nBig >= maxTmpFiles/2 {
		cf = s.nBig
	} else if len(s.files) >= maxTmpFiles {
		cf = 0
	}
	var f *os.File
	var name string
	for tries := 0; ; tries++ {
		if tries > 0 {
			name = fmt.Sprintf("%s.%.4d-%.3d.bam", s.prefix, s.counter, tries)
		} else {
			name = fmt.Sprintf("%s.%.4d.bam", s.prefix, s.counter)
		}
		var err error
		f, err = os.OpenFile(name, os.O_WRONLY|os.O_CREATE|os.O_EXCL, 0o666)
		if err == nil {
			break
		}
		if !os.IsExist(err) || tries >= 1000 {
			s.counter++
			return err
		}
	}
	s.counter++
	w, err := newBAMWriter(f, 1, writeThreads(s.nthreads))
	if err == nil {
		err = w.writeHeader(s.h)
	}
	if err == nil {
		err = s.mergeTo(w, s.files[cf:], block)
	}
	if e := w.close(); err == nil {
		err = e
	}
	if err != nil {
		os.Remove(name)
		return err
	}
	if cf < len(s.files) {
		for _, fn := range s.files[cf:] {
			os.Remove(fn)
		}
		s.files = append(s.files[:cf], name)
		s.nBig = cf + 1
	} else {
		s.files = append(s.files, name)
	}
	return nil
}

func (s *sorter) cleanup() {
	for _, fn := range s.files {
		os.Remove(fn)
	}
	s.files = nil
}

func mainSort(args []string) int {
	long := []longOpt{
		{"threads", reqArg, '@'}, {"no-PG", noArg, 1}, {"template-coordinate", noArg, 2},
		{"input-fmt", reqArg, optInputFmt}, {"input-fmt-option", reqArg, optInputFmtOption},
		{"output-fmt", reqArg, 'O'}, {"output-fmt-option", reqArg, optOutputFmtOption},
		{"reference", reqArg, optReference}, {"write-index", noArg, optWriteIndex},
		{"verbosity", reqArg, optVerbosity},
	}
	opts, operands := getopt(args, "l:m:nNo:O:T:@:t:MI:K:uRw:H", long)
	maxMem := int64(768) << 20
	level, nthreads := -1, 0
	noPG, natural := false, true
	order := orderCoordinate
	fnout := "-"
	format := ""
	tmpPrefix := ""
	for _, o := range opts {
		switch o.code {
		case 'o':
			fnout = o.arg
		case 'N':
			natural = false
			order = orderQueryName
		case 'n':
			order = orderQueryName
		case 'm':
			v, n, _ := strtol(o.arg, 0)
			rest := o.arg[n:]
			if rest != "" {
				switch rest[0] {
				case 'k', 'K':
					v <<= 10
				case 'm', 'M':
					v <<= 20
				case 'g', 'G':
					v <<= 30
				}
			}
			maxMem = v
		case 'T':
			tmpPrefix += o.arg
		case 'l':
			v, ok := parseIntValue(o.arg)
			if !ok {
				fmt.Fprintln(os.Stderr, "Invalid compression level")
				sortUsage(os.Stderr)
				return 1
			}
			level = v
		case 'u':
			level = 0
		case 1:
			noPG = true
		case '@':
			v, ok := parseIntValue(o.arg)
			if !ok {
				sortUsage(os.Stderr)
				return 1
			}
			nthreads = v
		case 'O':
			switch strings.ToLower(o.arg) {
			case "bam":
				format = "b"
			case "sam":
				format = "s"
			default:
				printError("sort", "output format %q is not supported by this port", o.arg)
				return 1
			}
		case '?':
			sortUsage(os.Stderr)
			return 1
		default:
			printError("sort", "this option is not supported by this port")
			return 1
		}
	}
	if len(operands) >= 2 {
		if len(operands) == 2 {
			fmt.Fprintln(os.Stderr, "[bam_sort] Use -T PREFIX / -o FILE to specify temporary and final output files")
		}
		sortUsage(os.Stderr)
		return 1
	}
	if maxMem < 1<<20 {
		fmt.Fprintf(os.Stderr, "[bam_sort] -m setting (%d bytes) is less than the minimum required (1M).\n\nTrying to run with -m too small can lead to the creation of a very large number\nof temporary files.  This may make sort fail due to it exceeding limits on the\nnumber of files it can have open at the same time.\n\nPlease check your -m parameter.  It should be an amount of memory *per thread*,\nso for example \"-m 2G\" allows the use of 2 gigabytes of memory per thread.\n", maxMem)
		return 1
	}
	if level > 9 {
		level = 9
	}
	outFmt := outFormat(fnout, "b")
	switch format {
	case "b":
		outFmt = "b"
	case "s":
		outFmt = ""
	}
	// Temporary file prefix, as bam_sort.
	if tmpPrefix == "" {
		if fnout != "-" {
			tmpPrefix = fnout + ".tmp"
		} else {
			tmpPrefix = "."
		}
	}
	if fi, err := os.Stat(tmpPrefix); err == nil && fi.IsDir() {
		if !strings.HasSuffix(tmpPrefix, "/") {
			tmpPrefix += "/"
		}
		t := uint32(time.Now().Unix()) ^ uint32(time.Now().Nanosecond()/1000)
		tmpPrefix += fmt.Sprintf("samtools.%d.%d.tmp", os.Getpid(), t%10000)
	}
	threads := max(1, nthreads)
	fn := "-"
	if len(operands) == 1 {
		fn = operands[0]
	}
	in, err := hts.Open(fn, readThreads(nthreads))
	if err != nil {
		printError("sort", "can't open \"%s\": %v", fn, err)
		return 1
	}
	defer in.Close()
	h, err := in.ReadHeader()
	if err != nil {
		printError("sort", "failed to read header from \"%s\"", fn)
		return 1
	}
	if outFmt == "b" {
		for _, l := range h.TargetLen {
			if l > 0x7fffffff {
				printError("sort", "output format is not compatible with very large references")
				return 1
			}
		}
	}
	in.Stream()
	cmpf := itemCmp(order, natural)
	srt := &sorter{order: order, cmpf: cmpf, h: h, prefix: tmpPrefix, nthreads: nthreads}
	defer srt.cleanup()
	sb := &sortBlock{limit: maxMem * int64(threads)}
	// samtools keeps to about -m per thread; Go's collector would let the
	// heap reach twice the live data, so give it a soft limit near what
	// the block needs.
	debug.SetMemoryLimit(sb.limit + sb.limit/2 + 64<<20)
	// The block is long-lived and most allocation is the block itself: collect when the heap has grown by a fifth,
	// not doubled (GOGC=100), so the peak stays near samtools' (the block plus a little). GC costs about 1% here.
	debug.SetGCPercent(20)
	var rb hts.Record
	for {
		r := in.Read1(h, &rb)
		if r < 0 {
			if r != -1 {
				printError("sort", "truncated file. Aborting")
				return 1
			}
			break
		}
		if sb.add(&rb) {
			if err := srt.spill(sb.sorted(order, cmpf, nthreads)); err != nil {
				printError("sort", "failed to create temporary file: %v", err)
				return 1
			}
			sb.reset()
		}
	}
	block := sb.sorted(order, cmpf, nthreads)
	if !setSortOrder(h, order, natural) {
		return 1
	}
	out, err := openAlignOut(fnout, outFmt, level, nthreads)
	if err != nil {
		printError("sort", "failed to create \"%s\": %v", fnout, err)
		return 1
	}
	ok := true
	if !noPG {
		if h.AddPG("1.25", pgCL("sort", args)) != nil {
			ok = false
		}
	}
	if ok && out.writeHeader(h) != nil {
		ok = false
	}
	if ok {
		if len(srt.files) == 0 {
			for i := range block {
				if out.write(h, block[i].b) != nil {
					ok = false
					break
				}
			}
		} else if err := srt.mergeTo(out, srt.files, block); err != nil {
			printError("sort", "%v", err)
			ok = false
		}
	}
	if err := out.close(); err != nil || !ok {
		printError("sort", "failed to create \"%s\"", fnout)
		return 1
	}
	return 0
}

// rand48 is POSIX lrand48 seeded by srand48 (hts_srand48 / lrand48).
type rand48 struct{ x uint64 }

func newRand48(seed int64) *rand48 {
	return &rand48{x: (uint64(uint32(seed))<<16 | 0x330e) & (1<<48 - 1)}
}

func (r *rand48) next() int64 {
	r.x = (r.x*0x5DEECE66D + 0xB) & (1<<48 - 1)
	return int64(r.x >> 17)
}

// mergedHeader is bam_sort.c's merged_header_t.
type mergedHeader struct {
	hdr                 *hts.Header
	outRG, outPG, outCO strings.Builder
	rgIDs, pgIDs        map[string]bool
	haveHD              bool
	rnd                 *rand48
}

// transTbl is bam_sort.c's trans_tbl_t. A nil map value means "drop the
// tag" (after a warning).
type transTbl struct {
	tidTrans      []int32
	rgTrans       map[string]*string
	pgTrans       map[string]*string
	lostCoordSort bool
}

func (m *mergedHeader) genUniqueID(prefix string, known map[string]bool, always bool) string {
	if !always && !known[prefix] {
		return prefix
	}
	for {
		s := fmt.Sprintf("%s-%08X", prefix, m.rnd.next())
		if !known[s] {
			return s
		}
	}
}

// transRgPg is trans_rg_pg.
func (m *mergedHeader) transRgPg(isRG bool, tr *hts.Header, merge bool, known map[string]bool,
	idMap map[string]*string, override string) ([]string, bool) {
	typ := "PG"
	if isRG {
		typ = "RG"
	}
	num := tr.CountLines(typ)
	if num < 0 {
		return nil, false
	}
	var lines []string
	for i := 0; i < num; i++ {
		orig, r := tr.FindTagPos(typ, i, "ID")
		if r < 0 {
			return nil, false
		}
		notFound := !known[orig]
		var transformed string
		var changed bool
		if override != "" {
			transformed = override
			notFound = !known[transformed]
			changed = true
		} else if notFound || merge {
			transformed = orig
		} else {
			transformed = m.genUniqueID(orig, known, true)
			changed = true
			notFound = true
		}
		mapValue := orig
		if notFound {
			line, r := tr.FindLineID(typ, "ID", orig)
			if r < 0 {
				return nil, false
			}
			if changed {
				idp := strings.Index(line, "\tID:")
				if idp < 0 {
					printError("merge", "failed to find ID in \"%s\"\n", line)
					return nil, false
				}
				idp += 4
				e := idp
				for e < len(line) && line[e] >= '\n' {
					e++
				}
				line = line[:idp] + transformed + line[e:]
			}
			lines = append(lines, line)
			known[transformed] = true
			mapValue = transformed
		}
		v := mapValue
		idMap[orig] = &v
	}
	if isRG && override != "" && len(lines) == 0 {
		t := m.genUniqueID(override, known, false)
		lines = append(lines, "@RG\tID:"+t)
		known[t] = true
		idMap[""] = &t
	}
	return lines, true
}

// finishRgPg is finish_rg_pg.
func finishRgPg(isRG bool, lines []string, pgMap map[string]*string, out *strings.Builder) {
	search := "\tPP:"
	if isRG {
		search = "\tPG:"
	}
	for _, line := range lines {
		pos1, pos2 := 0, 0
		newID := ""
		if i := strings.Index(line, search); i >= 0 {
			id := i + 4
			end := strings.IndexByte(line[id:], '\t')
			if end < 0 {
				end = len(line)
			} else {
				end += id
			}
			if v, ok := pgMap[line[id:end]]; !ok || v == nil {
				fmt.Fprintf(os.Stderr, "[W::finish_rg_pg] Tag %s%s not found in @PG records\n", search[1:], line[id:end])
			} else {
				newID = *v
				pos1, pos2 = id, end
			}
		}
		out.WriteString(line[:pos1])
		out.WriteString(newID)
		out.WriteString(line[pos2:])
		out.WriteByte('\n')
	}
}

// transTblInit is trans_tbl_init.
func (m *mergedHeader) transTblInit(tr *hts.Header, tbl *transTbl, mergeRG, mergePG, copyCO bool, rgOverride string) bool {
	tbl.rgTrans = map[string]*string{}
	tbl.pgTrans = map[string]*string{}
	// trans_tbl_add_hd
	if !m.haveHD {
		line, r := tr.FindLineID("HD", "", "")
		if r < -1 {
			printError("merge", "failed to get @HD line from header")
			return false
		}
		if r == 0 {
			if m.hdr.AddLines(line) != nil {
				printError("merge", "failed to add @HD line to new header")
				return false
			}
			m.haveHD = true
		}
	}
	// trans_tbl_add_sq
	if tr.EnsureHrecs() != nil {
		return false
	}
	n := tr.NRef()
	tbl.tidTrans = make([]int32, n)
	minTid := -1
	for i := 0; i < n; i++ {
		sn, r := tr.FindTagPos("SQ", i, "SN")
		if r < 0 {
			printError("merge", "failed to get @SQ SN #%d from header", i+1)
			return false
		}
		t := m.hdr.Name2Tid(sn)
		if t < -1 {
			printError("merge", "failed to lookup ref")
			return false
		}
		if t < 0 {
			line, r := tr.FindLineID("SQ", "SN", sn)
			if r < 0 {
				printError("merge", "failed to get @SQ SN:%s from header", sn)
				return false
			}
			t = m.hdr.NRef()
			if m.hdr.AddLines(line) != nil {
				printError("merge", "failed to add @SQ SN:%s to new header", sn)
				return false
			}
		}
		tbl.tidTrans[i] = int32(t)
		if t > minTid {
			minTid = t
		} else {
			tbl.lostCoordSort = true
		}
	}
	rgLines, ok := m.transRgPg(true, tr, mergeRG, m.rgIDs, tbl.rgTrans, rgOverride)
	if !ok {
		return false
	}
	pgLines, ok := m.transRgPg(false, tr, mergePG, m.pgIDs, tbl.pgTrans, "")
	if !ok {
		return false
	}
	finishRgPg(true, rgLines, tbl.pgTrans, &m.outRG)
	finishRgPg(false, pgLines, tbl.pgTrans, &m.outPG)
	if copyCO {
		num := tr.CountLines("CO")
		if num < 0 {
			return false
		}
		for i := 0; i < num; i++ {
			line, r := tr.FindLinePos("CO", i)
			if r < 0 {
				return false
			}
			m.outCO.WriteString(line)
			m.outCO.WriteByte('\n')
		}
	}
	return true
}

// finish is finish_merged_header.
func (m *mergedHeader) finish(resetOrder bool) bool {
	if resetOrder && m.haveHD {
		if m.hdr.RemoveTagHD("SS") < 0 || m.hdr.RemoveTagHD("GO") < 0 || m.hdr.UpdateHD("SO", "unsorted") < 0 {
			return false
		}
	}
	for _, s := range []string{m.outRG.String(), m.outPG.String(), m.outCO.String()} {
		if m.hdr.AddLines(s) != nil {
			return false
		}
	}
	return true
}

// translate is bam_translate. It reports false on failure.
func (tbl *transTbl) translate(b *hts.Record) bool {
	if b.Tid >= 0 {
		b.Tid = tbl.tidTrans[b.Tid]
	}
	if b.Mtid >= 0 {
		b.Mtid = tbl.tidTrans[b.Mtid]
	}
	for _, t := range []struct {
		tag string
		m   map[string]*string
	}{{"RG", tbl.rgTrans}, {"PG", tbl.pgTrans}} {
		off := b.AuxGet(t.tag)
		if off < 0 {
			continue
		}
		v, isZ := b.AuxZ(off)
		if !isZ {
			continue
		}
		if tr, found := t.m[v]; found {
			b.AuxDel(off)
			if tr != nil {
				b.AuxAppendZ(t.tag, *tr)
			}
		} else {
			fmt.Fprintf(os.Stderr, "[bam_translate] %s tag \"%s\" on read \"%s\" encountered with no corresponding entry in header, tag lost. Unknown tags are only reported once per input file for each tag ID.\n", t.tag, v, b.QnameString())
			t.m[v] = nil
			b.AuxDel(off)
		}
	}
	return true
}

// mergeHead is heap1_t: the current record of one input.
type mergeHead struct {
	i   int
	idx uint64
	b   *hts.Record
}

func mergeLess(order samOrder, natural bool) func(a, b *mergeHead) bool {
	return func(a, b *mergeHead) bool {
		switch order {
		case orderCoordinate:
			at, bt := uint32(a.b.Tid), uint32(b.b.Tid)
			if at != bt {
				return at < bt
			}
			ap, bp := uint64(a.b.Pos+1)&(1<<63-1), uint64(b.b.Pos+1)&(1<<63-1)
			if ap != bp {
				return ap < bp
			}
			ar, br := a.b.Flag&hts.FReverse, b.b.Flag&hts.FReverse
			if ar != br {
				return ar < br
			}
		case orderQueryName:
			if t := strnumCmp(cname(a.b), cname(b.b), natural); t != 0 {
				return t < 0
			}
			if fa, fb := flagKey(a.b.Flag), flagKey(b.b.Flag); fa != fb {
				return fa < fb
			}
		}
		if a.i != b.i {
			return a.i < b.i
		}
		return a.idx < b.idx
	}
}

func mergeUsage(w io.Writer) {
	fmt.Fprint(w, "Usage: samtools merge [options] -o <out.bam> [options] <in1.bam> ... <inN.bam>\n   or: samtools merge [options] <out.bam> <in1.bam> ... <inN.bam>\n")
}

func mainMerge(args []string) int {
	if len(args) == 0 {
		mergeUsage(os.Stdout)
		return 0
	}
	long := []longOpt{
		{"threads", reqArg, '@'}, {"no-PG", noArg, 1}, {"template-coordinate", noArg, 2},
		{"input-fmt", reqArg, optInputFmt}, {"input-fmt-option", reqArg, optInputFmtOption},
		{"output-fmt", reqArg, 'O'}, {"output-fmt-option", reqArg, optOutputFmtOption},
		{"reference", reqArg, optReference}, {"write-index", noArg, optWriteIndex},
		{"verbosity", reqArg, optVerbosity},
	}
	opts, operands := getopt(args, "h:nNru1R:o:f@:l:cps:b:O:t:XL:", long)
	order := orderCoordinate
	natural := true
	level, nthreads := -1, 0
	var fnout string
	noPG, combineRG, combinePG, attachRG, force, uncompressed := false, false, false, false, false, false
	seed := time.Now().Unix()
	for _, o := range opts {
		switch o.code {
		case 'r':
			attachRG = true
		case 'f':
			force = true
		case 'N':
			natural = false
			order = orderQueryName
		case 'n':
			order = orderQueryName
		case 'o':
			fnout = o.arg
		case '1':
			level = 1
		case 'u':
			level = 0
			uncompressed = true
		case 'l':
			v, ok := parseIntValue(o.arg)
			if !ok {
				fmt.Fprintln(os.Stderr, "Invalid compression level")
				return 1
			}
			level = v
		case 'c':
			combineRG = true
		case 'p':
			combinePG = true
		case 's':
			v, n, ok := strtol(o.arg, 10)
			if n == 0 || n != len(o.arg) || !ok {
				fmt.Fprintln(os.Stderr, "Invalid random seed")
				return 1
			}
			seed = v
		case 1:
			noPG = true
		case '@':
			v, ok := parseIntValue(o.arg)
			if !ok {
				mergeUsage(os.Stderr)
				return 1
			}
			nthreads = v
		case '?':
			mergeUsage(os.Stderr)
			return 1
		default:
			printError("merge", "this option is not supported by this port")
			return 1
		}
	}
	_ = uncompressed
	if fnout == "" && len(operands) >= 1 {
		fnout = operands[0]
		operands = operands[1:]
	}
	if fnout == "" {
		printError("merge", "You must at least specify the output file")
		mergeUsage(os.Stderr)
		return 1
	}
	if !force && fnout != "-" {
		if fi, err := os.Stat(fnout); err == nil && fi.Mode().IsRegular() {
			fmt.Fprintf(os.Stderr, "[bam_merge] File '%s' exists. Please apply '-f' to overwrite. Abort.\n", fnout)
			return 1
		}
	}
	if len(operands) < 1 {
		printError("merge", "You must specify at least one (and usually two or more) input files")
		mergeUsage(os.Stderr)
		return 1
	}
	fns := operands
	outFmt := outFormat(fnout, "b")

	m := &mergedHeader{hdr: &hts.Header{}, rgIDs: map[string]bool{}, pgIDs: map[string]bool{}, rnd: newRand48(seed)}
	n := len(fns)
	ins := make([]*hts.Input, n)
	hdrs := make([]*hts.Header, n)
	tbls := make([]transTbl, n)
	defer func() {
		for _, in := range ins {
			if in != nil {
				in.Close()
			}
		}
	}()
	resetOrder := false
	for i, fn := range fns {
		in, err := hts.Open(fn, readThreads(nthreads))
		if err != nil {
			printError("merge", "fail to open \"%s\": %v", fn, err)
			return 1
		}
		ins[i] = in
		h, err := in.ReadHeader()
		if err != nil {
			printError("merge", "failed to read header from \"%s\"", fn)
			return 1
		}
		override := ""
		if attachRG {
			override = rgFromFilename(fn)
		}
		if !m.transTblInit(h, &tbls[i], combineRG, combinePG, true, override) {
			return 1
		}
		hdrs[i] = h
		if tbls[i].lostCoordSort && order == orderCoordinate {
			fmt.Fprintf(os.Stderr, "[bam_merge_core] Order of targets in file %s caused coordinate sort to be lost\n", fn)
			resetOrder = true
		}
		in.Stream()
	}
	if !m.haveHD {
		fmt.Fprintf(os.Stderr, "[W::bam_merge_core2] No @HD tag found.\n")
	}
	if !m.finish(resetOrder) {
		return 1
	}
	hout := m.hdr
	if hout.EnsureHrecs() != nil {
		return 1
	}
	less := mergeLess(order, natural)
	var idx uint64
	var heads []*mergeHead
	next := func(hd *mergeHead) (bool, bool) { // (have record, ok)
		r := ins[hd.i].Read1(hdrs[hd.i], hd.b)
		if r >= 0 {
			tbls[hd.i].translate(hd.b)
			hd.idx = idx
			idx++
			return true, true
		}
		return false, r == -1
	}
	for i := 0; i < n; i++ {
		hd := &mergeHead{i: i, b: &hts.Record{}}
		have, ok := next(hd)
		if !ok {
			printError("merge", "failed to read first record from \"%s\"", fns[i])
			return 1
		}
		if have {
			heads = append(heads, hd)
		}
	}
	out, err := openAlignOut(fnout, outFmt, level, nthreads)
	if err != nil {
		printError("merge", "failed to create \"%s\": %v", fnout, err)
		return 1
	}
	fail := func(msg string) int {
		printError("merge", "%s", msg)
		out.close()
		return 1
	}
	if !noPG && hout.AddPG("1.25", pgCL("merge", args)) != nil {
		return fail(fmt.Sprintf("failed to add PG line to the header of \"%s\"", fnout))
	}
	if out.writeHeader(hout) != nil {
		return fail(fmt.Sprintf("failed to write header to \"%s\"", fnout))
	}
	rgNames := make([]string, n)
	if attachRG {
		for i, fn := range fns {
			rgNames[i] = rgFromFilename(fn)
		}
	}
	for len(heads) > 0 {
		best := 0
		for j := 1; j < len(heads); j++ {
			if less(heads[j], heads[best]) {
				best = j
			}
		}
		hd := heads[best]
		if attachRG {
			if off := hd.b.AuxGet("RG"); off >= 0 {
				hd.b.AuxDel(off)
			}
			hd.b.AuxAppendZ("RG", rgNames[hd.i])
		}
		if out.write(hout, hd.b) != nil {
			return fail(fmt.Sprintf("failed writing to \"%s\"", fnout))
		}
		have, ok := next(hd)
		if !ok {
			return fail(fmt.Sprintf("\"%s\" is truncated", fns[hd.i]))
		}
		if !have {
			heads = append(heads[:best], heads[best+1:]...)
		}
	}
	if err := out.close(); err != nil {
		printError("merge", "error closing output file \"%s\"", fnout)
		return 1
	}
	return 0
}

// rgFromFilename is merge -r's read group name: the file name without
// directory and .bam/.sam/.cram extension.
func rgFromFilename(fn string) string {
	s := fn
	l := len(s)
	if l > 4 && (strings.HasSuffix(s, ".bam") || strings.HasSuffix(s, ".sam")) {
		l -= 4
	}
	if l > 5 && strings.HasSuffix(s[:l], ".cram") {
		l -= 5
	}
	j := strings.LastIndexByte(s[:l], '/') + 1
	return s[j:l]
}

// radixSort is the coordinate order's ks_radixsort: a stable LSD radix sort on (tid, pos), a byte at a time from
// pos's lowest, skipping the bytes all items share, through tmp (at least as long as items). The result is in items.
func radixSort(items, tmp []sortItem) {
	n := len(items)
	if n < 64 {
		slices.SortStableFunc(items, func(a, b sortItem) int {
			if c := cmp.Compare(a.tid, b.tid); c != 0 {
				return c
			}
			return cmp.Compare(a.pos, b.pos)
		})
		return
	}
	src, dst := items, tmp[:n]
	for d := 0; d < 12; d++ {
		var cnt [256]int
		if d < 8 {
			sh := uint(8 * d)
			for i := range src {
				cnt[byte(src[i].pos>>sh)]++
			}
			if cnt[byte(src[0].pos>>sh)] == n {
				continue
			}
			sum := 0
			for i, c := range cnt {
				cnt[i] = sum
				sum += c
			}
			for i := range src {
				k := byte(src[i].pos >> sh)
				dst[cnt[k]] = src[i]
				cnt[k]++
			}
		} else {
			sh := uint(8 * (d - 8))
			for i := range src {
				cnt[byte(src[i].tid>>sh)]++
			}
			if cnt[byte(src[0].tid>>sh)] == n {
				continue
			}
			sum := 0
			for i, c := range cnt {
				cnt[i] = sum
				sum += c
			}
			for i := range src {
				k := byte(src[i].tid >> sh)
				dst[cnt[k]] = src[i]
				cnt[k]++
			}
		}
		src, dst = dst, src
	}
	if &src[0] != &items[0] {
		copy(items, src)
	}
}
