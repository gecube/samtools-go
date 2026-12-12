package main

import (
	"bufio"
	"bytes"
	"errors"
	"fmt"
	"os"

	"github.com/gecube/samtools-go/internal/hts"
)

// samtools collate (bamshuf.c): reads spread over temporary BAMs by a hash
// of their name, each file sorted by (hash, name, read number) with
// htslib's ks_introsort and written out; -f pairs primary reads on the fly.

func hashWang(key uint32) uint32 {
	key += ^(key << 15)
	key ^= key >> 10
	key += key << 3
	key ^= key >> 6
	key += ^(key << 11)
	key ^= key >> 16
	return key
}

// hashX31Wang is hash_X31_Wang; char is signed on Apple platforms.
func hashX31Wang(s []byte) uint32 {
	if len(s) == 0 {
		return 0
	}
	ch := func(c byte) uint32 { return uint32(int32(int8(c))) }
	h := ch(s[0])
	for _, c := range s[1:] {
		h = (h << 5) - h + ch(c)
	}
	return hashWang(h)
}

func ksInsertsort[T any](a []T, lt func(x, y *T) bool) {
	for i := 1; i < len(a); i++ {
		for j := i; j > 0 && lt(&a[j], &a[j-1]); j-- {
			a[j], a[j-1] = a[j-1], a[j]
		}
	}
}

func ksCombsort[T any](a []T, lt func(x, y *T) bool) {
	const shrink = 1.2473309501039786540366528676643
	n := len(a)
	gap := n
	for {
		if gap > 2 {
			gap = int(float64(gap) / shrink)
			if gap == 9 || gap == 10 {
				gap = 11
			}
		}
		doSwap := false
		for i := 0; i+gap < n; i++ {
			if lt(&a[i+gap], &a[i]) {
				a[i], a[i+gap] = a[i+gap], a[i]
				doSwap = true
			}
		}
		if !(doSwap || gap > 2) {
			break
		}
	}
	if gap != 1 {
		ksInsertsort(a, lt)
	}
}

// ksIntrosort is htslib ksort.h's ks_introsort, step for step.
func ksIntrosort[T any](a []T, lt func(x, y *T) bool) {
	n := len(a)
	if n < 1 {
		return
	}
	if n == 2 {
		if lt(&a[1], &a[0]) {
			a[0], a[1] = a[1], a[0]
		}
		return
	}
	d := 2
	for (1 << d) < n {
		d++
	}
	type frame struct{ l, r, d int }
	var stack []frame
	s, t := 0, n-1
	d <<= 1
	for {
		if s < t {
			d--
			if d == 0 {
				ksCombsort(a[s:t+1], lt)
				t = s
				continue
			}
			i, j := s, t
			k := i + ((j - i) >> 1) + 1
			if lt(&a[k], &a[i]) {
				if lt(&a[k], &a[j]) {
					k = j
				}
			} else if lt(&a[j], &a[i]) {
				k = i
			} else {
				k = j
			}
			rp := a[k]
			if k != t {
				a[k], a[t] = a[t], a[k]
			}
			for {
				for {
					i++
					if !lt(&a[i], &rp) {
						break
					}
				}
				for {
					j--
					if !(i <= j && lt(&rp, &a[j])) {
						break
					}
				}
				if j <= i {
					break
				}
				a[i], a[j] = a[j], a[i]
			}
			a[i], a[t] = a[t], a[i]
			if i-s > t-i {
				if i-s > 16 {
					stack = append(stack, frame{s, i - 1, d})
				}
				if t-i > 16 {
					s = i + 1
				} else {
					s = t
				}
			} else {
				if t-i > 16 {
					stack = append(stack, frame{i + 1, t, d})
				}
				if i-s > 16 {
					t = i - 1
				} else {
					t = s
				}
			}
		} else {
			if len(stack) == 0 {
				ksInsertsort(a, lt)
				return
			}
			f := stack[len(stack)-1]
			stack = stack[:len(stack)-1]
			s, t, d = f.l, f.r, f.d
		}
	}
}

type collateBin struct {
	path  string
	f     *os.File
	bw    *bufio.Writer
	bg    *hts.BGZFWriter
	buf   []byte
	count int
}

func (c *collateBin) write(b *hts.Record) error {
	c.buf = b.AppendBAM(c.buf[:0])
	c.count++
	if err := c.bg.FlushTry(len(c.buf)); err != nil {
		return err
	}
	_, err := c.bg.Write(c.buf)
	return err
}

func (c *collateBin) close() error {
	if c.bg == nil {
		return nil
	}
	err := c.bg.Close()
	if e := c.bw.Flush(); err == nil {
		err = e
	}
	if e := c.f.Close(); err == nil {
		err = e
	}
	c.bg = nil
	return err
}

func collateUsage(nFiles, store int) int {
	fmt.Fprintf(os.Stderr, "Usage: samtools collate [options...] <in.bam> [<prefix>]\n\nOptions:\n      -O       Output to stdout\n      -o       Output file name (use prefix if not set)\n      -u       Uncompressed BAM output\n      -f       Fast (only primary alignments)\n      -r       Working reads stored (with -f) [%d]\n      -l INT   Compression level [1]\n      -n INT   Number of temporary files [%d]\n      -T PREFIX\n               Write temporary files to PREFIX.nnnn.bam\n      --no-PG  do not add a PG line\n  <prefix> is required unless the -o or -O options are used.\n", store, nFiles)
	return 1
}

func atoi(s string) int {
	v, _ := hts.CStrtol([]byte(s), 10)
	return int(int32(v))
}

func mainCollate(args []string) int {
	long := append(globalLongs('@', 2003), longOpt{"no-PG", noArg, 1})
	opts, ops := getopt(args, "n:l:uOo:@:fr:T:", long)
	nFiles, clevel, store := 64, 1, 10000
	isStdout, isUn, fast, noPG := false, false, false, false
	outputFile, prefix := "", ""
	haveOut, havePrefix := false, false
	outFmt, haveFmt := "", false
	threads := 0
	for _, o := range opts {
		switch o.code {
		case 'n':
			nFiles = atoi(o.arg)
		case 'l':
			clevel = atoi(o.arg)
		case 'u':
			isUn = true
		case 'O':
			isStdout = true
		case 'o':
			outputFile, haveOut = o.arg, true
		case 'f':
			fast = true
		case 'r':
			store = atoi(o.arg)
		case 'T':
			prefix, havePrefix = o.arg, true
		case 1:
			noPG = true
		case '@':
			n, ok := threadsArg(o.arg)
			if !ok {
				return collateUsage(nFiles, store)
			}
			threads = n
		case 2003:
			f, ok := outFmtArg(o.arg)
			if !ok {
				printError("collate", "output format not supported by this port")
				return 1
			}
			outFmt, haveFmt = f, true
		case 2001, 2002, 2004, 2005, 2007, 2008:
		default:
			return collateUsage(nFiles, store)
		}
	}
	if isUn {
		clevel = 0
	}
	if len(ops) >= 2 {
		prefix, havePrefix = ops[1], true
	}
	if len(ops) == 0 {
		fmt.Fprintln(os.Stderr, "collate: no input filename specified.")
		return collateUsage(nFiles, store)
	}
	if !(havePrefix || isStdout || haveOut) {
		return collateUsage(nFiles, store)
	}
	if isStdout && haveOut {
		fmt.Fprintln(os.Stderr, "collate: -o and -O options cannot be used together.")
		return collateUsage(nFiles, store)
	}
	if nFiles < 1 {
		fmt.Fprintln(os.Stderr, "collate: -n number of files must be greater than 0.")
		return collateUsage(nFiles, store)
	}
	if !havePrefix {
		pid := os.Getpid()
		if haveOut && outputFile != "-" {
			prefix = fmt.Sprintf("%s.collate%x", outputFile, pid)
		} else {
			tmp := os.Getenv("TMPDIR")
			if tmp == "" {
				tmp = "/tmp"
			}
			prefix = fmt.Sprintf("%s/collate%x", tmp, pid)
		}
	}
	if err := bamshuf(ops[0], nFiles, prefix, clevel, isStdout, haveOut, outputFile, fast, store, outFmt, haveFmt, threads, noPG, args); err != nil {
		return 1
	}
	return 0
}

var errFail = errors.New("failed")

func bamshuf(fnIn string, nFiles int, pre string, clevel int, isStdout, haveOut bool, outputFile string, fast bool, storeMax int, outFmt string, haveFmt bool, threads int, noPG bool, args []string) error {
	in, err := hts.OpenAln(fnIn, readThreads(threads))
	if err != nil {
		printError("collate", "Cannot open input file \"%s\": No such file or directory", fnIn)
		return errFail
	}
	defer in.Close()
	h, err := in.ReadHeader()
	if err != nil {
		fmt.Fprintf(os.Stderr, "Couldn't read header for '%s'\n", fnIn)
		return errFail
	}
	if h.UpdateHD("SO", "unsorted", "GO", "query") == -1 && h.AddLine("HD", "VN", "1.6", "SO", "unsorted", "GO", "query") == -1 {
		printError("collate", "failed to update HD line")
		return errFail
	}
	level := clevel
	if level < 0 || level > 9 {
		level = 1
	}
	var path, format string
	switch {
	case !isStdout && !haveOut:
		format = "b"
		if haveFmt {
			format = outFmt
		}
		ext := "bam"
		if format == "" {
			ext = "sam"
		}
		path = pre + "." + ext
	case haveOut:
		// modew "w" + sam_open_mode(extension) + level: only .bam gives BAM.
		path = outputFile
		format = ""
		if f, ok := extFormat(outputFile); ok && f == "b" {
			format = "b"
		}
		if haveFmt {
			format = outFmt
		}
	default:
		path = "-"
		format = "b"
		if haveFmt {
			format = outFmt
		}
	}
	out, err := openAlignOut(path, format, level, threads)
	if err != nil {
		if isStdout {
			printError("collate", "Cannot open standard output")
		} else {
			printError("collate", "Cannot open output file \"%s.bam\"", pre)
		}
		return errFail
	}
	if !noPG && h.AddPG("1.25", pgCL("collate", args)) != nil {
		printError("collate", "failed to add PG line to header")
		return errFail
	}
	if out.writeHeader(h) != nil {
		printError("collate", "Couldn't write header")
		return errFail
	}
	hdrBytes := h.AppendBAM(nil)
	bins := make([]*collateBin, 0, nFiles)
	shared := hts.NewDeflater(1)
	counter := 0
	closeAll := func() {
		for _, b := range bins {
			b.close()
		}
	}
	for i := 0; i < nFiles; i++ {
		for {
			path := fmt.Sprintf("%s.%04d.bam", pre, counter)
			counter++
			f, err := os.OpenFile(path, os.O_WRONLY|os.O_CREATE|os.O_EXCL, 0644)
			if errors.Is(err, os.ErrExist) {
				continue
			}
			if err != nil {
				printError("collate", "Cannot open intermediate file \"%s\"", path)
				closeAll()
				return errFail
			}
			bw := bufio.NewWriterSize(f, 1<<14)
			bg := hts.NewBGZFWriterShared(bw, shared)
			if _, err := bg.Write(hdrBytes); err != nil || bg.Flush() != nil {
				printError("collate", "Couldn't write header to intermediate file \"%s\"", path)
				closeAll()
				return errFail
			}
			bins = append(bins, &collateBin{path: path, f: f, bw: bw, bg: bg})
			break
		}
	}
	toBin := func(b *hts.Record) error {
		x := hashX31Wang(b.Qname()) % uint32(nFiles)
		if err := bins[x].write(b); err != nil {
			printError("collate", "Couldn't write to intermediate file \"%s\"", bins[x].path)
			return err
		}
		return nil
	}
	readErr := false
	if fast {
		size := storeMax
		if size < 2 {
			size = 2
		}
		items := make([]hts.Record, size)
		written := make([]bool, size)
		for i := range written {
			written[i] = true
		}
		index := 0
		stored := map[string]int{}
		for {
			r := in.Read(h, &items[index])
			if r == -1 {
				break
			}
			if r < -1 {
				readErr = true
				break
			}
			b := &items[index]
			rf := b.Flag & (hts.FRead1 | hts.FRead2)
			if b.Flag&(hts.FSecondary|hts.FSupplementary) == 0 && (rf == hts.FRead1 || rf == hts.FRead2) {
				name := string(b.Qname())
				si, ok := stored[name]
				if !ok {
					stored[name] = index
					written[index] = false
					index++
					if index >= size {
						index = 0
					}
					if !written[index] {
						if toBin(&items[index]) != nil {
							closeAll()
							return errFail
						}
						written[index] = true
						if _, ok := stored[string(items[index].Qname())]; !ok {
							fmt.Fprintln(os.Stderr, "[collate] ERROR: stored value not in hash.")
							closeAll()
							return errFail
						}
						delete(stored, string(items[index].Qname()))
					}
				} else {
					r1, r2 := si, index
					if b.Flag&hts.FRead1 != 0 {
						r1, r2 = index, si
					}
					if out.write(h, &items[r1]) != nil || out.write(h, &items[r2]) != nil {
						fmt.Fprintln(os.Stderr, "[collate] ERROR: could not write r1 alignment.")
						closeAll()
						return errFail
					}
					written[index] = true
					written[si] = true
					delete(stored, name)
				}
			}
			// The slot is reused for the next read: give it its own buffer when it holds a stored read.
			if !written[index] {
				items[index].Data = append([]byte(nil), items[index].Data...)
			}
		}
		for i := 0; i < size; i++ {
			if !written[i] {
				if toBin(&items[i]) != nil {
					closeAll()
					return errFail
				}
				delete(stored, string(items[i].Qname()))
			}
		}
	} else {
		var b hts.Record
		for {
			r := in.Read(h, &b)
			if r == -1 {
				break
			}
			if r < -1 {
				readErr = true
				break
			}
			if toBin(&b) != nil {
				closeAll()
				return errFail
			}
		}
	}
	if readErr {
		fmt.Fprintln(os.Stderr, "Error reading input file")
		closeAll()
		out.close()
		return errFail
	}
	for _, b := range bins {
		if b.close() != nil {
			fmt.Fprintf(os.Stderr, "Error on closing '%s'\n", b.path)
			return errFail
		}
	}
	type elem struct {
		key uint32
		i   int
	}
	for _, bin := range bins {
		tin, err := hts.Open(bin.path, readThreads(threads))
		if err != nil {
			printError("collate", "Couldn't open \"%s\"", bin.path)
			return errFail
		}
		th, err := tin.ReadHeader()
		if err != nil {
			fmt.Fprintf(os.Stderr, "Error reading '%s'\n", bin.path)
			return errFail
		}
		recs := make([]hts.Record, bin.count)
		for j := 0; j < bin.count; j++ {
			if tin.Read1(th, &recs[j]) < 0 {
				fmt.Fprintf(os.Stderr, "Error reading '%s'\n", bin.path)
				return errFail
			}
		}
		tin.Close()
		os.Remove(bin.path)
		a := make([]elem, len(recs))
		for j := range recs {
			a[j] = elem{hashX31Wang(recs[j].Qname()), j}
		}
		ksIntrosort(a, func(x, y *elem) bool {
			if x.key < y.key {
				return true
			}
			if x.key == y.key {
				ra, rb := &recs[x.i], &recs[y.i]
				switch c := bytes.Compare(ra.Qname(), rb.Qname()); {
				case c < 0:
					return true
				case c == 0:
					return (ra.Flag>>6)&3 < (rb.Flag>>6)&3
				}
			}
			return false
		})
		for _, e := range a {
			if out.write(h, &recs[e.i]) != nil {
				printError("collate", "Error writing to output")
				return errFail
			}
		}
	}
	if out.close() != nil {
		fmt.Fprintln(os.Stderr, "Error on closing output")
		return errFail
	}
	return nil
}
