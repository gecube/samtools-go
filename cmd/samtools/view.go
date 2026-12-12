package main

import (
	"bufio"
	"fmt"
	"io"
	"os"
	"strings"

	"github.com/gecube/hts-ports/go/internal/hts"
)

const (
	optAddFlags = 128 + iota
	optInclFlags
	optKeepTag
	optNoHeader
	optNoPG
	optRemoveFlags
	optHelp
	optSaveCounts
	optRegionFile
	optSubsample
	optSubsampleSeed
	optRemoveUR
	optInputFmt
	optOutputFmt
	optReference
	optWriteIndex
	optVerbosity
	optInputFmtOption
	optOutputFmtOption
)

// viewSettings is the part of samview_settings_t this port implements.
type viewSettings struct {
	minMapQ               int
	flagOn, flagOff       int
	flagAnyOn, flagAllOff int
	removeFlag, addFlag   int
	keepTag, removeTag    map[uint16]bool
	rnHash                map[string]bool // -N read names
	rnDiscard             bool            // -N ^file
	filter                viewFilter      // -e expression
	isCount               bool
	count                 int64
	header                *hts.Header
	in                    *hts.Input
	out                   recordWriter
	fnIn, fnOut           string
	line                  []byte
}

// recordWriter is the output side of view: SAM text or BAM.
type recordWriter interface {
	writeHeader(h *hts.Header) error
	write(h *hts.Header, b *hts.Record) error
	close() error
}

type samWriter struct {
	w    *bufio.Writer
	c    io.Closer
	line []byte
}

func (s *samWriter) writeHeader(h *hts.Header) error {
	s.line = h.AppendSAMText(s.line[:0])
	_, err := s.w.Write(s.line)
	return err
}

func (s *samWriter) write(h *hts.Header, b *hts.Record) error {
	var err error
	s.line, err = hts.AppendSAM(s.line[:0], h, b)
	if err != nil {
		hts.Errorf("sam_format1_append] Corrupted aux data for read %s flag %d", b.QnameString(), b.Flag)
		return err
	}
	s.line = append(s.line, '\n')
	_, err = s.w.Write(s.line)
	return err
}

func (s *samWriter) close() error {
	err := s.w.Flush()
	if s.c != nil {
		if e := s.c.Close(); err == nil {
			err = e
		}
	}
	return err
}

type bamWriter struct {
	f   *os.File
	bw  *bufio.Writer
	bg  *hts.BGZFWriter
	buf []byte
}

// newBAMWriter writes BAM to f; level < 0 is the default, threads the
// number of compression workers (0: compress in the caller).
func newBAMWriter(f *os.File, level, threads int) (*bamWriter, error) {
	bw := bufio.NewWriterSize(f, 1<<20)
	return &bamWriter{f: f, bw: bw, bg: hts.NewBGZFWriter(bw, level, threads)}, nil
}

func (w *bamWriter) writeHeader(h *hts.Header) error {
	w.buf = h.AppendBAM(w.buf[:0])
	if _, err := w.bg.Write(w.buf); err != nil {
		return err
	}
	return w.bg.Flush()
}

func (w *bamWriter) write(h *hts.Header, b *hts.Record) error {
	w.buf = b.AppendBAM(w.buf[:0])
	if err := w.bg.FlushTry(len(w.buf)); err != nil {
		return err
	}
	_, err := w.bg.Write(w.buf)
	return err
}

func (w *bamWriter) close() error {
	err := w.bg.Close()
	if e := w.bw.Flush(); err == nil {
		err = e
	}
	if w.f != os.Stdout {
		if e := w.f.Close(); err == nil {
			err = e
		}
	}
	return err
}

func viewUsage(w io.Writer) {
	fmt.Fprint(w, "\nUsage: samtools view [options] <in.bam>|<in.sam>|<in.cram> [region ...]\n\n")
}

func parseAuxList(set map[uint16]bool, arg string) bool {
	for len(arg) >= 2 {
		set[uint16(arg[0])<<8|uint16(arg[1])] = true
		arg = arg[2:]
		if len(arg) > 0 && arg[0] == ',' {
			arg = arg[1:]
		} else if len(arg) != 0 {
			break
		}
	}
	if len(arg) != 0 {
		fmt.Fprintf(os.Stderr, "main_samview: Error parsing option, auxiliary tags should be exactly two characters long.\n")
		return false
	}
	return true
}

func mainView(args []string) (ret int) {
	long := []longOpt{
		{"input-fmt", reqArg, optInputFmt}, {"input-fmt-option", reqArg, optInputFmtOption},
		{"output-fmt", reqArg, 'O'}, {"output-fmt-option", reqArg, optOutputFmtOption},
		{"reference", reqArg, 'T'}, {"threads", reqArg, '@'}, {"write-index", noArg, optWriteIndex},
		{"verbosity", reqArg, optVerbosity},
		{"add-flags", reqArg, optAddFlags}, {"bam", noArg, 'b'}, {"count", noArg, 'c'},
		{"cram", noArg, 'C'}, {"customised-index", noArg, 'X'}, {"customized-index", noArg, 'X'},
		{"excl-flags", reqArg, 'F'}, {"exclude-flags", reqArg, 'F'},
		{"excl-no-read-group", noArg, 'n'}, {"excl-no-readgroup", noArg, 'n'},
		{"exclude-no-read-group", noArg, 'n'}, {"exclude-no-readgroup", noArg, 'n'},
		{"expr", reqArg, 'e'}, {"expression", reqArg, 'e'}, {"fai-reference", reqArg, 't'},
		{"fast", noArg, '1'}, {"fetch-pairs", noArg, 'P'}, {"header-only", noArg, 'H'},
		{"help", noArg, optHelp}, {"incl-flags", reqArg, optInclFlags},
		{"include-flags", reqArg, optInclFlags}, {"rf", reqArg, optInclFlags},
		{"keep-tag", reqArg, optKeepTag}, {"library", reqArg, 'l'}, {"min-mapq", reqArg, 'q'},
		{"min-MQ", reqArg, 'q'}, {"min-mq", reqArg, 'q'}, {"min-qlen", reqArg, 'm'},
		{"no-header", noArg, optNoHeader}, {"no-PG", noArg, optNoPG}, {"output", reqArg, 'o'},
		{"output-unselected", reqArg, 'U'}, {"QNAME-file", reqArg, 'N'}, {"qname-file", reqArg, 'N'},
		{"read-group", reqArg, 'r'}, {"read-group-file", reqArg, 'R'}, {"readgroup", reqArg, 'r'},
		{"readgroup-file", reqArg, 'R'}, {"region-file", reqArg, optRegionFile},
		{"regions-file", reqArg, optRegionFile}, {"remove-B", noArg, 'B'},
		{"remove-flags", reqArg, optRemoveFlags}, {"remove-tag", reqArg, 'x'},
		{"require-flags", reqArg, 'f'}, {"save-counts", reqArg, optSaveCounts},
		{"subsample", reqArg, optSubsample}, {"subsample-seed", reqArg, optSubsampleSeed},
		{"tag", reqArg, 'd'}, {"tag-file", reqArg, 'D'}, {"target-file", reqArg, 'L'},
		{"targets-file", reqArg, 'L'}, {"uncompressed", noArg, 'u'}, {"unmap", noArg, 'p'},
		{"unoutput", reqArg, 'U'}, {"use-index", noArg, 'M'}, {"with-header", noArg, 'h'},
		{"sanitize", reqArg, 'z'}, {"remove-ur", noArg, optRemoveUR},
	}
	opts, operands := getopt(args, "SbBcCt:h1Ho:O:q:f:F:G:ul:r:T:R:N:d:D:L:s:@:m:x:U:MXe:pPz:n", long)

	st := &viewSettings{}
	isHeader, isHeaderOnly, noPG := false, false, false
	compressLevel := -1
	outFormat := ""
	nthreads := 0
	flagArg := func(a string) (int, bool) {
		f := str2flag(a)
		if f < 0 {
			printError("view", "Unknown flag '%s'", a)
			return 0, false
		}
		return f, true
	}
	for _, o := range opts {
		switch o.code {
		case 'c':
			st.isCount = true
		case 'b':
			outFormat = "b"
		case 'C':
			printError("view", "CRAM output is not supported by this port")
			return 1
		case 'h':
			isHeader = true
		case 'H':
			isHeaderOnly = true
		case optNoHeader:
			isHeader, isHeaderOnly = false, false
		case 'o':
			st.fnOut = o.arg
		case 'f':
			f, ok := flagArg(o.arg)
			if !ok {
				return 1
			}
			st.flagOn |= f
		case 'F':
			f, ok := flagArg(o.arg)
			if !ok {
				return 1
			}
			st.flagOff |= f
		case optInclFlags:
			f, ok := flagArg(o.arg)
			if !ok {
				return 1
			}
			st.flagAnyOn |= f
		case 'G':
			f, ok := flagArg(o.arg)
			if !ok {
				return 1
			}
			st.flagAllOff |= f
		case optRemoveFlags:
			f, ok := flagArg(o.arg)
			if !ok {
				return 1
			}
			st.removeFlag |= f
		case optAddFlags:
			f, ok := flagArg(o.arg)
			if !ok {
				return 1
			}
			st.addFlag |= f
		case 'q':
			v, ok := parseIntValue(o.arg)
			if !ok {
				printError("view", "Incorrect min_mapQ \"%s\"", o.arg)
				return 0 // samtools jumps to view_end with ret still 0
			}
			st.minMapQ = v
		case 'u':
			compressLevel = 0
		case '1':
			compressLevel = 1
		case 'S':
		case 'N':
			// add_read_names_file / populate_lookup_from_file
			fn := o.arg
			discard := strings.HasPrefix(fn, "^")
			if st.rnHash != nil && st.rnDiscard != discard {
				printError("view", "cannot mix include and exclude read-name files in the same command line")
				return 1
			}
			if st.rnHash == nil {
				st.rnHash = map[string]bool{}
			}
			st.rnDiscard = discard
			if discard {
				fn = fn[1:]
			}
			data, err := os.ReadFile(fn)
			if err != nil {
				printError("view", "failed to open \"%s\" for reading: %v", fn, err)
				return 1
			}
			for _, w := range strings.Fields(string(data)) {
				// fscanf("%1023s"): longer words are split in 1023-byte pieces.
				for len(w) > 1023 {
					st.rnHash[w[:1023]] = true
					w = w[1023:]
				}
				st.rnHash[w] = true
			}
		case 'e':
			f, err := compileViewFilter(o.arg)
			if err != nil {
				printError("main_samview", "Couldn't initialise filter")
				return 1
			}
			st.filter = f
		case optNoPG:
			noPG = true
		case optKeepTag:
			if st.keepTag == nil {
				st.keepTag = map[uint16]bool{}
			}
			if !parseAuxList(st.keepTag, o.arg) {
				viewUsage(os.Stderr)
				return 1
			}
		case 'x':
			if strings.HasPrefix(o.arg, "^") {
				if st.keepTag == nil {
					st.keepTag = map[uint16]bool{}
				}
				if !parseAuxList(st.keepTag, o.arg[1:]) {
					viewUsage(os.Stderr)
					return 1
				}
			} else {
				if st.removeTag == nil {
					st.removeTag = map[uint16]bool{}
				}
				if !parseAuxList(st.removeTag, o.arg) {
					viewUsage(os.Stderr)
					return 1
				}
			}
		case '@':
			v, ok := threadsArg(o.arg)
			if !ok {
				fmt.Fprintln(os.Stderr, "Invalid threads value.")
				viewUsage(os.Stderr)
				return 1
			}
			nthreads = v
		case optHelp:
			viewUsage(os.Stdout)
			return 0
		case 'O':
			switch strings.ToLower(o.arg) {
			case "sam":
				outFormat = "s"
			case "bam":
				outFormat = "b"
			default:
				printError("view", "unsupported output format \"%s\" in this port", o.arg)
				return 1
			}
		case '?':
			if strings.HasPrefix(o.bad, "--") {
				printError("view", "unrecognised option '%s'", o.bad)
			} else {
				printError("view", "invalid option -- '%s'", strings.TrimPrefix(o.bad, "-"))
			}
			viewUsage(os.Stderr)
			return 1
		default:
			printError("view", "option '%c' is not supported by this port", rune(o.code))
			return 1
		}
	}
	if isHeaderOnly {
		isHeader = true
	}
	// Output mode (sam_open_mode on -o, then -b/-u/-1).
	outBAM := false
	if outFormat == "b" {
		outBAM = true
	} else if outFormat == "" && compressLevel >= 0 {
		// -1 or -u without -b: BAM unless the file name says otherwise.
		outBAM = !(st.fnOut != "" && strings.HasSuffix(strings.ToLower(st.fnOut), ".sam"))
	} else if outFormat == "" && st.fnOut != "" && strings.HasSuffix(strings.ToLower(st.fnOut), ".bam") {
		outBAM = true
	}
	if len(operands) == 0 {
		if fi, err := os.Stdin.Stat(); err == nil && fi.Mode()&os.ModeCharDevice != 0 {
			printError("view", "No input provided or missing option argument.")
			viewUsage(os.Stderr)
			return 1
		}
	}
	st.fnIn = "-"
	if len(operands) > 0 {
		st.fnIn = operands[0]
	}
	in, err := hts.Open(st.fnIn, readThreads(nthreads))
	if err != nil {
		printError("view", "failed to open \"%s\" for reading: %v", st.fnIn, err)
		return 1
	}
	st.in = in
	defer in.Close()
	h, err := in.ReadHeader()
	if err != nil {
		fmt.Fprintf(os.Stderr, "[main_samview] fail to read the header from \"%s\".\n", st.fnIn)
		return 1
	}
	st.header = h

	var countOut *os.File
	if !st.isCount {
		var f *os.File
		if st.fnOut != "" {
			f, err = os.Create(st.fnOut)
			if err != nil {
				printError("view", "failed to open \"%s\" for writing: %v", st.fnOut, err)
				return 1
			}
		} else {
			f = os.Stdout
		}
		if outBAM {
			level := compressLevel
			if level < 0 {
				level = -1 // gzip.DefaultCompression
			}
			bw, err := newBAMWriter(f, level, writeThreads(nthreads))
			if err != nil {
				printError("view", "failed to open output: %v", err)
				return 1
			}
			st.out = bw
		} else {
			var c io.Closer
			if f != os.Stdout {
				c = f
			}
			st.out = &samWriter{w: bufio.NewWriterSize(f, 1<<20), c: c}
		}
		// check_sam_close on every exit path from here on.
		defer func() {
			if err := st.out.close(); err != nil {
				printError("view", "error closing output: %v", err)
				ret = 1
			}
		}()
		if !noPG {
			// samtools_add_pg_line: CL is stringify_argv of the whole
			// command line (TABs become spaces).
			cl := strings.ReplaceAll(strings.Join(append([]string{os.Args[0], "view"}, args...), " "), "\t", " ")
			if h.AddPG("1.25", cl) != nil {
				printError("view", "failed to add PG line to the header")
				return 1
			}
		}
		if isHeader || outBAM {
			if err := st.out.writeHeader(h); err != nil {
				fmt.Fprintf(os.Stderr, "[main_samview] failed to write the SAM header\n")
				return 1
			}
		}
	} else if st.fnOut != "" {
		countOut, err = os.Create(st.fnOut)
		if err != nil {
			printError("view", "can't create \"%s\": %v", st.fnOut, err)
			return 1
		}
		defer countOut.Close()
	}
	regs := operands
	if len(regs) > 0 {
		regs = regs[1:]
	}
	if isHeaderOnly {
		// goto view_end
	} else if len(regs) == 0 {
		in.Stream()
		ret = st.streamView()
	} else {
		idxPath, err := hts.FindIndex(st.fnIn)
		var idx *hts.Index
		if err == nil {
			idx, err = hts.LoadBAI(idxPath)
		}
		if err != nil || st.fnIn == "-" {
			printError("view", "Random alignment retrieval only works for indexed SAM.gz, BAM or CRAM files.")
			return 1
		}
		for _, reg := range regs {
			it := idx.QueryString(h, reg)
			if it == nil {
				fmt.Fprintf(os.Stderr, "[main_samview] region \"%s\" specifies an invalid region or unknown reference. Continue anyway.\n", reg)
				continue
			}
			if r := st.regionView(it); r != 0 {
				ret = r
				break
			}
		}
	}
	if st.isCount && ret == 0 {
		w := io.Writer(os.Stdout)
		if countOut != nil {
			w = countOut
		}
		fmt.Fprintf(w, "%d\n", st.count)
	}
	return ret
}

// readThreads is the number of BGZF decompression workers for samtools'
// -@ N ("N additional threads"): N, and none without -@ (htslib then
// decompresses in the calling thread). Reading and writing each get N
// workers; htslib shares one pool of N between them.
func readThreads(n int) int {
	return max(n, 0)
}

// writeThreads is the number of BGZF compression workers for -@ N.
func writeThreads(n int) int {
	return max(n, 0)
}

// viewFilter is a compiled -e expression (hts_filter_t): sam_passes_filter
// returns 1 pass, 0 fail, < 0 error.
type viewFilter func(h *hts.Header, b *hts.Record) int

// processAln is process_aln for the filters this port implements: 0 keep,
// 1 reject, -1 error.
func (st *viewSettings) processAln(b *hts.Record) int {
	if st.filter != nil {
		r := st.filter(st.header, b)
		if r < 0 {
			return -1
		}
		if r == 0 {
			return 1
		}
	}
	f := int(b.Flag)
	if int(b.Qual) < st.minMapQ || f&st.flagOn != st.flagOn || f&st.flagOff != 0 {
		return 1
	}
	if st.flagAllOff != 0 && f&st.flagAllOff == st.flagAllOff {
		return 1
	}
	if st.flagAnyOn != 0 && f&st.flagAnyOn == 0 {
		return 1
	}
	if st.rnHash != nil {
		if !st.rnHash[b.QnameString()] != st.rnDiscard {
			return 1
		}
	}
	return 0
}

// adjustTags is sam_view.c's adjust_tags.
func (st *viewSettings) adjustTags(b *hts.Record) bool {
	set, keep := st.keepTag, true
	if set == nil {
		set, keep = st.removeTag, false
	}
	if set == nil {
		return true
	}
	ok := b.FilterAux(func(key uint16) bool { return set[key] == keep })
	if !ok {
		printError("view", "malformed aux data for record \"%s\"", b.QnameString())
	}
	return ok
}

// processOne is process_one_record: ok is false on error; writeErr is set
// when the error was a failed write (check_sam_write1's *retp).
func (st *viewSettings) processOne(b *hts.Record) (ok, writeErr bool) {
	switch st.processAln(b) {
	case -1:
		return false, false
	case 1:
		return true, false
	}
	if !st.isCount {
		if st.addFlag != 0 {
			b.Flag |= uint16(st.addFlag)
		}
		if st.removeFlag != 0 {
			b.Flag &^= uint16(st.removeFlag)
		}
		if !st.adjustTags(b) {
			return false, false
		}
		if err := st.out.write(st.header, b); err != nil {
			if st.fnOut != "" {
				printError("view", "writing to \"%s\" failed", st.fnOut)
			} else {
				printError("view", "writing to standard output failed")
			}
			return false, true
		}
	}
	st.count++
	return true, false
}

// streamView is stream_view.
func (st *viewSettings) streamView() int {
	var b hts.Record
	r := 0
	writeErr := false
	for {
		r = st.in.Read1(st.header, &b)
		if r < 0 {
			break
		}
		ok, we := st.processOne(&b)
		writeErr = writeErr || we
		if !ok {
			printError("view", "error reading file \"%s\"", st.fnIn)
			return 1
		}
	}
	if r < -1 {
		printError("view", "error reading file \"%s\"", st.fnIn)
		return 1
	}
	if writeErr {
		return 1
	}
	return 0
}

// regionView is multi_region_view for a single-region iterator.
func (st *viewSettings) regionView(it *hts.Iter) int {
	var b hts.Record
	r := 0
	writeErr := false
	for {
		r = it.Next(st.in, st.header, &b)
		if r < 0 {
			break
		}
		ok, we := st.processOne(&b)
		writeErr = writeErr || we
		if !ok {
			break
		}
	}
	if r < -1 {
		printError("view", "retrieval of region failed")
		return 1
	}
	if writeErr {
		return 1
	}
	return 0
}
