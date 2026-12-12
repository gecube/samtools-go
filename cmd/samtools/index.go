package main

import (
	"fmt"
	"io"
	"os"

	"github.com/gecube/hts-ports/go/internal/hts"
)

func indexUsage(w io.Writer) {
	fmt.Fprint(w, "Usage: samtools index -M [-bc] [-m INT] <in1.bam> <in2.bam>...\n"+
		"   or: samtools index [-bc] [-m INT] <in.bam> [out.index]\n"+
		"Options:\n"+
		"  -b, --bai            Generate BAI-format index for BAM files [default]\n"+
		"  -c, --csi            Generate CSI-format index for BAM files\n"+
		"  -m, --min-shift INT  Set minimum interval size for CSI indices to 2^INT [14]\n"+
		"  -M                   Interpret all filename arguments as files to be indexed\n"+
		"  -o, --output FILE    Write index to FILE [alternative to <out.index> in args]\n"+
		"  -@, --threads INT    Sets the number of additional threads [0]\n")
}

// nonexistentOrIndex is bam_index.c's nonexistent_or_index.
func nonexistentOrIndex(fn string) bool {
	f, err := os.Open(fn)
	if err != nil {
		return true
	}
	defer f.Close()
	var b [4]byte
	n, _ := f.Read(b[:])
	if n < 4 {
		return false
	}
	switch string(b[:]) {
	case "BAI\x01", "CSI\x01", "TBI\x01":
		return true
	}
	// A BGZF-compressed CSI/TBI.
	in, err := hts.Open(fn, 1)
	if err != nil {
		return false
	}
	defer in.Close()
	if in.Compression == hts.BGZF {
		var m [4]byte
		if k, _ := in.Read(m[:]); k == 4 && (string(m[:]) == "CSI\x01" || string(m[:]) == "TBI\x01") {
			return true
		}
	}
	return false
}

func mainIndex(args []string) int {
	long := []longOpt{
		{"threads", reqArg, '@'}, {"output", reqArg, 'o'}, {"bai", noArg, 'b'},
		{"csi", noArg, 'c'}, {"min-shift", reqArg, 'm'},
	}
	opts, files := getopt(args, "bcm:Mo:@:", long)
	csi, multiple := false, false
	nthreads := 0
	fnIdx := ""
	for _, o := range opts {
		switch o.code {
		case 'b':
			csi = false
		case 'c':
			csi = true
		case 'm':
			csi = true
			if _, ok := parseIntValue(o.arg); !ok {
				printError("index", "invalid min_shift")
				indexUsage(os.Stderr)
				return 1
			}
		case 'M':
			multiple = true
		case 'o':
			fnIdx = o.arg
		case '@':
			v, ok := parseIntValue(o.arg)
			if !ok {
				printError("index", "invalid thread count")
				indexUsage(os.Stderr)
				return 1
			}
			nthreads = v
		default:
			indexUsage(os.Stderr)
			return 1
		}
	}
	if len(files) == 0 {
		indexUsage(os.Stdout)
		return 0
	}
	if len(files) == 2 && fnIdx == "" && nonexistentOrIndex(files[1]) {
		fnIdx = files[1]
		files = files[:1]
	}
	if len(files) > 1 && !multiple {
		printError("index", "use -M to enable indexing more than one alignment file")
		return 1
	}
	if fnIdx != "" && len(files) > 1 {
		printError("index", "can't use -o with multiple input alignment files")
		return 1
	}
	if csi {
		printError("index", "CSI indexes are not supported by this port")
		return 1
	}
	for _, fn := range files {
		switch indexBuild(fn, fnIdx, nthreads) {
		case 0:
		case -2:
			printError("index", "failed to open \"%s\"", fn)
			return 1
		case -3:
			printError("index", "\"%s\" is in a format that cannot be usefully indexed", fn)
			return 1
		case -4:
			if fnIdx != "" {
				printError("index", "failed to create or write index \"%s\"", fnIdx)
			} else {
				printError("index", "failed to create or write index")
			}
			return 1
		default:
			printError("index", "failed to create index for \"%s\"", fn)
			return 1
		}
	}
	return 0
}

// indexBuild is sam_index_build3 + sam_index for BAI.
func indexBuild(fn, fnIdx string, nthreads int) int {
	in, err := hts.Open(fn, readThreads(nthreads))
	if err != nil {
		return -2
	}
	defer in.Close()
	switch in.Format {
	case hts.FormatBAM, hts.FormatSAM:
	default:
		return -3
	}
	if in.Compression != hts.BGZF {
		hts.Errorf("sam_index_build3] BAM file \"%s\" not BGZF compressed", fn)
		return -1
	}
	if in.Format != hts.FormatBAM {
		return -1
	}
	h, err := in.ReadHeader()
	if err != nil {
		return -1
	}
	idx := hts.NewBAIIndex(len(h.TargetName), in.Tell())
	var b hts.Record
	ret := 0
	for {
		ret = in.Read1(h, &b)
		if ret < 0 {
			break
		}
		if err := idx.Push(int(b.Tid), b.Pos, b.EndPos(), in.Tell(), b.Flag&hts.FUnmap == 0); err != nil {
			hts.Errorf("sam_index] Read '%s' with ref_name='%s', ref_length=%d, flags=%d, pos=%d cannot be indexed",
				b.QnameString(), h.Tid2Name(int(b.Tid)), h.Tid2Len(int(b.Tid)), b.Flag, b.Pos+1)
			return -1
		}
	}
	if ret < -1 {
		return -1
	}
	idx.Finish(in.Tell())
	if fnIdx == "" {
		fnIdx = fn + ".bai"
	}
	if err := os.WriteFile(fnIdx, idx.AppendBAI(nil), 0o644); err != nil {
		return -4
	}
	return 0
}

func mainIdxstats(args []string) int {
	long := []longOpt{{"threads", reqArg, '@'}, {"input-fmt-option", reqArg, optInputFmtOption}, {"verbosity", reqArg, optVerbosity}}
	opts, files := getopt(args, "@:X", long)
	hasIndexFile := false
	nthreads := 0
	usage := func(w io.Writer) {
		fmt.Fprint(w, "Usage: samtools idxstats [options] <in.bam>\n  -X           Include customized index file\n")
	}
	for _, o := range opts {
		switch o.code {
		case 'X':
			hasIndexFile = true
		case '@':
			v, ok := parseIntValue(o.arg)
			if !ok {
				usage(os.Stderr)
				return 1
			}
			nthreads = v
		default:
			usage(os.Stderr)
			return 1
		}
	}
	want := 1
	if hasIndexFile {
		want = 2
	}
	if len(files) != want {
		if len(files) == 0 {
			usage(os.Stdout)
			return 0
		}
		usage(os.Stderr)
		return 1
	}
	fn := files[0]
	in, err := hts.Open(fn, readThreads(nthreads))
	if err != nil {
		printError("idxstats", "failed to open \"%s\"", fn)
		return 1
	}
	defer in.Close()
	h, err := in.ReadHeader()
	if err != nil {
		printError("idxstats", "failed to read header for \"%s\"", fn)
		return 1
	}
	out := newStdout()
	defer out.Flush()
	var idx *hts.Index
	path := ""
	if hasIndexFile {
		path = files[1]
	} else {
		path, err = hts.FindIndex(fn)
	}
	if err == nil {
		idx, err = hts.LoadBAI(path)
	}
	if err != nil {
		printError("idxstats", "fail to load index for \"%s\", reverting to slow method", fn)
		if slowIdxstats(in, h, out) < 0 {
			printError("idxstats", "failed to process \"%s\"", fn)
			return 1
		}
		return 0
	}
	for i := 0; i < h.NRef(); i++ {
		fmt.Fprintf(out, "%s\t%d", h.Tid2Name(i), h.Tid2Len(i))
		u, v, _ := idx.Stat(i)
		fmt.Fprintf(out, "\t%d\t%d\n", u, v)
	}
	fmt.Fprintf(out, "*\t0\t0\t%d\n", idx.NNoCoor())
	return 0
}

// slowIdxstats is bam_index.c's slow_idxstats.
func slowIdxstats(in *hts.Input, h *hts.Header, out io.Writer) int {
	n := h.NRef()
	counts := make([][2]uint64, n+1)
	lastTid := -2
	var b hts.Record
	ret := 0
	for {
		ret = in.Read1(h, &b)
		if ret < 0 {
			break
		}
		tid := int(b.Tid)
		if tid >= n || tid < -1 {
			return -1
		}
		if tid != lastTid {
			if lastTid >= -1 && counts[tid+1][0]+counts[tid+1][1] != 0 {
				printError("idxstats", "file is not position sorted")
				return -1
			}
			lastTid = tid
		}
		if b.Flag&hts.FUnmap != 0 {
			counts[tid+1][1]++
		} else {
			counts[tid+1][0]++
		}
	}
	if ret == -1 {
		for i := 0; i < n; i++ {
			fmt.Fprintf(out, "%s\t%d\t%d\t%d\n", h.Tid2Name(i), h.Tid2Len(i), counts[i+1][0], counts[i+1][1])
		}
		fmt.Fprintf(out, "*\t0\t%d\t%d\n", counts[0][0], counts[0][1])
		return 0
	}
	return -1
}
