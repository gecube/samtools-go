package main

import (
	"bufio"
	"fmt"
	"io"
	"os"

	"github.com/gecube/samtools-go/internal/hts"
)

func newStdout() *bufio.Writer { return bufio.NewWriterSize(os.Stdout, 1<<16) }

// flagstat is bam_stat.c's bam_flagstat_t.
type flagstat struct {
	nReads, nMapped, nPairAll, nPairMap, nPairGood [2]int64
	nSgltn, nRead1, nRead2, nDup, nDiffchr         [2]int64
	nDiffhigh, nSecondary, nSupp, nPrimary         [2]int64
	nPmapped, nPdup                                [2]int64
}

func (s *flagstat) add(b *hts.Record) {
	f := int(b.Flag)
	w := 0
	if f&hts.FQCFail != 0 {
		w = 1
	}
	s.nReads[w]++
	if f&hts.FSecondary != 0 {
		s.nSecondary[w]++
	} else if f&hts.FSupplementary != 0 {
		s.nSupp[w]++
	} else {
		s.nPrimary[w]++
		if f&hts.FPaired != 0 {
			s.nPairAll[w]++
			if f&hts.FProperPair != 0 && f&hts.FUnmap == 0 {
				s.nPairGood[w]++
			}
			if f&hts.FRead1 != 0 {
				s.nRead1[w]++
			}
			if f&hts.FRead2 != 0 {
				s.nRead2[w]++
			}
			if f&hts.FMUnmap != 0 && f&hts.FUnmap == 0 {
				s.nSgltn[w]++
			}
			if f&hts.FUnmap == 0 && f&hts.FMUnmap == 0 {
				s.nPairMap[w]++
				if b.Mtid != b.Tid {
					s.nDiffchr[w]++
					if b.Qual >= 5 {
						s.nDiffhigh[w]++
					}
				}
			}
		}
		if f&hts.FUnmap == 0 {
			s.nPmapped[w]++
		}
		if f&hts.FDup != 0 {
			s.nPdup[w]++
		}
	}
	if f&hts.FUnmap == 0 {
		s.nMapped[w]++
	}
	if f&hts.FDup != 0 {
		s.nDup[w]++
	}
}

// percent is bam_stat.c's percent(): (float)n / total * 100.0 with "%.2f%%".
func percent(n, total int64) string {
	if total == 0 {
		return "N/A"
	}
	v := float64(float32(n)/float32(total)) * 100.0
	return fmt.Sprintf("%.2f%%", v)
}

func percentJSON(n, total int64) string {
	if total == 0 {
		return "null"
	}
	v := float64(float32(n)/float32(total)) * 100.0
	return fmt.Sprintf("%.2f", v)
}

func (s *flagstat) writeDefault(w io.Writer) {
	p := func(f string, a [2]int64) { fmt.Fprintf(w, "%d + %d "+f+"\n", a[0], a[1]) }
	pp := func(f string, a, t [2]int64) {
		fmt.Fprintf(w, "%d + %d "+f+" (%s : %s)\n", a[0], a[1], percent(a[0], t[0]), percent(a[1], t[1]))
	}
	p("in total (QC-passed reads + QC-failed reads)", s.nReads)
	p("primary", s.nPrimary)
	p("secondary", s.nSecondary)
	p("supplementary", s.nSupp)
	p("duplicates", s.nDup)
	p("primary duplicates", s.nPdup)
	pp("mapped", s.nMapped, s.nReads)
	pp("primary mapped", s.nPmapped, s.nPrimary)
	p("paired in sequencing", s.nPairAll)
	p("read1", s.nRead1)
	p("read2", s.nRead2)
	pp("properly paired", s.nPairGood, s.nPairAll)
	p("with itself and mate mapped", s.nPairMap)
	pp("singletons", s.nSgltn, s.nPairAll)
	p("with mate mapped to a different chr", s.nDiffchr)
	p("with mate mapped to a different chr (mapQ>=5)", s.nDiffhigh)
}

func (s *flagstat) writeTSV(w io.Writer) {
	p := func(f string, a [2]int64) { fmt.Fprintf(w, "%d\t%d\t"+f+"\n", a[0], a[1]) }
	pc := func(f string, a, t [2]int64) {
		fmt.Fprintf(w, "%s\t%s\t"+f+"\n", percent(a[0], t[0]), percent(a[1], t[1]))
	}
	p("total (QC-passed reads + QC-failed reads)", s.nReads)
	p("primary", s.nPrimary)
	p("secondary", s.nSecondary)
	p("supplementary", s.nSupp)
	p("duplicates", s.nDup)
	p("primary duplicates", s.nPdup)
	p("mapped", s.nMapped)
	pc("mapped %%", s.nMapped, s.nReads)
	p("primary mapped", s.nPmapped)
	pc("primary mapped %%", s.nPmapped, s.nPrimary)
	p("paired in sequencing", s.nPairAll)
	p("read1", s.nRead1)
	p("read2", s.nRead2)
	p("properly paired", s.nPairGood)
	pc("properly paired %%", s.nPairGood, s.nPairAll)
	p("with itself and mate mapped", s.nPairMap)
	p("singletons", s.nSgltn)
	pc("singletons %%", s.nSgltn, s.nPairAll)
	p("with mate mapped to a different chr", s.nDiffchr)
	p("with mate mapped to a different chr (mapQ>=5)", s.nDiffhigh)
}

func (s *flagstat) writeJSON(w io.Writer) {
	fmt.Fprint(w, "{\n")
	for k, name := range []string{"QC-passed reads", "QC-failed reads"} {
		fmt.Fprintf(w, " \"%s\": { \n", name)
		fmt.Fprintf(w, "  \"total\": %d, \n", s.nReads[k])
		fmt.Fprintf(w, "  \"primary\": %d, \n", s.nPrimary[k])
		fmt.Fprintf(w, "  \"secondary\": %d, \n", s.nSecondary[k])
		fmt.Fprintf(w, "  \"supplementary\": %d, \n", s.nSupp[k])
		fmt.Fprintf(w, "  \"duplicates\": %d, \n", s.nDup[k])
		fmt.Fprintf(w, "  \"primary duplicates\": %d, \n", s.nPdup[k])
		fmt.Fprintf(w, "  \"mapped\": %d, \n", s.nMapped[k])
		fmt.Fprintf(w, "  \"mapped %%\": %s, \n", percentJSON(s.nMapped[k], s.nReads[k]))
		fmt.Fprintf(w, "  \"primary mapped\": %d, \n", s.nPmapped[k])
		fmt.Fprintf(w, "  \"primary mapped %%\": %s, \n", percentJSON(s.nPmapped[k], s.nPrimary[k]))
		fmt.Fprintf(w, "  \"paired in sequencing\": %d, \n", s.nPairAll[k])
		fmt.Fprintf(w, "  \"read1\": %d, \n", s.nRead1[k])
		fmt.Fprintf(w, "  \"read2\": %d, \n", s.nRead2[k])
		fmt.Fprintf(w, "  \"properly paired\": %d, \n", s.nPairGood[k])
		fmt.Fprintf(w, "  \"properly paired %%\": %s, \n", percentJSON(s.nPairGood[k], s.nPairAll[k]))
		fmt.Fprintf(w, "  \"with itself and mate mapped\": %d, \n", s.nPairMap[k])
		fmt.Fprintf(w, "  \"singletons\": %d, \n", s.nSgltn[k])
		fmt.Fprintf(w, "  \"singletons %%\": %s, \n", percentJSON(s.nSgltn[k], s.nPairAll[k]))
		fmt.Fprintf(w, "  \"with mate mapped to a different chr\": %d, \n", s.nDiffchr[k])
		fmt.Fprintf(w, "  \"with mate mapped to a different chr (mapQ >= 5)\": %d \n", s.nDiffhigh[k])
		if k == 0 {
			fmt.Fprint(w, " },\n")
		} else {
			fmt.Fprint(w, " }\n")
		}
	}
	fmt.Fprint(w, "}\n")
}

func mainFlagstat(args []string) int {
	long := []longOpt{{"threads", reqArg, '@'}, {"input-fmt-option", reqArg, optInputFmtOption},
		{"output-fmt", reqArg, 'O'}, {"verbosity", reqArg, optVerbosity}}
	opts, files := getopt(args, "@:O:", long)
	usage := func(w io.Writer, code int) int {
		fmt.Fprint(w, "Usage: samtools flagstat [options] <in.bam>\n")
		return code
	}
	outFmt := "default"
	nthreads := 0
	for _, o := range opts {
		switch o.code {
		case 'O':
			outFmt = o.arg
		case '@':
			v, ok := parseIntValue(o.arg)
			if !ok {
				return usage(os.Stderr, 1)
			}
			nthreads = v
		default:
			return usage(os.Stderr, 1)
		}
	}
	if len(files) != 1 {
		if len(files) == 0 {
			return usage(os.Stdout, 0)
		}
		return usage(os.Stderr, 1)
	}
	fn := files[0]
	in, err := hts.Open(fn, readThreads(nthreads))
	if err != nil {
		printError("flagstat", "Cannot open input file \"%s\"", fn)
		return 1
	}
	defer in.Close()
	h, err := in.ReadHeader()
	if err != nil {
		fmt.Fprintf(os.Stderr, "Failed to read header for \"%s\"\n", fn)
		return 1
	}
	in.Stream()
	var s flagstat
	var b hts.Record
	ret := 0
	for {
		ret = in.Read1(h, &b)
		if ret < 0 {
			break
		}
		s.add(&b)
	}
	if ret != -1 {
		printError("flagstat", "error reading from \"%s\"", fn)
		return 1
	}
	out := newStdout()
	defer out.Flush()
	switch outFmt {
	case "json", "JSON":
		s.writeJSON(out)
	case "tsv", "TSV":
		s.writeTSV(out)
	default:
		s.writeDefault(out)
	}
	return 0
}

// mainQuickcheck is bam_quickcheck.c (POSIX getopt: options first).
func mainQuickcheck(args []string) int {
	verbose, quiet, unmapped := 0, false, false
	i := 0
	for ; i < len(args); i++ {
		a := args[i]
		if a == "--" {
			i++
			break
		}
		if len(a) < 2 || a[0] != '-' {
			break
		}
		for _, c := range a[1:] {
			switch c {
			case 'u':
				unmapped = true
			case 'v':
				verbose++
			case 'q':
				quiet = true
			default:
				fmt.Fprint(os.Stderr, "Usage: samtools quickcheck [options] <input> [...]\n")
				return 1
			}
		}
	}
	files := args[i:]
	if len(files) < 1 {
		fmt.Fprint(os.Stdout, "Usage: samtools quickcheck [options] <input> [...]\n")
		return 1
	}
	// hts_verbose = 0 (3 from -vvvv): no htslib warnings, the missing EOF
	// block's among them.
	hts.LogLevel = 0
	if verbose >= 4 {
		hts.LogLevel = 3
	}
	const (
		qcFailOpen    = 2
		qcNotSequence = 4
		qcBadHeader   = 8
		qcNoEOFBlock  = 16
		qcFailClose   = 32
	)
	out := newStdout()
	defer out.Flush()
	ret := 0
	for _, fn := range files {
		state := 0
		qcErr := func(s int, v int, msg string) {
			state |= s
			if !quiet || verbose >= v {
				fmt.Fprintf(os.Stderr, msg, fn)
			}
		}
		in, err := hts.Open(fn, 1)
		if err != nil {
			qcErr(qcFailOpen, 2, "%s could not be opened for reading.\n")
		} else {
			if !in.IsSequence() {
				qcErr(qcNotSequence, 2, "%s was not identified as sequence data.\n")
			} else {
				h, err := in.ReadHeader()
				if err != nil {
					qcErr(qcBadHeader, 2, "%s caused an error whilst reading its header.\n")
				} else if !unmapped && h.NRef() <= 0 {
					qcErr(qcBadHeader, 2, "%s had no targets in header.\n")
				}
			}
			switch in.CheckEOF() {
			case -1:
				qcErr(qcNoEOFBlock, 2, "%s caused an error whilst checking for EOF block.\n")
			case 0:
				qcErr(qcNoEOFBlock, 2, "%s was missing EOF block when one should be present.\n")
			}
			if in.Close() != nil {
				qcErr(qcFailClose, 2, "%s did not close cleanly.\n")
			}
		}
		if state > 0 && verbose >= 1 {
			fmt.Fprintf(out, "%s\n", fn)
		}
		ret |= state
	}
	return ret
}
