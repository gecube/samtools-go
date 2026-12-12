package main

import (
	"bufio"
	"fmt"
	"io"
	"os"
	"strings"

	"github.com/gecube/hts-ports/go/internal/faidx"
	"github.com/gecube/hts-ports/go/internal/hts"
)

// faidxCompBase is faidx.c's comp_base table.
var faidxCompBase = func() [256]byte {
	var t [256]byte
	for i := range t {
		t[i] = byte(i)
	}
	up := "TVGHEFCDIJMLKNOPQYSAABWXRZ"
	for i := 0; i < 26; i++ {
		t['A'+i] = up[i]
		t['a'+i] = up[i] + 'a' - 'A'
	}
	return t
}()

func faidxUsage(w io.Writer, code int) int {
	fmt.Fprint(w, "Usage: samtools faidx <file.fa|file.fa.gz> [<reg> [...]]\n"+
		"Option: \n"+
		"  -o, --output FILE        Write FASTA to file.\n"+
		"  -n, --length INT         Length of FASTA sequence line. [60]\n"+
		"  -c, --continue           Continue after trying to retrieve missing region.\n"+
		"  -r, --region-file FILE   File of regions.  Format is chr:from-to. One per line.\n"+
		"  -i, --reverse-complement Reverse complement sequences.\n"+
		"      --mark-strand TYPE   Add strand indicator to sequence name\n"+
		"                           TYPE = rc   for /rc on negative strand (default)\n"+
		"                                  no   for no strand indicator\n"+
		"                                  sign for (+) / (-)\n"+
		"                                  custom,<pos>,<neg> for custom indicator\n"+
		"      --fai-idx      FILE  name of the index file (default file.fa.fai).\n"+
		"      --gzi-idx      FILE  name of compressed file index (default file.fa.gz.gzi).\n"+
		"  -f, --fastq              File and index in FASTQ format.\n"+
		"  -h, --help               This message.\n")
	return code
}

type faidxOut struct {
	w   *bufio.Writer
	bg  *hts.BGZFWriter
	dst io.Writer
}

func (o *faidxOut) write(p []byte) error {
	_, err := o.dst.Write(p)
	return err
}

// mainFaidx is samtools faidx (faidx_core with FAI_FASTA).
func mainFaidx(args []string) int {
	const (
		optMarkStrand = 1000 + iota
		optFaiIdx
		optGziIdx
	)
	long := []longOpt{
		{"threads", reqArg, '@'}, {"output", reqArg, 'o'}, {"help", noArg, 'h'},
		{"length", reqArg, 'n'}, {"continue", noArg, 'c'}, {"region-file", reqArg, 'r'},
		{"fastq", noArg, 'f'}, {"reverse-complement", noArg, 'i'},
		{"mark-strand", reqArg, optMarkStrand}, {"fai-idx", reqArg, optFaiIdx}, {"gzi-idx", reqArg, optGziIdx},
	}
	opts, files := getopt(args, "ho:n:cr:fi@:", long)
	format := faidx.FormatFASTA
	lineLen := int64(-60) // DEFAULT_FASTA_LINE_LEN: negative means "as in the input"
	ignore, rev, isBgzip := false, false, false
	outFile, regionFile, faiName, gziName := "", "", "", ""
	posName, negName := "", "/rc"
	for _, o := range opts {
		switch o.code {
		case 'o':
			outFile = o.arg
			if k := strings.LastIndexByte(outFile, '.'); k >= 0 {
				switch outFile[k:] {
				case ".gz", ".bgz", ".bgzf":
					isBgzip = true
				}
			}
		case 'n':
			v, _, _ := strtol(o.arg, 10)
			lineLen = v
			if lineLen < 0 {
				fmt.Fprintf(os.Stderr, "[faidx] bad line length '%s', using default:%d\n", o.arg, 60)
				lineLen = 60
			}
		case 'c':
			ignore = true
		case 'r':
			regionFile = o.arg
		case 'f':
			format = faidx.FormatFASTQ
		case 'i':
			rev = true
		case 'h':
			return faidxUsage(os.Stdout, 0)
		case optMarkStrand:
			switch {
			case o.arg == "no":
				posName, negName = "", ""
			case o.arg == "sign":
				posName, negName = "(+)", "(-)"
			case o.arg == "rc":
				posName, negName = "", "/rc"
			case strings.HasPrefix(o.arg, "custom,"):
				p, n, _ := strings.Cut(o.arg[7:], ",")
				posName, negName = p, n
			default:
				fmt.Fprintf(os.Stderr, "[faidx] Unknown --mark-strand option \"%s\"\n", o.arg)
				return faidxUsage(os.Stderr, 1)
			}
		case optFaiIdx:
			faiName = o.arg
		case optGziIdx:
			gziName = o.arg
		case '@':
			if _, ok := parseIntValue(o.arg); !ok {
				fmt.Fprintf(os.Stderr, "[faidx] Invalid option \"%s\"\n", o.arg)
				return 1
			}
		default:
			return faidxUsage(os.Stderr, 1)
		}
	}
	if len(files) == 0 {
		return faidxUsage(os.Stdout, 0)
	}
	fn := files[0]
	couldNot := func(what string) {
		if faiName != "" {
			fmt.Fprintf(os.Stderr, "[faidx] Could not %s fai index %s", what, faiName)
		} else {
			fmt.Fprintf(os.Stderr, "[faidx] Could not %s fai index %s.fai", what, fn)
		}
		if gziName != "" {
			fmt.Fprintf(os.Stderr, " or compressed index %s\n", gziName)
		} else {
			fmt.Fprintf(os.Stderr, "\n")
		}
	}
	if len(files) == 1 && regionFile == "" {
		if outFile != "" && faiName == "" {
			faiName = outFile
		}
		if faidx.Build(fn, faiName, gziName) != nil {
			couldNot("build")
			return 1
		}
		return 0
	}
	fx, err := faidx.Load(fn, faiName, gziName, format)
	if err != nil {
		couldNot("load")
		return 1
	}
	defer fx.Close()

	out := &faidxOut{}
	var outF *os.File
	if outFile != "" {
		if outFile == fn {
			fmt.Fprintf(os.Stderr, "[faidx] Same input/output : %s\n", outFile)
			return 1
		}
		outF, err = os.Create(outFile)
		if err != nil {
			fmt.Fprintf(os.Stderr, "[faidx] Cannot open \"%s\" for writing :%v.\n", outFile, err)
			return 1
		}
		out.w = bufio.NewWriterSize(outF, 1<<16)
		if isBgzip {
			out.bg = hts.NewBGZFWriter(out.w, 4, 0)
			out.dst = out.bg
		} else {
			out.dst = out.w
		}
	} else {
		out.w = bufio.NewWriterSize(os.Stdout, 1<<16)
		out.dst = out.w
	}
	closeOut := func(status int) int {
		if out.bg != nil {
			if out.bg.Close() != nil {
				status = 1
			}
		}
		if out.w.Flush() != nil {
			printError("faidx", "Failed to flush output\n")
			status = 1
		}
		if outF != nil && outF.Close() != nil {
			status = 1
		}
		return status
	}

	status := 0
	if regionFile != "" {
		data, err := os.ReadFile(regionFile)
		if err != nil {
			fmt.Fprintf(os.Stderr, "[faidx] Failed to open \"%s\" for reading.\n", regionFile)
			return closeOut(1)
		}
		status = 1
		lines := strings.SplitAfter(string(data), "\n")
		for _, l := range lines {
			if l == "" {
				continue
			}
			// khgetline drops the newline (and a preceding \r).
			l = strings.TrimSuffix(l, "\n")
			l = strings.TrimSuffix(l, "\r")
			if status = faidxWriteOutput(fx, out, l, ignore, lineLen, rev, posName, negName, format); status != 0 {
				break
			}
		}
		if status != 0 {
			return closeOut(status)
		}
	}
	status = 0
	for _, reg := range files[1:] {
		if status = faidxWriteOutput(fx, out, reg, ignore, lineLen, rev, posName, negName, format); status != 0 {
			break
		}
	}
	return closeOut(status)
}

// faidxWriteOutput is faidx.c's write_output: 0 ok, 1 failure.
func faidxWriteOutput(fx *faidx.Faidx, out *faidxOut, name string, ignore bool, length int64, rev bool,
	posName, negName string, format int) int {
	wrap := length
	if wrap < 0 {
		wrap = fx.LineLength(name)
	}
	if wrap <= 0 {
		wrap = int64(^uint64(0) >> 1)
	}
	seq, seqLen := fx.Fetch(name, false)
	if rev && seqLen > 0 {
		faidxRevComp(seq)
	}
	lead := byte('>')
	if format != faidx.FormatFASTA {
		lead = '@'
	}
	suffix := posName
	if rev {
		suffix = negName
	}
	if out.write([]byte(string(lead)+name+suffix+"\n")) != nil {
		fmt.Fprintf(os.Stderr, "[faidx] Failed to write buffer.\n")
		return 1
	}
	if faidxWriteLine(fx, out, seq, name, ignore, wrap, seqLen) < 0 {
		return 1
	}
	if format == faidx.FormatFASTQ {
		qual, qlen := fx.Fetch(name, true)
		if rev && qlen > 0 {
			for i, j := 0, len(qual)-1; i < j; i, j = i+1, j-1 {
				qual[i], qual[j] = qual[j], qual[i]
			}
		}
		if out.write([]byte("+\n")) != nil {
			fmt.Fprintf(os.Stderr, "[faidx] Failed to write buffer\n")
			return 1
		}
		if faidxWriteLine(fx, out, qual, name, ignore, wrap, qlen) < 0 {
			return 1
		}
	}
	return 0
}

// faidxWriteLine is faidx.c's write_line.
func faidxWriteLine(fx *faidx.Faidx, out *faidxOut, line []byte, name string, ignore bool, length, seqLen int64) int {
	if seqLen < 0 {
		fmt.Fprintf(os.Stderr, "[faidx] Failed to fetch sequence in %s\n", name)
		if ignore && seqLen == -2 {
			return 0
		}
		return -1
	} else if seqLen == 0 {
		fmt.Fprintf(os.Stderr, "[faidx] Zero length sequence: %s\n", name)
	} else if _, beg, end, ok := faidx.ParseRegion(name, fx.Lookup); ok && end < int64(^uint64(0)>>1) && seqLen != end-beg {
		fmt.Fprintf(os.Stderr, "[faidx] Truncated sequence: %s\n", name)
	}
	for i := int64(0); i < seqLen; i += length {
		n := length
		if i+length >= seqLen || i+length < 0 {
			n = seqLen - i
		}
		if out.write(line[i:i+n]) != nil || out.write([]byte{'\n'}) != nil {
			printError("faidx", "failed to write output")
			return -1
		}
		if n < length {
			break
		}
	}
	return 0
}

// faidxRevComp is faidx.c's reverse_complement.
func faidxRevComp(s []byte) {
	i, j := 0, len(s)-1
	for i <= j {
		c := s[i]
		s[i] = faidxCompBase[s[j]]
		s[j] = faidxCompBase[c]
		i++
		j--
	}
}
