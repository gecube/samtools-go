package main

import (
	"bufio"

	"errors"
	"fmt"
	"io"
	"os"
	"strings"

	"github.com/gecube/hts-ports/go/internal/hts"
)

func bufioWriter(f *os.File) *bufio.Writer { return bufio.NewWriterSize(f, 1<<20) }

// rawBGZFWriter writes a BAM header through the port's BGZF writer and then
// copies compressed blocks verbatim (bgzf_raw_write), as bam_cat and
// bam_reheader do.
type rawBGZFWriter struct {
	f  *os.File
	bw *bufio.Writer
	bg *hts.BGZFWriter
}

func newRawBGZFWriter(fn string) (*rawBGZFWriter, error) {
	f := os.Stdout
	if fn != "-" {
		var err error
		if f, err = os.Create(fn); err != nil {
			return nil, err
		}
	}
	bw := bufioWriter(f)
	return &rawBGZFWriter{f: f, bw: bw, bg: hts.NewBGZFWriter(bw, -1, 0)}, nil
}

// compressed writes data as BGZF blocks and flushes (bgzf_write +
// bgzf_flush).
func (w *rawBGZFWriter) compressed(p []byte) error {
	if _, err := w.bg.Write(p); err != nil {
		return err
	}
	if err := w.bg.Flush(); err != nil {
		return err
	}
	return w.bg.Wait()
}

func (w *rawBGZFWriter) raw(p []byte) error {
	_, err := w.bw.Write(p)
	return err
}

func (w *rawBGZFWriter) close() error {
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

// rawTail returns the compressed bytes of in from the file offset next to
// the end of the file.
func rawTail(in *hts.Input, next int64) ([]byte, error) {
	f := in.File()
	if f == nil {
		return nil, errors.New("not a seekable file")
	}
	fi, err := f.Stat()
	if err != nil {
		return nil, err
	}
	if next >= fi.Size() {
		return nil, nil
	}
	buf := make([]byte, fi.Size()-next)
	if _, err := f.ReadAt(buf, next); err != nil && err != io.EOF {
		return nil, err
	}
	return buf, nil
}

func catUsage() {
	fmt.Fprint(os.Stderr, "Usage: samtools cat [options] <in1.bam>  [... <inN.bam>]\n       samtools cat [options] <in1.cram> [... <inN.cram>]\n\n")
}

func mainCat(args []string) int {
	long := []longOpt{{"no-PG", noArg, 1}, {"input-fmt-option", reqArg, optInputFmtOption},
		{"reference", reqArg, optReference}, {"verbosity", reqArg, optVerbosity}}
	opts, operands := getopt(args, "h:o:b:r:p:qf", long)
	var hdr *hts.Header
	outfn := ""
	noPG, usage := false, false
	var infns []string
	for _, o := range opts {
		switch o.code {
		case 'h':
			h, err := hts.ReadHeaderFile(o.arg)
			if err != nil {
				fmt.Fprintf(os.Stderr, "[main_cat] ERROR: failed to read the header from '%s'.\n", o.arg)
				return 1
			}
			hdr = h
		case 'o':
			outfn = o.arg
		case 'b':
			data, err := os.ReadFile(o.arg)
			if err != nil {
				printError("cat", "Invalid file list \"%s\"", o.arg)
				return 1
			}
			for _, l := range strings.Split(strings.TrimRight(string(data), "\n"), "\n") {
				if l != "" {
					infns = append(infns, strings.TrimSuffix(l, "\r"))
				}
			}
		case 1:
			noPG = true
		case 'r', 'p', 'q', 'f':
			printError("cat", "CRAM options are not supported by this port")
			return 1
		default:
			usage = true
		}
	}
	infns = append(infns, operands...)
	if len(infns) == 0 || usage {
		catUsage()
		return 1
	}
	if outfn == "" {
		outfn = "-"
	}
	first, err := hts.Open(infns[0], 1)
	if err != nil {
		printError("cat", "failed to open file '%s': %v", infns[0], err)
		return 1
	}
	defer first.Close()
	if first.Format != hts.FormatBAM {
		fmt.Fprintf(os.Stderr, "[main_cat] ERROR: input is not BAM or CRAM\n")
		return 1
	}
	if bamCat(first, infns, hdr, outfn, pgCL("cat", args), noPG) != nil {
		return 1
	}
	return 0
}

// bamCat is bam_cat with cat_check_merge_hdr: the first header (or -h),
// plus @RG lines of later files that it lacks; records are copied as
// compressed blocks.
func bamCat(first *hts.Input, fns []string, h *hts.Header, outfn, cl string, noPG bool) error {
	files := make([]*hts.Input, len(fns))
	files[0] = first
	defer func() {
		for _, f := range files[1:] {
			if f != nil {
				f.Close()
			}
		}
	}()
	var newH *hts.Header
	if h != nil {
		newH = h.Dup()
	}
	for i, fn := range fns {
		in := first
		if i > 0 {
			var err error
			if in, err = hts.Open(fn, 1); err != nil {
				printError("cat", "fail to open file '%s'", fn)
				return err
			}
			files[i] = in
			if in.Format != first.Format {
				printError("cat", "File %s is of different format!", fn)
				return errors.New("format")
			}
		}
		old, err := in.ReadHeader()
		if err != nil {
			fmt.Fprintf(os.Stderr, "[cat_check_merge_hdr] ERROR: header reading for file '%s' filed.\n", fn)
			return err
		}
		if newH == nil {
			newH = old.Dup()
			continue
		}
		n := old.CountLines("RG")
		for k := 0; k < n; k++ {
			name, ok := old.LineName("RG", k)
			if !ok {
				fmt.Fprintf(os.Stderr, "[cat_check_merge_hdr] ERROR: failed to read %d @RG line from file '%s'\n", k, fn)
				return errors.New("rg")
			}
			if newH.LineIndex("RG", name) == -1 {
				line, r := old.FindLinePos("RG", k)
				if r != 0 || newH.AddLines(line) != nil {
					fmt.Fprintf(os.Stderr, "[cat_check_merge_hdr] ERROR: failed to add @RG line 'ID:%s' from file '%s'\n", name, fn)
					return errors.New("rg")
				}
			}
		}
	}
	w, err := newRawBGZFWriter(outfn)
	if err != nil {
		printError("cat", "fail to open output file '%s'", outfn)
		return err
	}
	closed := false
	defer func() {
		if !closed {
			w.close()
		}
	}()
	if !noPG && newH.AddPG("1.25", cl) != nil {
		return errors.New("pg")
	}
	if err := w.compressed(newH.AppendBAM(nil)); err != nil {
		printError("cat", "Couldn't write header")
		return err
	}
	const es = 28
	for i, in := range files {
		rest, next, err := in.RestOfBlock()
		if err != nil {
			printError("cat", "fail to open file '%s'", fns[i])
			return err
		}
		if len(rest) > 0 {
			if err := w.compressed(rest); err != nil {
				return err
			}
		}
		raw, err := rawTail(in, next)
		if err != nil {
			return err
		}
		if len(raw) == 0 {
			continue
		}
		if len(raw) < es {
			fmt.Fprintf(os.Stderr, "[bam_cat] ERROR: truncated file?: '%s'.\n", fns[i])
			return errors.New("truncated")
		}
		body, tail := raw[:len(raw)-es], raw[len(raw)-es:]
		if err := w.raw(body); err != nil {
			return err
		}
		isize := uint32(tail[es-4]) | uint32(tail[es-3])<<8 | uint32(tail[es-2])<<16 | uint32(tail[es-1])<<24
		if tail[0] != 31 || tail[1] != 139 || isize != 0 {
			fmt.Fprintf(os.Stderr, "[bam_cat] WARNING: Unexpected block structure in file '%s'. Possible output corruption.\n", fns[i])
			if err := w.raw(tail); err != nil {
				return err
			}
		}
	}
	closed = true
	if err := w.close(); err != nil {
		fmt.Fprintf(os.Stderr, "[bam_cat] Error on closing '%s'.\n", outfn)
		return err
	}
	return nil
}

func reheaderUsage(w io.Writer) {
	fmt.Fprint(w, "Usage: samtools reheader [-P] in.header.sam in.bam > out.bam\n   or  samtools reheader [-P] -i in.header.sam file.cram\n   or  samtools reheader -c CMD in.bam\n   or  samtools reheader -c CMD in.cram\n")
}

func mainReheader(args []string) int {
	long := []longOpt{{"help", noArg, 'h'}, {"in-place", noArg, 'i'}, {"no-PG", noArg, 'P'}, {"command", reqArg, 'c'}}
	opts, operands := getopt(args, "hiPc:", long)
	inplace, noPG := false, false
	external := ""
	for _, o := range opts {
		switch o.code {
		case 'P':
			noPG = true
		case 'i':
			inplace = true
		case 'c':
			external = o.arg
		case 'h':
			reheaderUsage(os.Stdout)
			return 0
		default:
			fmt.Fprintf(os.Stderr, "Invalid option '%s'\n", strings.TrimLeft(o.bad, "-"))
			reheaderUsage(os.Stderr)
			return 1
		}
	}
	if (len(operands) != 2 || external != "") && (len(operands) != 1 || external == "") {
		reheaderUsage(os.Stderr)
		return 1
	}
	if external != "" {
		printError("reheader", "-c is not supported by this port")
		return 1
	}
	h, err := hts.ReadHeaderFile(operands[0])
	if err != nil {
		fmt.Fprintf(os.Stderr, "[main_reheader] failed to read the header for '%s'.\n", operands[0])
		return 1
	}
	in, err := hts.Open(operands[1], 1)
	if err != nil {
		printError("reheader", "fail to open file '%s'", operands[1])
		return 1
	}
	defer in.Close()
	if in.Format != hts.FormatBAM {
		printError("reheader", "input file '%s' must be BAM or CRAM", operands[1])
		return 1
	}
	if inplace {
		printError("reheader", "cannot reheader BAM '%s' in-place", operands[1])
		return 1
	}
	if bamReheader(in, h, pgCL("reheader", args), noPG) != nil {
		return 1
	}
	if in.Close() != nil {
		return 1
	}
	return 0
}

// bamReheader is bam_reheader to standard output.
func bamReheader(in *hts.Input, h *hts.Header, cl string, noPG bool) error {
	if _, err := in.ReadHeader(); err != nil {
		fmt.Fprintln(os.Stderr, "Couldn't read header")
		return err
	}
	w, err := newRawBGZFWriter("-")
	if err != nil {
		return err
	}
	if !noPG && h.AddPG("1.25", cl) != nil {
		w.close()
		return errors.New("pg")
	}
	if err := w.compressed(h.AppendBAM(nil)); err != nil {
		w.close()
		return err
	}
	rest, next, err := in.RestOfBlock()
	if err != nil {
		w.close()
		return err
	}
	if len(rest) > 0 {
		if err := w.compressed(rest); err != nil {
			w.close()
			return err
		}
	}
	raw, err := rawTail(in, next)
	if err != nil {
		w.close()
		return err
	}
	if err := w.raw(raw); err != nil {
		w.close()
		return err
	}
	return w.close()
}
