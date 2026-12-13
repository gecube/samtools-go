// Command bcftools is a Go port of a subset of bcftools 1.25 (view, query,
// index, sort, concat, filter) whose output matches the C tool.
package main

import (
	"bufio"
	"fmt"
	"os"
	"runtime/debug"
	"strconv"
	"strings"
	"syscall"
	"time"

	"github.com/gecube/samtools-go/internal/vcf"
)

func main() { os.Exit(run(os.Args[1:])) }

func run(args []string) int {
	if len(args) == 0 {
		fmt.Fprint(os.Stderr, "\nProgram: bcftools (Tools for variant calling and manipulating VCFs and BCFs)\nVersion: 1.25 (Go port)\n\nUsage:   bcftools [--version|--version-only] [--help] <command> <argument>\n\nCommands: view query index sort concat filter\n\n")
		return 1
	}
	switch args[0] {
	case "view":
		return mainView(args)
	case "query":
		return mainQuery(args)
	case "index":
		return mainIndex(args)
	case "sort":
		return mainSort(args)
	case "concat":
		return mainConcat(args)
	case "filter":
		return mainFilter(args)
	case "--version":
		fmt.Println("bcftools 1.25\nUsing htslib 1.25\nCopyright (C) 2026 Genome Research Ltd.")
		return 0
	}
	fmt.Fprintf(os.Stderr, "[main] unrecognized command '%s'\n", args[0])
	return 1
}

// fail is bcftools' error(): message and exit status 255.
// abortC is a failed C assert(): its message, then death by SIGABRT (wait status 134 in a shell), as bcftools
// dies. Go's own crash report for the signal goes to /dev/null.
func abortC(msg string) {
	fmt.Fprintln(os.Stderr, msg)
	debug.SetTraceback("crash")
	if f, err := os.OpenFile(os.DevNull, os.O_WRONLY, 0); err == nil {
		syscall.Dup2(int(f.Fd()), 2)
	}
	syscall.Kill(os.Getpid(), syscall.SIGABRT)
	select {}
}

func fail(format string, a ...any) int {
	fmt.Fprintf(os.Stderr, format, a...)
	return 255
}

// fail1 is a message and return 1 (usage errors, the cases bcftools returns 1).
func fail1(format string, a ...any) int {
	fmt.Fprintf(os.Stderr, format, a...)
	return 1
}

// ---- option parsing (getopt_long subset) ----

type opt struct {
	short  byte
	long   string
	hasArg bool
	optArg bool // optional argument (attached only)
}

type parsed struct {
	name string
	arg  string
}

func getopt(args []string, opts []opt) ([]parsed, []string, error) {
	var out []parsed
	var rest []string
	for i := 0; i < len(args); i++ {
		a := args[i]
		if a == "--" {
			rest = append(rest, args[i+1:]...)
			break
		}
		if strings.HasPrefix(a, "--") && len(a) > 2 {
			name, val, has := strings.Cut(a[2:], "=")
			var found *opt
			for k := range opts {
				if opts[k].long == name {
					found = &opts[k]
				}
			}
			if found == nil {
				return nil, nil, fmt.Errorf("unrecognized option '%s'", a)
			}
			key := found.long
			if found.short != 0 {
				key = string(found.short)
			}
			if found.hasArg && !has {
				if i+1 >= len(args) {
					return nil, nil, fmt.Errorf("option '%s' requires an argument", a)
				}
				i++
				val = args[i]
			}
			out = append(out, parsed{key, val})
			continue
		}
		if strings.HasPrefix(a, "-") && len(a) > 1 {
			for j := 1; j < len(a); j++ {
				var found *opt
				for k := range opts {
					if opts[k].short == a[j] {
						found = &opts[k]
					}
				}
				if found == nil {
					return nil, nil, fmt.Errorf("invalid option -- '%c'", a[j])
				}
				if found.hasArg {
					val := a[j+1:]
					if val == "" {
						if i+1 >= len(args) {
							return nil, nil, fmt.Errorf("option requires an argument -- '%c'", a[j])
						}
						i++
						val = args[i]
					}
					out = append(out, parsed{string(found.short), val})
					break
				}
				out = append(out, parsed{string(found.short), ""})
			}
			continue
		}
		rest = append(rest, a)
	}
	return out, rest, nil
}

// ---- shared pieces ----

func appendVersion(h *vcf.Header, args []string, cmd string) {
	h.Append("##bcftools_" + cmd + "Version=1.25+htslib-1.25")
	t := time.Now().Format("Mon Jan _2 15:04:05 2006")
	h.Append("##bcftools_" + cmd + "Command=" + strings.Join(args, " ") + "; Date=" + t)
}

// outMode is set_wmode: the -O type (and level) or the type the file name implies.
func outMode(otype, fn string) (string, int) {
	level := -1
	if otype != "" {
		m := otype[:1]
		if len(otype) > 1 {
			if v, err := strconv.Atoi(otype[1:]); err == nil {
				level = v
			}
		}
		return m, level
	}
	l := strings.ToLower(fn)
	switch {
	case strings.HasSuffix(l, ".bcf"):
		return "b", level
	case strings.HasSuffix(l, ".vcf.gz"), strings.HasSuffix(l, ".vcf.bgz"), strings.HasSuffix(l, ".gz"):
		return "z", level
	}
	return "v", level
}

func readList(s string, isFile bool) ([]string, error) {
	if !isFile {
		return strings.Split(s, ","), nil
	}
	f, err := os.Open(s)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var out []string
	sc := bufio.NewScanner(f)
	for sc.Scan() {
		l := strings.TrimRight(sc.Text(), "\r")
		if l == "" {
			continue
		}
		out = append(out, l)
	}
	return out, nil
}

// source yields records of one input with -r/-R (index jumps) or -t/-T (streaming filter).
type source struct {
	r        *vcf.Reader
	regions  *vcf.Regions
	targets  *vcf.Regions
	tExclude bool
	err      error
	// region iteration state
	ri       int
	inRegion bool
	curRid   int
	idx      *idxInfo
}

type idxInfo struct {
	first func(name string) (uint64, bool)
}

func openSource(fn, regions string, regIsFile bool, targets string, tgtIsFile bool) (*source, error) {
	r, err := vcf.Open(fn)
	if err != nil {
		if r != nil && r.Empty || err == vcf.ErrFormat {
			return nil, fmt.Errorf("Failed to read from %s: unknown file type", fn)
		}
		return nil, fmt.Errorf("Failed to read from %s: %v", fnName(fn), err)
	}
	s := &source{r: r, curRid: -1} // vcf.Open has added the index's missing contigs (vcf_hdr_read)
	if regions != "" {
		if r.Comp != vcf.BGZF {
			return nil, fmt.Errorf("Failed to read from %s: not compressed with bgzip", fnName(fn))
		}
		var rs *vcf.Regions
		if regIsFile {
			rs, err = vcf.ReadRegionFile(regions)
		} else {
			rs, err = vcf.ParseRegionString(regions)
		}
		if err != nil {
			return nil, fmt.Errorf("Failed to read the regions: %s", regions)
		}
		ipath, err := vcf.FindIndex(fn, r.IsBCF)
		if err != nil {
			return nil, fmt.Errorf("Failed to read from %s: could not load index", fnName(fn))
		}
		L, err := vcf.LoadIndex(ipath)
		if err != nil {
			return nil, fmt.Errorf("Failed to read from %s: could not load index", fnName(fn))
		}
		names := vcf.TbxNames(L.Meta)
		s.idx = &idxInfo{first: func(name string) (uint64, bool) {
			tid := -1
			if names != nil {
				for i, n := range names {
					if n == name {
						tid = i
					}
				}
			} else {
				tid = r.Header.Rid(name)
			}
			if tid < 0 {
				return 0, false
			}
			return L.FirstOffset(tid)
		}}
		s.regions = rs
		s.ri = -1
	}
	if targets != "" {
		t := targets
		if strings.HasPrefix(t, "^") {
			s.tExclude = true
			t = t[1:]
		}
		var ts *vcf.Regions
		if tgtIsFile {
			ts, err = vcf.ReadRegionFile(t)
		} else {
			ts, err = vcf.ParseRegionString(t)
		}
		if err != nil {
			return nil, fmt.Errorf("Failed to read the targets: %s", t)
		}
		s.targets = ts
	}
	return s, nil
}

func fnName(fn string) string { return fn }

// next reads the next record passing regions/targets.
func (s *source) next(rec *vcf.Record) bool {
	h := s.r.Header
	for {
		if s.regions != nil {
			for !s.inRegion {
				s.ri++
				if s.ri >= len(s.regions.Names) {
					return false
				}
				name := s.regions.Names[s.ri]
				off, ok := s.idx.first(name)
				if !ok {
					continue
				}
				if err := s.r.Seek(off); err != nil {
					s.err = err
					return false
				}
				s.inRegion = true
				s.curRid = -2
			}
			ok, err := s.r.Read(rec)
			if err != nil {
				s.err = err
				return false
			}
			name := s.regions.Names[s.ri]
			if !ok || h.Ctgs[rec.Rid] != name {
				s.inRegion = false
				continue
			}
			regs := s.regions.Regs[name]
			if rec.Pos > regs[len(regs)-1].End {
				s.inRegion = false
				continue
			}
			end := rec.Pos + rec.Rlen - 1
			if end < rec.Pos {
				end = rec.Pos
			}
			if !s.regions.Overlaps(name, rec.Pos, end) {
				continue
			}
		} else {
			ok, err := s.r.Read(rec)
			if err != nil {
				s.err = err
				return false
			}
			if !ok {
				return false
			}
		}
		if s.targets != nil {
			in := s.targets.Overlaps(h.Ctgs[rec.Rid], rec.Pos, rec.Pos)
			if in == s.tExclude {
				continue
			}
		}
		return true
	}
}

// subsetFmt is bcf_subset: keep samples imap (old indexes) in FORMAT data.
func subsetFmt(rec *vcf.Record, imap []int) {
	rec.Unpack()
	if len(imap) == 0 {
		rec.Fmt = nil
		rec.NSample = 0
		rec.Repack()
		rec.NSample = 0
		return
	}
	for i := range rec.Fmt {
		f := &rec.Fmt[i]
		sz := f.Size()
		d := make([]byte, 0, sz*len(imap))
		for _, j := range imap {
			d = append(d, f.Data[j*sz:(j+1)*sz]...)
		}
		f.Data = d
	}
	rec.NSample = len(imap)
	rec.Repack()
}

// finish reports the reader's state at the end as bcftools does: view returns
// the synced reader's errnum (vcf_parse_error 8, bcf_read_error 9, no_eof 6),
// the other commands call error() (255).
func (s *source) finish(isView bool) int {
	code := 0
	msg := ""
	switch {
	case s.err != nil && s.r.ReadErr:
		code, msg = 9, "BCF read error"
	case s.err != nil:
		code, msg = 8, "VCF parse error"
	case s.r.NoEOF:
		code, msg = 6, "no BGZF EOF marker; file may be truncated"
	}
	if code == 0 {
		return 0
	}
	fmt.Fprintf(os.Stderr, "Error: %s\n", msg)
	if isView {
		return code
	}
	return 255
}
