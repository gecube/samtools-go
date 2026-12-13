package main

import (
	"bufio"
	"fmt"
	"io"
	"os"
	"sort"
	"strconv"
	"strings"

	"github.com/gecube/samtools-go/internal/hts"
	"github.com/gecube/samtools-go/internal/vcf"
)

// ---- index ----

var indexOpts = []opt{
	{'c', "csi", false, false}, {'t', "tbi", false, false}, {'f', "force", false, false},
	{'m', "min-shift", true, false}, {'s', "stats", false, false}, {'n', "nrecords", false, false},
	{'a', "all", false, false}, {0, "threads", true, false}, {'v', "verbosity", true, false},
	{'o', "output", true, false}, {0, "output-file", true, false},
}

func mainIndex(args []string) int {
	ps, rest, err := getopt(args[1:], indexOpts)
	if err != nil {
		return fail1("index: %v\n", err)
	}
	force, tbi := false, false
	minShift := 14
	stats := 0
	out := ""
	for _, p := range ps {
		switch p.name {
		case "c":
			tbi = false
		case "t":
			tbi, minShift = true, 0
		case "f":
			force = true
		case "m":
			v, err := strconv.Atoi(p.arg)
			if err != nil {
				return fail("Could not parse argument: --min-shift %s\n", p.arg)
			}
			minShift = v
		case "s":
			stats |= 1
		case "n":
			stats |= 2
		case "a":
			stats |= 4
		case "o", "output-file":
			out = p.arg
		}
	}
	if minShift == 0 {
		tbi = true
	}
	if stats > 2 && stats&1 != 0 && stats&2 != 0 {
		return fail1("[E::main_vcfindex] expected only one of --stats or --nrecords options\n")
	}
	if tbi && minShift > 0 {
		return fail1("[E::main_vcfindex] min-shift option only expected for CSI indices \n")
	}
	if minShift < 0 || minShift > 30 {
		return fail1("[E::main_vcfindex] expected min_shift in range [0,30] (%d)\n", minShift)
	}
	if len(rest) == 0 {
		return fail1("Usage: bcftools index [options] <in.bcf>|<in.vcf.gz>\n")
	}
	fn := rest[0]
	if stats != 0 {
		return indexStats(fn, stats)
	}
	idxFn := out
	if idxFn == "" {
		if fn == "-" {
			return fail1("[E::main_vcfindex] must specify an output path for index file when reading VCF/BCF from stdin\n")
		}
		if tbi {
			idxFn = fn + ".tbi"
		} else {
			idxFn = fn + ".csi"
		}
	}
	if !force {
		if st, err := os.Stat(idxFn); err == nil {
			if sf, err2 := os.Stat(fn); err2 == nil && !sf.ModTime().After(st.ModTime()) {
				return fail1("[E::main_vcfindex] the index file exists. Please use '-f' to overwrite %s\n", idxFn)
			}
		}
		r, err := vcf.Open(fn)
		if r == nil && err != nil {
			return fail("index: failed to open %s\n", fn)
		}
		if r.Comp != vcf.BGZF {
			return fail("index: the file is not BGZF compressed, cannot index: %s\n", fn)
		}
		r.Close()
		f, _ := os.Open(fn)
		var tail [28]byte
		st, _ := f.Stat()
		ok := false
		if st.Size() >= 28 {
			f.ReadAt(tail[:], st.Size()-28)
			ok = string(tail[:]) == "\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00"
		}
		f.Close()
		if !ok {
			return fail("index: the input is probably truncated, use -f to index anyway: %s\n", fn)
		}
	}
	data, ret := vcf.BuildIndex(fn, minShift)
	if ret != 0 {
		switch ret {
		case -2:
			return fail("index: failed to open \"%s\"\n", fn)
		case -3:
			return fail("index: \"%s\" is in a format that cannot be usefully indexed\n", fn)
		}
		return fail("index: failed to create index for \"%s\"\n", fn)
	}
	if err := vcf.WriteIndexFile(idxFn, data); err != nil {
		return fail("index: failed to create index for \"%s\"\n", fn)
	}
	return 0
}

func indexStats(fn string, stats int) int {
	r, err := vcf.Open(fn)
	if err != nil {
		if stats&1 != 0 {
			return fail("Could not read %s\n", fn)
		}
	}
	isBCF := r != nil && r.IsBCF
	var path string
	low := strings.ToLower(fn)
	if strings.HasSuffix(low, ".bcf") {
		path = fn + ".csi"
	} else if strings.HasSuffix(low, ".vcf.gz") {
		path = fn + ".tbi"
		if _, err := os.Stat(path); err != nil {
			path = fn + ".csi"
		}
	} else {
		path, _ = vcf.FindIndex(fn, isBCF)
	}
	L, err := vcf.LoadIndex(path)
	if err != nil {
		return fail("No index file could be found for '%s'. Use 'bcftools index' to create one\n", fn)
	}
	names := vcf.TbxNames(L.Meta)
	tbx := names != nil
	nseq := len(L.Refs)
	if tbx {
		nseq = len(names)
	}
	w := bufio.NewWriter(os.Stdout)
	defer w.Flush()
	var sum uint64
	for tid := 0; tid < nseq; tid++ {
		recs, _, ok := L.MetaBinStats(tid)
		sum += recs
		if stats&2 != 0 || recs == 0 && stats&4 == 0 {
			continue
		}
		name := "n/a"
		if tbx {
			name = names[tid]
		} else if r != nil && r.Header != nil && tid < len(r.Header.Ctgs) {
			name = r.Header.Ctgs[tid]
		}
		length := "."
		if r != nil && r.Header != nil {
			for _, hr := range r.Header.Hrecs {
				if hr.Type == vcf.HlCtg && hr.FindKey("ID") >= 0 && hr.Vals[hr.FindKey("ID")] == name {
					if k := hr.FindKey("length"); k >= 0 {
						length = hr.Vals[k]
					}
				}
			}
		}
		if ok {
			fmt.Fprintf(w, "%s\t%s\t%d\n", name, length, recs)
		} else {
			fmt.Fprintf(w, "%s\t%s\t.\n", name, length)
		}
	}
	if stats&2 != 0 {
		fmt.Fprintf(w, "%d\n", sum)
	}
	return 0
}

// ---- sort ----

var sortOpts = []opt{
	{'m', "max-mem", true, false}, {'o', "output", true, false}, {'O', "output-type", true, false},
	{'T', "temp-dir", true, false}, {0, "write-index", true, true}, {0, "threads", true, false}, {'v', "verbosity", true, false},
	{'W', "", false, false},
}

func strcasecmp(a, b string) int {
	for i := 0; i < len(a) && i < len(b); i++ {
		x, y := a[i], b[i]
		if x >= 'A' && x <= 'Z' {
			x += 32
		}
		if y >= 'A' && y <= 'Z' {
			y += 32
		}
		if x != y {
			return int(x) - int(y)
		}
	}
	return len(a) - len(b)
}

// cmpRec is cmp_packed_bcf_pos_ref_alt_stable (with sort.SliceStable for the tie-breaker).
func cmpRec(a, b *vcf.Record) int {
	if a.Rid != b.Rid {
		if a.Rid < b.Rid {
			return -1
		}
		return 1
	}
	if a.Pos != b.Pos {
		if a.Pos < b.Pos {
			return -1
		}
		return 1
	}
	a.Unpack()
	b.Unpack()
	for i := 0; i < a.NAllele; i++ {
		if i >= b.NAllele {
			return 1
		}
		if c := strings.Compare(a.Alleles[i], b.Alleles[i]); c != 0 { // the packed comparison is case-sensitive
			return c
		}
	}
	if a.NAllele < b.NAllele {
		return -1
	}
	return 0
}

func mainSort(args []string) int {
	ps, rest, err := getopt(args[1:], sortOpts)
	if err != nil {
		return fail1("sort: %v\n", err)
	}
	var out, otype string
	noVersion := false
	for _, p := range ps {
		switch p.name {
		case "o":
			out = p.arg
		case "O":
			otype = p.arg
		case "no-version":
			noVersion = true
		}
	}
	fn := "-"
	if len(rest) > 0 {
		fn = rest[0]
	}
	r, err := vcf.Open(fn)
	if err != nil {
		return fail("Could not read: %s\n", fn)
	}
	h := r.Header
	_ = noVersion
	var recs []*vcf.Record
	for {
		var rec vcf.Record
		ok, err := r.Read(&rec)
		if err != nil {
			return fail("Error encountered while parsing the input\n")
		}
		if !ok {
			break
		}
		if rec.Pos > 1<<31-1 || rec.Rlen > 1<<31-1 {
			fmt.Fprintf(os.Stderr, "[E::bcf_write1] Data at %s:%d contains 64-bit values not representable in BCF. Please use VCF instead\n", h.Ctgs[rec.Rid], rec.Pos+1)
			return fail("Error: failed to write\n")
		}
		if rec.Errcode != 0 {
			// sort keeps records as BCF in memory: bcf_write refuses one with an unchecked error.
			fmt.Fprintf(os.Stderr, "[E::bcf_write] Unchecked error (%d) at %s:%d\n", rec.Errcode, h.Ctgs[rec.Rid], rec.Pos+1)
			return fail("Error: failed to write\n")
		}
		recs = append(recs, rec.Clone())
	}
	sort.SliceStable(recs, func(i, j int) bool { return cmpRec(recs[i], recs[j]) < 0 })
	mode, level := outMode(otype, out)
	w, err := vcf.Create(out, mode, level)
	if err != nil {
		return fail("%s: %v\n", out, err)
	}
	w.WriteHeader(h)
	for _, rec := range recs {
		if err := w.Write(rec); err != nil {
			return 1
		}
	}
	if err := w.Close(); err != nil {
		return 1
	}
	return 0
}

// ---- concat ----

var concatOpts = []opt{
	{'a', "allow-overlaps", false, false}, {'D', "remove-duplicates", false, false}, {'d', "rm-dups", true, false},
	{'f', "file-list", true, false}, {'n', "naive", false, false}, {0, "naive-force", false, false},
	{'o', "output", true, false}, {'O', "output-type", true, false}, {0, "no-version", false, false},
	{0, "threads", true, false},
}

func mainConcat(args []string) int {
	ps, rest, err := getopt(args[1:], concatOpts)
	if err != nil {
		return fail1("concat: %v\n", err)
	}
	var out, otype, flist string
	naive, noVersion := false, false
	for _, p := range ps {
		switch p.name {
		case "o":
			out = p.arg
		case "O":
			otype = p.arg
		case "f":
			flist = p.arg
		case "n", "naive-force":
			naive = true
		case "no-version":
			noVersion = true
		}
	}
	files := rest
	if flist != "" {
		l, err := readList(flist, true)
		if err != nil {
			return fail("Could not read the file: %s\n", flist)
		}
		files = l
	}
	if len(files) == 0 {
		return fail1("Usage: bcftools concat [options] <A.vcf.gz> [<B.vcf.gz> [...]]\n")
	}
	if naive {
		return concatNaive(files, out)
	}
	var h *vcf.Header
	var w *vcf.Writer
	for i, fn := range files {
		r, err := vcf.Open(fn)
		if err != nil {
			return fail("Failed to open %s: %v\n", fn, err)
		}
		if i == 0 {
			h = r.Header.Dup()
			if !noVersion {
				appendVersion(h, args, "concat")
			}
			mode, level := outMode(otype, out)
			if w, err = vcf.Create(out, mode, level); err != nil {
				return fail("%s: %v\n", out, err)
			}
			w.WriteHeader(h)
		}
		var rec vcf.Record
		for {
			ok, err := r.Read(&rec)
			if err != nil {
				w.Close()
				return fail("Error: VCF parse error\n")
			}
			if !ok {
				break
			}
			rec.Unpack()
			// Translate ids from this file's header to the output header.
			translate(r.Header, h, &rec)
			if err := w.Write(&rec); err != nil {
				return 1
			}
		}
		r.Close()
	}
	if err := w.Close(); err != nil {
		return 1
	}
	return 0
}

// translate is bcf_translate for headers with the same lines (ids may differ).
func translate(src, dst *vcf.Header, r *vcf.Record) {
	same := len(src.IDs) == len(dst.IDs) && len(src.Ctgs) == len(dst.Ctgs)
	if same {
		for i := range src.IDs {
			if src.IDs[i] != dst.IDs[i] {
				same = false
			}
		}
		for i := range src.Ctgs {
			if src.Ctgs[i] != dst.Ctgs[i] {
				same = false
			}
		}
	}
	if same {
		return
	}
	r.Rid = dst.Rid(src.Ctgs[r.Rid])
	for i := range r.Flt {
		r.Flt[i] = dst.ID(src.IDs[r.Flt[i]])
	}
	for i := range r.Info {
		r.Info[i].Key = dst.ID(src.IDs[r.Info[i].Key])
	}
	for i := range r.Fmt {
		r.Fmt[i].ID = dst.ID(src.IDs[r.Fmt[i].ID])
	}
	r.Repack()
}

// concatNaive copies the compressed data of each file after the first's header.
func concatNaive(files []string, out string) int {
	var dst io.Writer = os.Stdout
	var f *os.File
	if out != "" && out != "-" {
		var err error
		if f, err = os.Create(out); err != nil {
			return fail("%s: %v\n", out, err)
		}
		dst = f
	}
	bw := bufio.NewWriterSize(dst, 1<<20)
	var firstHdr []byte
	for i, fn := range files {
		r, err := vcf.Open(fn)
		if err != nil {
			return fail("Failed to open %s\n", fn)
		}
		if r.Comp != vcf.BGZF {
			return fail("The file is not BGZF compressed: %s\n", fn)
		}
		hdr := r.Header.Format(r.IsBCF)
		off := r.Tell()
		if r.IsBCF {
			off = r.HeaderEnd()
		} else {
			off = r.HeaderEnd()
		}
		if off&0xffff != 0 {
			return fail("[naive_concat] Error: the header is not terminated at the BGZF block boundary in %s\n", fn)
		}
		if i == 0 {
			firstHdr = hdr
			// copy the header blocks raw
			raw, _ := os.ReadFile(fn)
			bw.Write(raw[:off>>16])
		} else if string(hdr) != string(firstHdr) {
			return fail("Different headers in %s and %s\n", files[0], fn)
		}
		raw, err := os.ReadFile(fn)
		if err != nil {
			return fail("Failed to read %s\n", fn)
		}
		body := raw[off>>16:]
		if len(body) >= 28 && string(body[len(body)-28:]) == string(hts.EOFMarker()) {
			body = body[:len(body)-28]
		}
		bw.Write(body)
		r.Close()
	}
	bw.Write(hts.EOFMarker())
	bw.Flush()
	if f != nil {
		f.Close()
	}
	return 0
}

// ---- filter ----

var filterOpts = []opt{
	{'e', "exclude", true, false}, {'i', "include", true, false}, {'S', "set-GTs", true, false},
	{'s', "soft-filter", true, false}, {'m', "mode", true, false}, {'o', "output", true, false},
	{'O', "output-type", true, false}, {0, "no-version", false, false}, {'r', "regions", true, false},
	{'R', "regions-file", true, false}, {'t', "targets", true, false}, {'T', "targets-file", true, false},
	{0, "threads", true, false},
}

func mainFilter(args []string) int {
	ps, rest, err := getopt(args[1:], filterOpts)
	if err != nil {
		return fail1("filter: %v\n", err)
	}
	var incl, excl, setGT, soft, mode, out, otype, regions, targets string
	var regFile, tgtFile, noVersion bool
	for _, p := range ps {
		switch p.name {
		case "e":
			excl = p.arg
		case "i":
			incl = p.arg
		case "S":
			setGT = p.arg
		case "s":
			soft = p.arg
		case "m":
			mode = p.arg
		case "o":
			out = p.arg
		case "O":
			otype = p.arg
		case "no-version":
			noVersion = true
		case "r":
			regions, regFile = p.arg, false
		case "R":
			regions, regFile = p.arg, true
		case "t":
			targets, tgtFile = p.arg, false
		case "T":
			targets, tgtFile = p.arg, true
		}
	}
	_ = mode
	fn := "-"
	if len(rest) > 0 {
		fn = rest[0]
	}
	src, err := openSource(fn, regions, regFile, targets, tgtFile)
	if err != nil {
		return fail("%v\n", err)
	}
	h := src.r.Header
	var filt *vcf.Filter
	expr := incl
	if expr == "" {
		expr = excl
	}
	if expr != "" {
		if filt, err = vcf.NewFilter(h, expr); err != nil {
			return fail("%v\n", err)
		}
	}
	failID := -1
	if soft != "" && filt != nil {
		name := soft
		if name == "+" {
			for i := 1; ; i++ {
				name = "Filter" + strconv.Itoa(i)
				if id := h.ID(name); id < 0 || h.IDHrec(id, vcf.HlFlt) == nil {
					break
				}
			}
		}
		if id := h.ID(name); id < 0 || h.IDHrec(id, vcf.HlFlt) == nil {
			h.Append(fmt.Sprintf("##FILTER=<ID=%s,Description=\"Set if %s: %s\">", name,
				map[bool]string{true: "true", false: "not true"}[excl != ""], expr))
		}
		failID = h.ID(name)
	}
	if !noVersion {
		appendVersion(h, args, "filter")
	}
	md, level := outMode(otype, out)
	w, err := vcf.Create(out, md, level)
	if err != nil {
		return fail("%s: %v\n", out, err)
	}
	w.WriteHeader(h)
	var rec vcf.Record
	for src.next(&rec) {
		pass := true
		var spass []bool
		if filt != nil {
			pass = filt.Test(&rec)
			spass = filt.SmplPass
			if excl != "" {
				pass = !pass
			}
		}
		if soft != "" || setGT != "" || pass {
			rec.Unpack()
			if pass {
				if len(rec.Flt) == 0 {
					rec.Flt = []int{0}
					rec.Repack()
				}
			} else if soft != "" {
				if mode == "+" {
					has := false
					for _, f := range rec.Flt {
						if f == failID {
							has = true
						}
					}
					if !has {
						nf := []int{}
						for _, f := range rec.Flt {
							if f != 0 {
								nf = append(nf, f)
							}
						}
						rec.Flt = append(nf, failID)
					}
				} else {
					rec.Flt = []int{failID}
				}
				rec.Repack()
			}
			if setGT != "" {
				setGenotypes(h, &rec, pass, spass, excl != "", setGT)
			}
			if err := w.Write(&rec); err != nil {
				return 1
			}
		}
	}
	if err := w.Close(); err != nil {
		return 255
	}
	return src.finish(false)
}

// setGenotypes is vcffilter.c set_genotypes.
func setGenotypes(h *vcf.Header, r *vcf.Record, passSite bool, spass []bool, exclude bool, mode string) {
	if h.NSamples() == 0 {
		return
	}
	if spass != nil {
		np := 0
		for _, p := range spass {
			if p {
				np++
			}
		}
		if np == h.NSamples() && !exclude {
			return
		}
		if np == 0 && exclude {
			return
		}
	} else if passSite {
		return
	}
	r.Unpack()
	gt := r.FindFmt(h.ID("GT"))
	if gt == nil {
		return
	}
	var an int64
	hasAN := false
	if f := r.FindInfo(h.ID("AN")); f != nil && f.Len == 1 && f.Type != vcf.BtFloat && f.Type != vcf.BtChar {
		an = vcf.GetInt(f.Type, f.Data, 0)
		hasAN = an != vcf.Int32Missing
	}
	var ac []int64
	hasAC := false
	acf := r.FindInfo(h.ID("AC"))
	if acf != nil && acf.Type != vcf.BtFloat && acf.Type != vcf.BtChar && acf.Len == r.NAllele-1 {
		hasAC = true
		for k := 0; k < acf.Len; k++ {
			ac = append(ac, vcf.GetInt(acf.Type, acf.Data, k))
		}
	}
	vals := make([]int32, r.NSample*gt.N)
	for k := range vals {
		vals[k] = int32(vcf.GetInt(gt.Type, gt.Data, k))
		if gt.Type == vcf.BtInt8 && vals[k] == vcf.Int32Missing {
			vals[k] = -128
		}
	}
	for s := 0; s < r.NSample; s++ {
		if spass != nil {
			p := spass[s]
			if exclude {
				p = !p
			}
			if p {
				continue
			}
		}
		for j := 0; j < gt.N; j++ {
			v := vals[s*gt.N+j]
			if v == vcf.Int32VecEnd {
				break
			}
			if mode == "." {
				if v>>1 != 0 {
					ial := int(v>>1) - 1
					if hasAC && ial > 0 && ial < r.NAllele {
						ac[ial-1]--
					}
					an--
				}
				vals[s*gt.N+j] = 0
			} else {
				ial := int(v>>1) - 1
				if v>>1 == 0 {
					an++
				} else if hasAC && ial > 0 && ial < r.NAllele {
					ac[ial-1]--
				}
				vals[s*gt.N+j] = 2
			}
		}
	}
	gt.Data, gt.Type = encInts(vals)
	if hasAN {
		f := r.FindInfo(h.ID("AN"))
		f.Data, f.Type = encInts([]int32{int32(an)})
		f.Len = 1
	}
	if hasAC {
		a := make([]int32, len(ac))
		for k, v := range ac {
			a[k] = int32(v)
		}
		acf.Data, acf.Type = encInts(a)
		acf.Len = len(a)
	}
	r.Repack()
}
