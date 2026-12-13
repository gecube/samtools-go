package main

import (
	"encoding/binary"
	"fmt"
	"os"
	"strconv"
	"strings"

	"github.com/gecube/samtools-go/internal/vcf"
)

var viewOpts = []opt{
	{'O', "output-type", true, false}, {'o', "output", true, false}, {'h', "header-only", false, false},
	{'H', "no-header", false, false}, {0, "no-version", false, false}, {'r', "regions", true, false},
	{'R', "regions-file", true, false}, {'t', "targets", true, false}, {'T', "targets-file", true, false},
	{'s', "samples", true, false}, {'S', "samples-file", true, false}, {'G', "drop-genotypes", false, false},
	{'v', "types", true, false}, {'V', "exclude-types", true, false}, {'m', "min-alleles", true, false},
	{'M', "max-alleles", true, false}, {'f', "apply-filters", true, false}, {'a', "trim-alt-alleles", false, false},
	{'i', "include", true, false}, {'e', "exclude", true, false}, {0, "threads", true, false},
	{'l', "compression-level", true, false}, {0, "force-samples", false, false}, {'@', "", true, false},
	{0, "regions-overlap", true, false}, {0, "targets-overlap", true, false},
}

func mainView(args []string) int {
	ps, rest, err := getopt(args[1:], viewOpts)
	if err != nil {
		return fail1("view: %v\n", err)
	}
	var otype, out, regions, targets, samples, types, xtypes, applyF, incl, excl string
	var regFile, tgtFile, smplFile, headerOnly, noHeader, noVersion, dropGT, trim, force bool
	minAl, maxAl := 0, 0
	for _, p := range ps {
		switch p.name {
		case "O":
			otype = p.arg
		case "o":
			out = p.arg
		case "h":
			headerOnly = true
		case "H":
			noHeader = true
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
		case "s":
			samples, smplFile = p.arg, false
		case "S":
			samples, smplFile = p.arg, true
		case "G":
			dropGT = true
		case "v":
			types = p.arg
		case "V":
			xtypes = p.arg
		case "m":
			minAl, _ = strconv.Atoi(p.arg)
		case "M":
			maxAl, _ = strconv.Atoi(p.arg)
		case "f":
			applyF = p.arg
		case "a":
			trim = true
		case "i":
			incl = p.arg
		case "e":
			excl = p.arg
		case "force-samples":
			force = true
		}
	}
	fn := "-"
	if len(rest) > 0 {
		fn = rest[0]
	}
	src, err := openSource(fn, regions, regFile, targets, tgtFile)
	if err != nil {
		return fail("%v\n", err)
	}
	h := src.r.Header
	calcAC := trim || samples != ""
	if calcAC {
		h.Append("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes\">")
		h.Append("##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">")
	}
	if !noVersion {
		appendVersion(h, args, "view")
	}
	var filt *vcf.Filter
	if incl != "" || excl != "" {
		e := incl
		if e == "" {
			e = excl
		}
		if filt, err = vcf.NewFilter(h, e); err != nil {
			return fail("%v\n", err)
		}
	}
	outH := h
	var imap []int
	subset := false
	if samples != "" {
		list, err := readList(strings.TrimPrefix(samples, "^"), smplFile)
		if err != nil {
			return fail("Could not read the list: \"%s\"\n", strings.TrimPrefix(samples, "^"))
		}
		var keep []string
		if strings.HasPrefix(samples, "^") {
			ex := map[string]bool{}
			for _, s := range list {
				if h.SampleIndex(s) < 0 && !force {
					return fail("Error: exclude called for sample that does not exist in header: \"%s\". Use \"--force-samples\" to ignore this error.\n", s)
				}
				ex[s] = true
			}
			for _, s := range h.Samples {
				if !ex[s] {
					keep = append(keep, s)
				}
			}
		} else {
			for _, s := range list {
				if h.SampleIndex(s) < 0 {
					if force {
						fmt.Fprintf(os.Stderr, "Warn: subset called for sample that does not exist in header: \"%s\"... skipping\n", s)
						continue
					}
					return fail("Error: subset called for sample that does not exist in header: \"%s\". Use \"--force-samples\" to ignore this error.\n", s)
				}
				keep = append(keep, s)
			}
		}
		if len(keep) > 0 {
			outH, imap = subsetHeader(h, keep)
			subset = true
		} else {
			fmt.Fprintf(os.Stderr, "Warn: subsetting has removed all samples\n")
			dropGT = true
		}
	}
	if dropGT {
		outH = h.RemoveSamples()
		removeFmtLines(outH)
	}
	var inc, exc vtype
	if types != "" {
		inc = parseVtypes(types)
	}
	if xtypes != "" {
		exc = parseVtypes(xtypes)
	}
	mode, level := outMode(otype, out)
	w, err := vcf.Create(out, mode, level)
	if err != nil {
		return fail("%s: %v\n", out, err)
	}
	if !noHeader {
		w.WriteHeader(outH)
	} else {
		w.SetHeader(outH)
	}
	if headerOnly {
		w.Close()
		return 0
	}
	var fltSet map[int]bool
	fltDot := false
	if applyF != "" {
		fltSet = map[int]bool{}
		for _, f := range strings.Split(applyF, ",") {
			if f == "." {
				fltDot = true
				continue
			}
			id := h.ID(f)
			if id < 0 {
				fmt.Fprintf(os.Stderr, "The filter \"%s\" not present in the VCF header\n", f)
				continue
			}
			fltSet[id] = true
		}
	}
	var rec vcf.Record
	for src.next(&rec) {
		if minAl > 0 && rec.NAllele < minAl || maxAl > 0 && rec.NAllele > maxAl {
			continue
		}
		if fltSet != nil {
			rec.Unpack()
			ok := len(rec.Flt) == 0 && fltDot
			for _, f := range rec.Flt {
				if fltSet[f] {
					ok = true
				}
			}
			if !ok {
				continue
			}
		}
		if (inc.mask != 0 || inc.ref) && !hasVtype(&rec, inc) {
			continue
		}
		if (exc.mask != 0 || exc.ref) && hasVtype(&rec, exc) {
			continue
		}
		if filt != nil {
			pass := filt.Test(&rec)
			if incl != "" && !pass || excl != "" && pass {
				continue
			}
		}
		var ac []int64
		updateAC := calcAC
		if calcAC {
			ac = calcACs(h, &rec, true, true)
		}
		if (subset || dropGT) && rec.Errcode != 0 { // the subset header cannot hold what the reader added
			return fail("Undefined tags in the header, cannot proceed in the sample subset mode.\n")
		}
		if subset {
			subsetFmt(&rec, imap)
			if calcAC && rec.FindFmt(h.ID("GT")) == nil {
				updateAC = false
			}
			if updateAC {
				ac = calcACs(outH, &rec, false, true)
			}
		}
		if updateAC {
			var an int64
			for _, v := range ac {
				an += v
			}
			a := make([]int32, 0, len(ac))
			for _, v := range ac[1:] {
				a = append(a, int32(v))
			}
			updateInfoInt(outH, &rec, "AC", a)
			updateInfoInt(outH, &rec, "AN", []int32{int32(an)})
		}
		if trim {
			if err := trimAlleles(outH, &rec); err != nil {
				w.Close()
				return fail("Error: Could not trim alleles at %s:%d\n", outH.Ctgs[rec.Rid], rec.Pos+1)
			}
		}
		if dropGT {
			subsetFmt(&rec, nil)
		}
		if err := w.Write(&rec); err != nil {
			// error() exits without closing the output: what htslib still buffers is lost.
			fmt.Fprintf(os.Stderr, "[main_vcfview] Error: cannot write to (null)\n")
			return 255
		}
	}
	cerr := w.Close()
	if c := src.finish(true); c != 0 {
		return c
	}
	if cerr != nil {
		return 255
	}
	return 0
}

func subsetHeader(h *vcf.Header, keep []string) (*vcf.Header, []int) {
	n, _ := h.Subset(nil)
	var imap []int
	for _, s := range keep {
		n.AddSample(s)
		imap = append(imap, h.SampleIndex(s))
	}
	return n, imap
}

func removeFmtLines(h *vcf.Header) {
	var keep []*vcf.Hrec
	for _, r := range h.Hrecs {
		if r.Type == vcf.HlFmt {
			continue
		}
		keep = append(keep, r)
	}
	h.Hrecs = keep
}

type vtype struct {
	mask int
	ref  bool
}

func parseVtypes(s string) vtype {
	var v vtype
	for _, t := range strings.Split(s, ",") {
		switch t {
		case "snps", "snp":
			v.mask |= vcf.VarSNP
		case "mnps", "mnp":
			v.mask |= vcf.VarMNP
		case "indels", "indel":
			v.mask |= vcf.VarIndel
		case "other":
			v.mask |= vcf.VarOther
		case "bnd":
			v.mask |= vcf.VarBND
		case "ref":
			v.ref = true
		case "overlap":
			v.mask |= vcf.VarOverlap
		default:
			fmt.Fprintf(os.Stderr, "[E::%s] unknown type. Accepted types are snps, indels, mnps, ref, bnd, other, overlap\n", t)
			os.Exit(1)
		}
	}
	return v
}

// hasVtype is has_vtype: VCF_REF matches exactly; other types overlap.
func hasVtype(r *vcf.Record, v vtype) bool {
	t := vcf.VariantTypes(r)
	if v.ref && t == 0 {
		return true
	}
	return v.mask != 0 && t&v.mask != 0
}

// trimAlleles is bcf_trim_alleles: remove ALT alleles no GT uses.
func trimAlleles(h *vcf.Header, r *vcf.Record) error {
	r.Unpack()
	gtID := h.ID("GT")
	gt := r.FindFmt(gtID)
	if gt == nil {
		return nil
	}
	ac := make([]int, r.NAllele)
	for s := 0; s < r.NSample; s++ {
		for k := 0; k < gt.N; k++ {
			v := vcf.GetInt(gt.Type, gt.Data, s*gt.N+k)
			if v == vcf.Int32VecEnd {
				break
			}
			if v == vcf.Int32Missing {
				v = rawMiss(gt.Type)
			}
			if v>>1 == 0 {
				continue
			}
			if int(v>>1)-1 >= r.NAllele {
				return fmt.Errorf("out of bounds")
			}
			if int(v>>1)-1 >= 0 {
				ac[int(v>>1)-1]++
			}
		}
	}
	rm := make([]bool, r.NAllele)
	n := 0
	for i := 1; i < r.NAllele; i++ {
		if ac[i] == 0 {
			rm[i] = true
			n++
		}
	}
	if n == 0 {
		return nil
	}
	return removeAlleles(h, r, rm)
}

func rawMiss(t int) int64 {
	switch t {
	case vcf.BtInt8:
		return -128
	case vcf.BtInt16:
		return -32768
	}
	return vcf.Int32Missing
}

// removeAlleles is bcf_remove_allele_set for INFO/FORMAT Number=A/R/G and GT.
func removeAlleles(h *vcf.Header, r *vcf.Record, rm []bool) error {
	nR := r.NAllele
	mp := make([]int, nR)
	var al []string
	j := 0
	for i := 0; i < nR; i++ {
		if rm[i] {
			mp[i] = -1
			continue
		}
		mp[i] = j
		j++
		al = append(al, r.Alleles[i])
	}
	nRn := len(al)
	nG := nR * (nR + 1) / 2
	keepIdx := func(vl int) []int { // indexes of values kept for A/R/G (diploid)
		var k []int
		switch vl {
		case vcf.VlA:
			for i := 1; i < nR; i++ {
				if !rm[i] {
					k = append(k, i-1)
				}
			}
		case vcf.VlR:
			for i := 0; i < nR; i++ {
				if !rm[i] {
					k = append(k, i)
				}
			}
		case vcf.VlG:
			n := 0
			for a := 0; a < nR; a++ {
				for b := 0; b <= a; b++ {
					if !rm[a] && !rm[b] {
						k = append(k, n)
					}
					n++
				}
			}
		}
		return k
	}
	r.Alleles = al
	dropInfo := map[int]bool{}
	for i := range r.Info {
		f := &r.Info[i]
		info := h.IDInfo(f.Key, vcf.HlInfo)
		vl := vcf.LengthOf(info)
		if vl != vcf.VlA && vl != vcf.VlR && vl != vcf.VlG {
			continue
		}
		t := vcf.TypeOf(info)
		if t == vcf.HtFlag {
			continue
		}
		if f.Type == vcf.BtChar {
			s := string(vcf.FmtArray(nil, f.Len, f.Type, f.Data))
			parts := strings.Split(s, ",")
			if len(parts) == 1 && s == "." {
				continue
			}
			var keep []string
			for _, k := range keepIdx(vl) {
				if k < len(parts) {
					keep = append(keep, parts[k])
				}
			}
			ns := strings.Join(keep, ",")
			f.Type, f.Len, f.Data = vcf.BtChar, len(ns), []byte(ns)
			if len(ns) == 0 {
				dropInfo[i] = true
			}
			continue
		}
		if f.Len == 1 {
			v := vcf.GetInt(f.Type, f.Data, 0)
			if f.Type == vcf.BtFloat && uint32(v) == vcf.FloatMissing || f.Type != vcf.BtFloat && v == vcf.Int32Missing {
				continue
			}
		}
		exp := map[int]int{vcf.VlA: nR - 1, vcf.VlR: nR, vcf.VlG: nG}[vl]
		if f.Len != exp {
			return fmt.Errorf("bad length")
		}
		f.Data, f.Type, f.Len = pickVals(f.Type, f.Data, keepIdx(vl), 1)
		if f.Len == 0 {
			dropInfo[i] = true
		}
	}
	// A tag left with no values is removed (bcf_update_info/format with n=0).
	keptInfo := r.Info[:0]
	for i, f := range r.Info {
		if dropInfo[i] {
			continue
		}
		keptInfo = append(keptInfo, f)
	}
	r.Info = keptInfo
	dropFmt := map[int]bool{}
	for i := range r.Fmt {
		f := &r.Fmt[i]
		info := h.IDInfo(f.ID, vcf.HlFmt)
		if f.N == 0 || f.Type == vcf.BtNull {
			continue
		}
		if h.IDs[f.ID] == "GT" {
			// renumber alleles
			d := make([]int32, r.NSample*f.N)
			for k := range d {
				v := vcf.GetInt(f.Type, f.Data, k)
				if v == vcf.Int32VecEnd || v == vcf.Int32Missing {
					d[k] = int32(v)
					continue
				}
				if v>>1 == 0 {
					d[k] = int32(v)
					continue
				}
				a := int(v>>1) - 1
				na := mp[a]
				d[k] = int32((na+1)<<1 | int(v&1))
			}
			f.Data, f.Type = encInts(d)
			continue
		}
		vl := vcf.LengthOf(info)
		if vl != vcf.VlA && vl != vcf.VlR && vl != vcf.VlG {
			continue
		}
		if vcf.TypeOf(info) == vcf.HtStr {
			// comma-separated values per sample
			sz := f.Size()
			var per [][]byte
			w := 0
			for smp := 0; smp < r.NSample; smp++ {
				d := f.Data[smp*sz : (smp+1)*sz]
				str := string(vcf.FmtArray(nil, f.N, f.Type, d))
				if f.N == 0 {
					str = ""
				}
				parts := strings.Split(str, ",")
				var keep []int
				if vl == vcf.VlG && len(parts) == nR && nR != nG {
					keep = keepIdx(vcf.VlR)
				} else {
					keep = keepIdx(vl)
				}
				var kept []string
				for _, k := range keep {
					if k < len(parts) {
						kept = append(kept, parts[k])
					}
				}
				if len(parts) == 1 && parts[0] == "." {
					kept = []string{"."}
				}
				ns := []byte(strings.Join(kept, ","))
				per = append(per, ns)
				if len(ns) > w {
					w = len(ns)
				}
			}
			var all []byte
			for _, ns := range per {
				all = append(all, ns...)
				for k := len(ns); k < w; k++ {
					all = append(all, 0)
				}
			}
			f.Data, f.N = all, w
			continue
		}
		if exp := map[int]int{vcf.VlA: nR - 1, vcf.VlR: nR, vcf.VlG: nG}[vl]; f.N == 1 && f.N != exp && !(vl == vcf.VlG && nR == 1) {
			// one value per sample where several are expected: a missing value, left as it is
			continue
		}
		if len(keepIdx(vl)) == 0 {
			dropFmt[i] = true // no values left: the tag goes (bcf_update_format with n=0)
			continue
		}
		sz := f.Size()
		el := sizeOf(f.Type)
		// Per sample: the values up to the vector end; Number=G by ploidy (nR values: haploid).
		var per [][]byte
		newN := 0
		for smp := 0; smp < r.NSample; smp++ {
			d := f.Data[smp*sz : (smp+1)*sz]
			cnt := 0
			for cnt < f.N && !isVecEnd(f.Type, d[cnt*el:]) {
				cnt++
			}
			var keep []int
			switch {
			case vl == vcf.VlG && cnt == nR && nR != nG:
				keep = keepIdx(vcf.VlR)
			case cnt == 1 && isMissingVal(f.Type, d):
				keep = []int{0}
			default:
				keep = keepIdx(vl)
			}
			var nd []byte
			for _, k := range keep {
				if k < cnt {
					nd = append(nd, d[k*el:(k+1)*el]...)
				}
			}
			per = append(per, nd)
			if len(nd)/el > newN {
				newN = len(nd) / el
			}
		}
		var all []byte
		for _, nd := range per {
			all = append(all, nd...)
			for k := len(nd) / el; k < newN; k++ {
				all = append(all, vecEndBytes(f.Type)...)
			}
		}
		f.Data, f.N = all, newN
		if f.Type != vcf.BtFloat {
			n := r.NSample * newN
			vals := make([]int32, n)
			for k := 0; k < n; k++ {
				vals[k] = int32(vcf.GetInt(f.Type, f.Data, k))
			}
			f.Data, f.Type = encInts(vals)
		}
	}
	_ = nRn
	keptFmt := r.Fmt[:0]
	for i, f := range r.Fmt {
		if dropFmt[i] {
			continue
		}
		keptFmt = append(keptFmt, f)
	}
	r.Fmt = keptFmt
	r.Repack()
	return nil
}

// pickVals keeps values at the given indexes (a vector end stops early).
func pickVals(t int, d []byte, keep []int, _ int) ([]byte, int, int) {
	var out []byte
	sh := map[int]int{vcf.BtInt8: 1, vcf.BtInt16: 2, vcf.BtInt32: 4, vcf.BtFloat: 4}[t]
	n := len(d) / sh
	for _, k := range keep {
		if k < n {
			out = append(out, d[k*sh:(k+1)*sh]...)
		}
	}
	return out, t, len(out) / sh
}

// encInts re-types an int32 array as bcf_enc_vint would (smallest type).
func encInts(a []int32) ([]byte, int) {
	max, min := int32(-1<<31), int32(1<<31-1)
	for _, v := range a {
		if max < v {
			max = v
		}
		if min > v && v > -1<<31+1 {
			min = v
		}
	}
	var out []byte
	switch {
	case max <= 127 && min >= -120:
		for _, v := range a {
			switch v {
			case vcf.Int32VecEnd:
				out = append(out, 0x81)
			case vcf.Int32Missing:
				out = append(out, 0x80)
			default:
				out = append(out, byte(int8(v)))
			}
		}
		return out, vcf.BtInt8
	case max <= 32767 && min >= -32760:
		for _, v := range a {
			x := int16(v)
			switch v {
			case vcf.Int32VecEnd:
				x = -32767
			case vcf.Int32Missing:
				x = -32768
			}
			out = binary.LittleEndian.AppendUint16(out, uint16(x))
		}
		return out, vcf.BtInt16
	}
	for _, v := range a {
		out = binary.LittleEndian.AppendUint32(out, uint32(v))
	}
	return out, vcf.BtInt32
}

// calcACs is bcf_calc_ac: from INFO AC/AN when asked and present, else from GT.
func calcACs(h *vcf.Header, r *vcf.Record, useInfo, useFmt bool) []int64 {
	r.Unpack()
	ac := make([]int64, r.NAllele)
	if useInfo {
		anID, acID := h.ID("AN"), h.ID("AC")
		an := int64(-1)
		var acf *vcf.InfoField
		if anID >= 0 && acID >= 0 {
			for i := range r.Info {
				z := &r.Info[i]
				if z.Key == anID {
					an = 0
					if z.Len == 1 {
						an = vcf.GetInt(z.Type, z.Data, 0)
						if z.Type == vcf.BtInt8 && an == vcf.Int32Missing {
							an = -128
						}
					}
				} else if z.Key == acID {
					acf = z
				}
			}
		}
		if an >= 0 && acf != nil {
			if acf.Len != r.NAllele-1 {
				return ac
			}
			var nac int64
			for i := 0; i < acf.Len; i++ {
				v := vcf.GetInt(acf.Type, acf.Data, i)
				if v == vcf.Int32Missing {
					v = rawMiss(acf.Type) // bcf_calc_ac reads the raw typed value
				}
				ac[i+1] = v
				nac += v
			}
			if an < nac {
				fmt.Fprintf(os.Stderr, "[E::bcf_calc_ac] Incorrect AN/AC counts at %s:%d\n", h.Ctgs[r.Rid], r.Pos+1)
				os.Exit(1)
			}
			ac[0] = an - nac
			return ac
		}
	}
	if useFmt {
		gtID := h.ID("GT")
		if gtID < 0 {
			return ac
		}
		gt := r.FindFmt(gtID)
		if gt == nil {
			return ac
		}
		for s := 0; s < r.NSample; s++ {
			for k := 0; k < gt.N; k++ {
				v := vcf.GetInt(gt.Type, gt.Data, s*gt.N+k)
				if v == vcf.Int32VecEnd {
					break
				}
				if v == vcf.Int32Missing {
					v = rawMiss(gt.Type)
				}
				if v>>1 == 0 {
					continue
				}
				if uint32(v)>>1 > uint32(r.NAllele) {
					fmt.Fprintf(os.Stderr, "[E::bcf_calc_ac] Incorrect allele (\"%d\") in %s at %s:%d\n", (v>>1)-1, "?", h.Ctgs[r.Rid], r.Pos+1)
					os.Exit(1)
				}
				if v>>1 >= 1 {
					ac[(v>>1)-1]++
				}
			}
		}
	}
	return ac
}

// updateInfoInt is bcf_update_info_int32: replace in place, append, or remove (no values).
func updateInfoInt(h *vcf.Header, r *vcf.Record, tag string, vals []int32) {
	id := h.ID(tag)
	if id < 0 {
		return
	}
	r.Unpack()
	idx := -1
	for i := range r.Info {
		if r.Info[i].Key == id {
			idx = i
		}
	}
	if len(vals) == 0 {
		if idx >= 0 {
			r.Info = append(r.Info[:idx], r.Info[idx+1:]...)
			r.Repack()
		}
		return
	}
	d, t := encInts(vals)
	f := vcf.InfoField{Key: id, Type: t, Len: len(vals), Data: d}
	if idx >= 0 {
		r.Info[idx] = f
	} else {
		r.Info = append(r.Info, f)
	}
	r.Repack()
}

func isVecEnd(t int, d []byte) bool {
	switch t {
	case vcf.BtFloat:
		return vcf.GetFloatBits(d, 0) == vcf.FloatVecEnd
	case vcf.BtChar:
		return d[0] == 0
	}
	return vcf.GetInt(t, d, 0) == vcf.Int32VecEnd
}

func isMissingVal(t int, d []byte) bool {
	if t == vcf.BtFloat {
		return vcf.GetFloatBits(d, 0) == vcf.FloatMissing
	}
	return vcf.GetInt(t, d, 0) == vcf.Int32Missing
}

func vecEndBytes(t int) []byte {
	switch t {
	case vcf.BtInt8:
		return []byte{0x81}
	case vcf.BtInt16:
		return []byte{0x01, 0x80}
	case vcf.BtInt32:
		return []byte{0x01, 0x00, 0x00, 0x80}
	case vcf.BtFloat:
		return []byte{0x02, 0x00, 0x80, 0x7f}
	}
	return []byte{0}
}
