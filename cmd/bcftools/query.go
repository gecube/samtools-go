package main

import (
	"bufio"
	"fmt"
	"os"
	"sort"
	"strconv"
	"strings"

	"github.com/gecube/samtools-go/internal/hts"
	"github.com/gecube/samtools-go/internal/vcf"
)

var queryOpts = []opt{
	{'f', "format", true, false}, {'H', "print-header", false, false}, {'l', "list-samples", false, false},
	{'i', "include", true, false}, {'e', "exclude", true, false}, {'r', "regions", true, false},
	{'R', "regions-file", true, false}, {'t', "targets", true, false}, {'T', "targets-file", true, false},
	{'s', "samples", true, false}, {'S', "samples-file", true, false}, {'o', "output", true, false},
	{'u', "allow-undef-tags", false, false},
}

// fmtElem is one element of a query format.
type fmtElem struct {
	lit    string
	kind   string // "", CHROM, POS, POS0, END, ID, REF, ALT, QUAL, FILTER, INFO (whole), TAG, SAMPLE, GT, TYPE
	tag    string
	id     int
	isFmt  bool
	idx    int
	inSmpl bool
}

func mainQuery(args []string) int {
	ps, rest, err := getopt(args[1:], queryOpts)
	if err != nil {
		return fail1("query: %v\n", err)
	}
	var format, incl, excl, regions, targets, samples, out string
	var header, list, regFile, tgtFile, smplFile bool
	for _, p := range ps {
		switch p.name {
		case "f":
			format = p.arg
		case "H":
			header = true
		case "l":
			list = true
		case "i":
			incl = p.arg
		case "e":
			excl = p.arg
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
		case "o":
			out = p.arg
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
	var dst *os.File = os.Stdout
	if out != "" {
		if dst, err = os.Create(out); err != nil {
			return fail("%s: %v\n", out, err)
		}
	}
	bw := bufio.NewWriterSize(dst, 1<<16)
	defer bw.Flush()
	if list {
		for _, s := range h.Samples {
			bw.WriteString(s)
			bw.WriteByte('\n')
		}
		return 0
	}
	if format == "" {
		bw.Flush()
		return fail("Error: Missing the --format option\n")
	}
	var imap []int
	for i := range h.Samples {
		imap = append(imap, i)
	}
	if samples != "" {
		lst, err := readList(strings.TrimPrefix(samples, "^"), smplFile)
		if err != nil {
			return fail("Could not read the list\n")
		}
		imap = imap[:0]
		if strings.HasPrefix(samples, "^") {
			ex := map[string]bool{}
			for _, s := range lst {
				ex[s] = true
			}
			for i, s := range h.Samples {
				if !ex[s] {
					imap = append(imap, i)
				}
			}
		} else {
			for _, s := range lst {
				if i := h.SampleIndex(s); i >= 0 {
					imap = append(imap, i)
				}
			}
			sort.Ints(imap)
		}
	}
	elems, err := parseQueryFormat(h, format)
	if err != nil {
		bw.Flush()
		return fail("%v\n", err)
	}
	var filt *vcf.Filter
	if incl != "" || excl != "" {
		e := incl
		if e == "" {
			e = excl
		}
		if filt, err = vcf.NewFilter(h, e); err != nil {
			bw.Flush()
			return fail("%v\n", err)
		}
	}
	if header {
		bw.Write(queryHeader(h, elems, imap))
	}
	undefExit = func(msg string) {
		bw.Flush()
		fmt.Fprintln(os.Stderr, msg)
		os.Exit(255)
	}
	var rec vcf.Record
	// args->files->max_unpack: vcf_parse reads only the columns the format and the filter need (a gVCF block's
	// INFO/END then does not extend it into a region unless END or an INFO tag is printed or tested).
	rec.MaxUnpack = convertMaxUnpack(elems)
	if filt != nil {
		rec.MaxUnpack |= filt.MaxUnpack
	}
	var buf []byte
	for src.next(&rec) {
		var spass []bool
		if filt != nil {
			pass := filt.Test(&rec)
			if incl != "" && !pass || excl != "" && pass {
				continue
			}
			if filt.SmplPass != nil {
				spass = filt.SmplPass
				if excl != "" {
					x := make([]bool, len(spass))
					for i, v := range spass {
						x[i] = !v
					}
					spass = x
				}
			}
		}
		buf = formatQuery(buf[:0], h, &rec, elems, imap, spass)
		bw.Write(buf)
	}
	bw.Flush()
	return src.finish(false)
}

func unescape(s string) string {
	r := strings.NewReplacer(`\t`, "\t", `\n`, "\n", `\\`, `\`)
	return r.Replace(s)
}

func parseQueryFormat(h *vcf.Header, f string) ([]fmtElem, error) {
	var out []fmtElem
	inSmpl := false
	lit := ""
	flush := func() {
		if lit != "" {
			out = append(out, fmtElem{lit: unescape(lit), inSmpl: inSmpl})
			lit = ""
		}
	}
	for i := 0; i < len(f); i++ {
		c := f[i]
		switch {
		case c == '[':
			flush()
			out = append(out, fmtElem{kind: "["})
			inSmpl = true
		case c == ']':
			flush()
			out = append(out, fmtElem{kind: "]"})
			inSmpl = false
		case c == '%':
			flush()
			j := i + 1
			for j < len(f) && (f[j] >= 'a' && f[j] <= 'z' || f[j] >= 'A' && f[j] <= 'Z' || f[j] >= '0' && f[j] <= '9' || f[j] == '_' || f[j] == '/' || f[j] == '.') {
				j++
			}
			name := f[i+1 : j]
			idx := -1
			if j < len(f) && f[j] == '{' {
				k := strings.IndexByte(f[j:], '}')
				if k > 0 {
					idx, _ = strconv.Atoi(f[j+1 : j+k])
					j += k + 1
				}
			}
			e := fmtElem{inSmpl: inSmpl, idx: idx}
			switch name {
			case "CHROM", "POS", "POS0", "END", "END0", "ID", "REF", "ALT", "QUAL", "FILTER", "TYPE", "SAMPLE", "INFO":
				e.kind = name
			case "GT":
				e.kind, e.tag, e.id, e.isFmt = "TAG", "GT", h.ID("GT"), true
				if e.id < 0 || h.IDInfo(e.id, vcf.HlFmt) == 15 {
					e.kind = "UNDEF" // process_gt: an error at the first sample
				}
			default:
				tag := name
				isFmt := inSmpl
				switch {
				case strings.HasPrefix(name, "INFO/"):
					tag, isFmt = name[5:], false
				case strings.HasPrefix(name, "FMT/"):
					tag, isFmt = name[4:], true
				case strings.HasPrefix(name, "FORMAT/"):
					tag, isFmt = name[7:], true
				}
				id := h.ID(tag)
				explicit := strings.Contains(name, "/")
				if isFmt && !explicit && id >= 0 && h.IDInfo(id, vcf.HlFmt) == 15 && h.IDInfo(id, vcf.HlInfo) != 15 {
					isFmt = false // an INFO tag inside [ ] prints the site's value for each sample
				}
				hl := vcf.HlInfo
				if isFmt {
					hl = vcf.HlFmt
				}
				if id < 0 || h.IDInfo(id, hl) == 15 {
					// convert.c checks tags lazily: at the first record (INFO) or the first sample (FORMAT).
					e.kind, e.tag, e.isFmt = "UNDEF", tag, isFmt
					out = append(out, e)
					i = j - 1
					continue
				}
				e.kind, e.tag, e.id, e.isFmt = "TAG", tag, id, isFmt
			}
			out = append(out, e)
			i = j - 1
		case c == '\\' && i+1 < len(f):
			lit += f[i : i+2]
			i++
		default:
			lit += string(c)
		}
	}
	flush()
	return out, nil
}

func queryHeader(h *vcf.Header, elems []fmtElem, imap []int) []byte {
	var b []byte
	b = append(b, '#')
	col := 1
	name := func(e fmtElem) string {
		switch e.kind {
		case "TAG", "UNDEF":
			if e.isFmt {
				return e.tag
			}
			return e.tag
		}
		return e.kind
	}
	i := 0
	for i < len(elems) {
		e := elems[i]
		if e.kind == "[" {
			j := i + 1
			for j < len(elems) && elems[j].kind != "]" {
				j++
			}
			for _, s := range imap {
				for _, x := range elems[i+1 : j] {
					if x.kind == "" {
						b = append(b, x.lit...)
						continue
					}
					b = append(b, fmt.Sprintf("[%d]%s:%s", col, h.Samples[s], name(x))...)
					col++
				}
			}
			i = j + 1
			continue
		}
		if e.kind == "" {
			b = append(b, e.lit...)
		} else {
			b = append(b, fmt.Sprintf("[%d]%s", col, name(e))...)
			col++
		}
		i++
	}
	if len(b) == 0 || b[len(b)-1] != '\n' {
		b = append(b, '\n')
	}
	return b
}

var undefExit func(msg string)

func formatQuery(b []byte, h *vcf.Header, r *vcf.Record, elems []fmtElem, imap []int, spass []bool) []byte {
	for _, e := range elems {
		if e.kind == "UNDEF" && !e.isFmt {
			msg := "Error: no such tag defined in the VCF header: INFO/" + e.tag
			if id := h.ID(e.tag); id >= 0 && h.IDInfo(id, vcf.HlFmt) != 15 {
				msg += ". FORMAT fields must be enclosed in square brackets, e.g. \"[ %" + e.tag + "]\""
			}
			undefExit(msg)
		}
	}
	r.Unpack()
	i := 0
	for i < len(elems) {
		e := elems[i]
		if e.kind == "[" {
			j := i + 1
			for j < len(elems) && elems[j].kind != "]" {
				j++
			}
			for _, s := range imap {
				if spass != nil && s < len(spass) && !spass[s] {
					continue
				}
				for _, x := range elems[i+1 : j] {
					b = fmtElemOut(b, h, r, x, s)
				}
			}
			i = j + 1
			continue
		}
		b = fmtElemOut(b, h, r, e, -1)
		i++
	}
	return b
}

func fmtElemOut(b []byte, h *vcf.Header, r *vcf.Record, e fmtElem, s int) []byte {
	switch e.kind {
	case "":
		return append(b, e.lit...)
	case "UNDEF":
		if e.isFmt && s >= 0 {
			undefExit("Error: no such tag defined in the VCF header: FORMAT/" + e.tag)
		}
		return append(b, '.')
	case "CHROM":
		return append(b, h.Ctgs[r.Rid]...)
	case "POS":
		return strconv.AppendInt(b, r.Pos+1, 10)
	case "POS0":
		return strconv.AppendInt(b, r.Pos, 10)
	case "END":
		return strconv.AppendInt(b, r.Pos+r.Rlen, 10)
	case "END0":
		return strconv.AppendInt(b, r.Pos+r.Rlen-1, 10)
	case "ID":
		return append(b, r.ID...)
	case "REF":
		return append(b, r.Alleles[0]...)
	case "ALT":
		if r.NAllele < 2 {
			return append(b, '.')
		}
		if e.idx >= 0 {
			if e.idx+1 < r.NAllele {
				return append(b, r.Alleles[e.idx+1]...)
			}
			return append(b, '.')
		}
		for k := 1; k < r.NAllele; k++ {
			if k > 1 {
				b = append(b, ',')
			}
			b = append(b, r.Alleles[k]...)
		}
		return b
	case "QUAL":
		if r.Qual == vcf.FloatMissing {
			return append(b, '.')
		}
		return hts.AppendKputd(b, float64(r.QualF()))
	case "FILTER":
		if len(r.Flt) == 0 {
			return append(b, '.')
		}
		for k, f := range r.Flt {
			if k > 0 {
				b = append(b, ';')
			}
			b = append(b, h.IDs[f]...)
		}
		return b
	case "TYPE":
		t := vcf.VariantTypes(r)
		if t == 0 {
			return append(b, "REF"...)
		}
		var names []string
		for _, x := range []struct {
			m int
			n string
		}{{vcf.VarSNP, "SNP"}, {vcf.VarMNP, "MNP"}, {vcf.VarIndel, "INDEL"}, {vcf.VarOther, "OTHER"}, {vcf.VarBND, "BND"}, {vcf.VarOverlap, "OVERLAP"}} {
			if t&x.m != 0 {
				names = append(names, x.n)
			}
		}
		return append(b, strings.Join(names, ",")...)
	case "SAMPLE":
		if s >= 0 {
			return append(b, h.Samples[s]...)
		}
		return b
	case "INFO":
		line, _ := h.FormatLine(nil, r)
		cols := strings.SplitN(string(line), "\t", 9)
		if len(cols) >= 8 {
			return append(b, strings.TrimRight(cols[7], "\n")...)
		}
		return b
	case "TAG":
		if !e.isFmt {
			in := r.FindInfo(e.id)
			if vcf.TypeOf(h.IDInfo(e.id, vcf.HlInfo)) == vcf.HtFlag {
				if in != nil {
					return append(b, '1')
				}
				return append(b, '0')
			}
			if in == nil {
				return append(b, '.')
			}
			if e.idx >= 0 {
				if e.idx < in.Len {
					return vcf.FmtArray(b, 1, in.Type, in.Data[e.idx*sizeOf(in.Type):])
				}
				return append(b, '.')
			}
			return vcf.FmtArray(b, in.Len, in.Type, in.Data)
		}
		f := r.FindFmt(e.id)
		if f == nil || s < 0 {
			return append(b, '.')
		}
		if e.tag == "GT" {
			return vcf.FormatGT(b, nil, f, s)
		}
		sz := f.Size()
		d := f.Data[s*sz : (s+1)*sz]
		if e.idx >= 0 {
			if e.idx < f.N {
				return vcf.FmtArray(b, 1, f.Type, d[e.idx*sizeOf(f.Type):])
			}
			return append(b, '.')
		}
		return vcf.FmtArray(b, f.N, f.Type, d)
	}
	return b
}

func sizeOf(t int) int {
	switch t {
	case vcf.BtInt16:
		return 2
	case vcf.BtInt32, vcf.BtFloat:
		return 4
	case vcf.BtInt64:
		return 8
	}
	return 1
}

// convertMaxUnpack is convert_max_unpack: what the format needs parsed. CHROM, POS, ID, REF, ALT, QUAL, TYPE and
// SAMPLE need nothing beyond the alleles; END reads INFO/END; FILTER the FILTER column; INFO tags INFO; FORMAT tags
// and GT the sample columns.
func convertMaxUnpack(elems []fmtElem) int {
	mu := vcf.UnStr
	for _, e := range elems {
		switch e.kind {
		case "END", "END0", "INFO":
			mu |= vcf.UnInfo
		case "FILTER":
			mu |= vcf.UnFlt
		case "TAG", "UNDEF":
			if e.isFmt {
				mu |= vcf.UnFmt
			} else {
				mu |= vcf.UnInfo
			}
		}
	}
	return mu
}
