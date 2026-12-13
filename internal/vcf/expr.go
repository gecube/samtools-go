package vcf

import (
	"fmt"
	"math"
	"os"
	"strconv"
	"strings"
)

// Filter is a compiled bcftools -i/-e expression (a subset of filter.c):
// columns (CHROM POS ID REF ALT QUAL FILTER), INFO/FORMAT tags, TYPE, GT,
// N_ALT, N_SAMPLES; numbers and quoted strings; == = != < <= > >= ~ !~;
// + - * /; & && | ||; parentheses. String comparisons ignore case.
type Filter struct {
	h    *Header
	root node
	// per-sample result of the last Test (nil when the expression has no FORMAT terms)
	SmplPass []bool
	// MaxUnpack is filter_max_unpack: what the expression needs parsed (UnStr | UnFlt | UnInfo | UnFmt).
	MaxUnpack int
}

type node interface{}

type binop struct {
	op   string
	a, b node
}

type field struct {
	kind  string // "INFO", "FMT", "QUAL", "POS", "ID", "REF", "ALT", "CHROM", "FILTER", "TYPE", "GT", "N_ALT", "N_SAMPLES"
	id    int
	tag   string
	isStr bool
	idx   int // vector subscript, -1 = any
}

type constant struct {
	num   float64
	str   string
	isStr bool
	miss  bool
}

// value is an evaluated operand.
type value struct {
	isStr  bool
	smpl   bool
	nums   []float64   // site values
	strs   []string    // site strings
	snums  [][]float64 // per-sample values
	sstrs  [][]string
	isBool bool
	pass   bool
	spass  []bool
	gt     bool // GT strings (per-sample) for GT="het" etc.
	typ    int  // TYPE bitmask (field TYPE)
	isType bool
	flt    bool // FILTER column
	fltIDs []string
}

func NewFilter(h *Header, expr string) (*Filter, error) {
	p := &parser{s: expr, h: h, mu: UnStr}
	p.lex()
	n, err := p.parseOr()
	if err != nil {
		return nil, err
	}
	if p.pos < len(p.toks) {
		return nil, fmt.Errorf("Could not parse the expression: %s", expr)
	}
	return &Filter{h: h, root: n, MaxUnpack: p.mu}, nil
}

type tok struct {
	t, v string // t: "num", "str", "id", "op", "(", ")"
}

type parser struct {
	s    string
	h    *Header
	toks []tok
	pos  int
	mu   int // filter->max_unpack
}

func (p *parser) lex() {
	s := p.s
	i := 0
	for i < len(s) {
		c := s[i]
		switch {
		case c == ' ' || c == '\t':
			i++
		case c == '(' || c == ')':
			p.toks = append(p.toks, tok{string(c), string(c)})
			i++
		case c == '"' || c == '\'':
			j := i + 1
			for j < len(s) && s[j] != c {
				j++
			}
			p.toks = append(p.toks, tok{"str", s[i+1 : min(j, len(s))]})
			i = j + 1
		case strings.ContainsRune("=!<>~&|+-*/", rune(c)):
			for _, op := range []string{"&&", "||", "==", "!=", "<=", ">=", "!~", "=", "<", ">", "~", "&", "|", "+", "-", "*", "/", "!"} {
				if strings.HasPrefix(s[i:], op) {
					p.toks = append(p.toks, tok{"op", op})
					i += len(op)
					break
				}
			}
		case c >= '0' && c <= '9' || c == '.' && i+1 < len(s) && s[i+1] >= '0' && s[i+1] <= '9':
			j := i
			for j < len(s) && (s[j] >= '0' && s[j] <= '9' || s[j] == '.' || s[j] == 'e' || s[j] == 'E' ||
				(s[j] == '-' || s[j] == '+') && j > i && (s[j-1] == 'e' || s[j-1] == 'E')) {
				j++
			}
			p.toks = append(p.toks, tok{"num", s[i:j]})
			i = j
		default:
			j := i
			for j < len(s) && !strings.ContainsRune(" \t()=!<>~&|+*\"'", rune(s[j])) {
				if s[j] == '-' && !strings.Contains(s[i:j], "[") {
					break
				}
				if s[j] == '/' && !(strings.EqualFold(s[i:j], "INFO") || strings.EqualFold(s[i:j], "FMT") || strings.EqualFold(s[i:j], "FORMAT")) {
					break
				}
				j++
			}
			if j == i {
				j = i + 1
			}
			p.toks = append(p.toks, tok{"id", s[i:j]})
			i = j
		}
	}
}

func (p *parser) peek() *tok {
	if p.pos < len(p.toks) {
		return &p.toks[p.pos]
	}
	return nil
}

func (p *parser) parseBin(ops []string, next func() (node, error)) (node, error) {
	a, err := next()
	if err != nil {
		return nil, err
	}
	for {
		t := p.peek()
		if t == nil || t.t != "op" || !contains(ops, t.v) {
			return a, nil
		}
		p.pos++
		b, err := next()
		if err != nil {
			return nil, err
		}
		a = &binop{op: t.v, a: a, b: b}
	}
}

func contains(l []string, s string) bool {
	for _, x := range l {
		if x == s {
			return true
		}
	}
	return false
}

func (p *parser) parseOr() (node, error)  { return p.parseBin([]string{"||", "|"}, p.parseAnd) }
func (p *parser) parseAnd() (node, error) { return p.parseBin([]string{"&&", "&"}, p.parseCmp) }
func (p *parser) parseCmp() (node, error) {
	return p.parseBin([]string{"==", "=", "!=", "<", "<=", ">", ">=", "~", "!~"}, p.parseAdd)
}
func (p *parser) parseAdd() (node, error) { return p.parseBin([]string{"+", "-"}, p.parseMul) }
func (p *parser) parseMul() (node, error) { return p.parseBin([]string{"*", "/"}, p.parseUnary) }

func (p *parser) parseUnary() (node, error) {
	t := p.peek()
	if t == nil {
		return nil, fmt.Errorf("Could not parse the expression: %s", p.s)
	}
	if t.t == "op" && t.v == "-" {
		p.pos++
		a, err := p.parseUnary()
		if err != nil {
			return nil, err
		}
		return &binop{op: "neg", a: a}, nil
	}
	if t.t == "(" {
		p.pos++
		n, err := p.parseOr()
		if err != nil {
			return nil, err
		}
		if q := p.peek(); q == nil || q.t != ")" {
			return nil, fmt.Errorf("Could not parse the expression: %s", p.s)
		}
		p.pos++
		return n, nil
	}
	p.pos++
	switch t.t {
	case "num":
		v, err := strconv.ParseFloat(t.v, 64)
		if err != nil {
			return nil, fmt.Errorf("Could not parse the expression: %s", p.s)
		}
		return &constant{num: v}, nil
	case "str":
		return &constant{str: t.v, isStr: true, miss: t.v == "."}, nil
	case "id":
		return p.field(t.v)
	}
	return nil, fmt.Errorf("Could not parse the expression: %s", p.s)
}

func (p *parser) field(name string) (node, error) {
	f := &field{idx: -1}
	base := name
	if i := strings.IndexByte(name, '['); i >= 0 && strings.HasSuffix(name, "]") {
		sub := name[i+1 : len(name)-1]
		base = name[:i]
		if sub != "*" && sub != "" {
			n, err := strconv.Atoi(sub)
			if err != nil {
				return nil, fmt.Errorf("Could not parse the expression: %s", p.s)
			}
			f.idx = n
		}
	}
	up := strings.ToUpper(base)
	switch up {
	case "QUAL", "POS", "N_ALT", "N_SAMPLES":
		f.kind = up
		return f, nil
	case "ID", "REF", "ALT", "CHROM", "FILTER", "%FILTER":
		f.kind = strings.TrimPrefix(up, "%")
		f.isStr = true
		if f.kind == "FILTER" {
			p.mu |= UnFlt
		}
		return f, nil
	case "TYPE", "%TYPE":
		f.kind = "TYPE"
		return f, nil
	case "GT", "FMT/GT", "FORMAT/GT":
		f.kind = "GT"
		f.id = p.h.ID("GT")
		if f.id < 0 || p.h.IDInfo(f.id, HlFmt) == infoUndef {
			return nil, fmt.Errorf("[filter.c:%d %s] Error: the tag \"FORMAT/GT\" is not defined in the VCF header", 2879, "filters_init1")
		}
		p.mu |= UnFmt
		return f, nil
	}
	tag := base
	kind := ""
	switch {
	case strings.HasPrefix(up, "INFO/"):
		tag, kind = base[5:], "INFO"
	case strings.HasPrefix(up, "FMT/"):
		tag, kind = base[4:], "FMT"
	case strings.HasPrefix(up, "FORMAT/"):
		tag, kind = base[7:], "FMT"
	}
	id := p.h.ID(tag)
	if kind == "" {
		if id >= 0 && p.h.IDInfo(id, HlInfo) != infoUndef {
			kind = "INFO"
		} else if id >= 0 && p.h.IDInfo(id, HlFmt) != infoUndef {
			kind = "FMT"
		}
	}
	hl := HlInfo
	if kind == "FMT" {
		hl = HlFmt
	}
	if (kind == "" || id < 0 || p.h.IDInfo(id, hl) == infoUndef) && (up == "AF" || up == "AC" || up == "AN" || up == "MAF" || up == "MAC") {
		f.kind = "CALC_" + up
		if up == "AC" || up == "AN" {
			p.mu |= UnFmt
		} else {
			p.mu |= maxAcAnUnpack(p.h)
		}
		return f, nil
	}
	if kind == "" || id < 0 || p.h.IDInfo(id, hl) == infoUndef {
		return nil, fmt.Errorf("No such tag in the header: %s", tag)
	}
	f.kind, f.id, f.tag = kind, id, tag
	if kind == "FMT" {
		p.mu |= UnFmt
	} else {
		p.mu |= UnInfo
	}
	t := TypeOf(p.h.IDInfo(id, hl))
	f.isStr = t == HtStr
	if t == HtFlag {
		f.kind = "FLAG"
	}
	return f, nil
}

// Test evaluates the expression on r: whether the site passes, and SmplPass.
func (fl *Filter) Test(r *Record) bool {
	r.Unpack()
	v := fl.eval(fl.root, r)
	fl.SmplPass = nil
	if v.spass != nil {
		fl.SmplPass = v.spass
	}
	if v.isBool {
		return v.pass
	}
	// A bare value: true when any value is non-zero/non-missing.
	for _, x := range v.nums {
		if !math.IsNaN(x) && x != 0 {
			return true
		}
	}
	return false
}

func nan() float64 { return math.NaN() }

func (fl *Filter) eval(n node, r *Record) value {
	switch x := n.(type) {
	case *constant:
		if x.isStr {
			return value{isStr: true, strs: []string{x.str}}
		}
		return value{nums: []float64{x.num}}
	case *field:
		return fl.fieldValue(x, r)
	case *binop:
		if x.op == "neg" {
			a := fl.eval(x.a, r)
			for i := range a.nums {
				a.nums[i] = -a.nums[i]
			}
			for _, s := range a.snums {
				for i := range s {
					s[i] = -s[i]
				}
			}
			return a
		}
		a := fl.eval(x.a, r)
		b := fl.eval(x.b, r)
		switch x.op {
		case "&&", "&", "||", "|":
			return logic(x.op, a, b, r.NSample)
		case "+", "-", "*", "/":
			return arith(x.op, a, b)
		default:
			return fl.compare(x.op, a, b, r)
		}
	}
	return value{}
}

func boolOf(v value) bool {
	if v.isBool {
		return v.pass
	}
	for _, x := range v.nums {
		if !math.IsNaN(x) && x != 0 {
			return true
		}
	}
	return false
}

func logic(op string, a, b value, ns int) value {
	pa, pb := boolOf(a), boolOf(b)
	out := value{isBool: true}
	and := op == "&&" || op == "&"
	if and {
		out.pass = pa && pb
	} else {
		out.pass = pa || pb
	}
	if a.spass != nil || b.spass != nil {
		sa, sb := a.spass, b.spass
		mk := func(p bool) []bool {
			s := make([]bool, ns)
			for i := range s {
				s[i] = p
			}
			return s
		}
		if sa == nil {
			sa = mk(pa)
		}
		if sb == nil {
			sb = mk(pb)
		}
		sp := make([]bool, ns)
		any := false
		for i := 0; i < ns && i < len(sa) && i < len(sb); i++ {
			if and {
				sp[i] = sa[i] && sb[i]
			} else {
				sp[i] = sa[i] || sb[i]
			}
			any = any || sp[i]
		}
		out.spass = sp
		// "&" and "|" act within samples: the site passes when some sample does.
		if op == "&" || op == "|" {
			if a.spass != nil && b.spass != nil {
				out.pass = any
			}
		}
	}
	return out
}

func arith(op string, a, b value) value {
	f := func(x, y float64) float64 {
		switch op {
		case "+":
			return x + y
		case "-":
			return x - y
		case "*":
			return x * y
		}
		return x / y
	}
	if a.smpl || b.smpl {
		ns := max(len(a.snums), len(b.snums))
		out := value{smpl: true, snums: make([][]float64, ns)}
		for i := 0; i < ns; i++ {
			x := pick(a, i)
			y := pick(b, i)
			out.snums[i] = []float64{f(first(x), first(y))}
		}
		return out
	}
	return value{nums: []float64{f(first(a.nums), first(b.nums))}}
}

func pick(v value, i int) []float64 {
	if v.smpl {
		if i < len(v.snums) {
			return v.snums[i]
		}
		return nil
	}
	return v.nums
}

func first(x []float64) float64 {
	if len(x) == 0 {
		return nan()
	}
	return x[0]
}

func cmpNum(op string, x, y float64) bool {
	if math.IsNaN(x) || math.IsNaN(y) {
		return false
	}
	switch op {
	case "==", "=":
		return x == y
	case "!=":
		return x != y
	case "<":
		return x < y
	case "<=":
		return x <= y
	case ">":
		return x > y
	case ">=":
		return x >= y
	}
	return false
}

func (fl *Filter) compare(op string, a, b value, r *Record) value {
	// Put the field on the left.
	if !a.smpl && !a.isType && !a.gt && !a.flt && (b.smpl || b.isType || b.gt || b.flt) {
		a, b = b, a
		switch op {
		case "<":
			op = ">"
		case ">":
			op = "<"
		case "<=":
			op = ">="
		case ">=":
			op = "<="
		}
	}
	out := value{isBool: true}
	switch {
	case a.isType:
		t := typeBits(b)
		switch op {
		case "=", "==":
			out.pass = a.typ == t
		case "!=":
			out.pass = a.typ != t
		case "~":
			out.pass = a.typ&t != 0
		case "!~":
			out.pass = a.typ&t == 0
		}
		return out
	case a.flt:
		want := strings.Split(first2(b.strs), ";")
		has := map[string]bool{}
		for _, f := range a.fltIDs {
			has[strings.ToLower(f)] = true
		}
		all := true
		for _, w := range want {
			if !has[strings.ToLower(w)] {
				all = false
			}
		}
		exact := all && len(want) == len(a.fltIDs)
		if first2(b.strs) == "." {
			exact = len(a.fltIDs) == 0
			all = exact
		}
		switch op {
		case "=", "==":
			out.pass = exact
		case "!=":
			out.pass = !exact
		case "~":
			out.pass = all
		case "!~":
			out.pass = !all
		}
		return out
	case a.gt:
		want := strings.ToLower(first2(b.strs))
		out.spass = make([]bool, len(a.sstrs))
		for i, g := range a.sstrs {
			ok := gtMatch(g[0], want)
			if op == "!=" || op == "!~" {
				ok = !ok
			}
			out.spass[i] = ok
			out.pass = out.pass || ok
		}
		return out
	case a.smpl:
		out.spass = make([]bool, len(a.snums)+len(a.sstrs))
		if a.isStr {
			out.spass = make([]bool, len(a.sstrs))
			for i, vs := range a.sstrs {
				ok := false
				for _, s := range vs {
					if cmpStr(op, s, first2(b.strs)) {
						ok = true
					}
				}
				out.spass[i] = ok
				out.pass = out.pass || ok
			}
			return out
		}
		out.spass = make([]bool, len(a.snums))
		for i, vs := range a.snums {
			ok := false
			ys := pick(b, i)
			for _, x := range vs {
				for _, y := range ys {
					if cmpNum(op, x, y) {
						ok = true
					}
				}
				if b.isStr && first2(b.strs) == "." {
					// DP="." : missing test
					if (op == "=" || op == "==") && math.IsNaN(x) || op == "!=" && !math.IsNaN(x) {
						ok = true
					}
				}
			}
			out.spass[i] = ok
			out.pass = out.pass || ok
		}
		return out
	case a.isStr:
		for _, s := range a.strs {
			if cmpStr(op, s, first2(b.strs)) {
				out.pass = true
			}
		}
		if len(a.strs) == 0 && first2(b.strs) == "." {
			out.pass = op == "=" || op == "=="
		}
		return out
	}
	if b.isStr && first2(b.strs) == "." {
		miss := len(a.nums) == 0
		for _, x := range a.nums {
			if math.IsNaN(x) {
				miss = true
			}
		}
		out.pass = (op == "=" || op == "==") == miss
		return out
	}
	for _, x := range a.nums {
		for _, y := range b.nums {
			if cmpNum(op, x, y) {
				out.pass = true
			}
		}
	}
	return out
}

func first2(s []string) string {
	if len(s) == 0 {
		return ""
	}
	return s[0]
}

func cmpStr(op, a, b string) bool {
	switch op {
	case "=", "==":
		return strings.EqualFold(a, b)
	case "!=":
		return !strings.EqualFold(a, b)
	case "~":
		return strings.Contains(strings.ToLower(a), strings.ToLower(b))
	case "!~":
		return !strings.Contains(strings.ToLower(a), strings.ToLower(b))
	}
	return false
}

func typeBits(b value) int {
	switch strings.ToLower(first2(b.strs)) {
	case "snp", "snps":
		return VarSNP << 1
	case "indel", "indels":
		return VarIndel << 1
	case "mnp", "mnps":
		return VarMNP << 1
	case "other":
		return VarOther << 1
	case "bnd":
		return VarBND << 1
	case "overlap":
		return VarOverlap << 1
	case "ref":
		return 1
	}
	return -1
}

// gtMatch tests a formatted genotype against "het", "hom", "ref", ... or a literal.
func gtMatch(g, want string) bool {
	var al []int
	miss := 0
	for _, part := range strings.FieldsFunc(g, func(r rune) bool { return r == '/' || r == '|' }) {
		if part == "." {
			miss++
			al = append(al, -1)
			continue
		}
		n, err := strconv.Atoi(part)
		if err != nil {
			continue
		}
		al = append(al, n)
	}
	called := len(al) - miss
	switch want {
	case "mis":
		return miss > 0 && called == 0 || len(al) == 0
	case "het":
		if len(al) < 2 || miss > 0 {
			return false
		}
		for _, a := range al[1:] {
			if a != al[0] {
				return true
			}
		}
		return false
	case "hom":
		if len(al) < 2 || miss > 0 {
			return false
		}
		for _, a := range al[1:] {
			if a != al[0] {
				return false
			}
		}
		return true
	case "ref":
		if miss > 0 || len(al) == 0 {
			return false
		}
		for _, a := range al {
			if a != 0 {
				return false
			}
		}
		return true
	case "alt":
		if miss > 0 || len(al) == 0 {
			return false
		}
		for _, a := range al {
			if a > 0 {
				return true
			}
		}
		return false
	case "hap":
		return len(al) == 1 && miss == 0
	}
	return strings.EqualFold(g, want)
}

func (fl *Filter) fieldValue(f *field, r *Record) value {
	h := fl.h
	switch f.kind {
	case "QUAL":
		if r.Qual == FloatMissing {
			return value{nums: []float64{nan()}}
		}
		return value{nums: []float64{float64(r.QualF())}}
	case "POS":
		return value{nums: []float64{float64(r.Pos + 1)}}
	case "N_ALT":
		return value{nums: []float64{float64(r.NAllele - 1)}}
	case "N_SAMPLES":
		return value{nums: []float64{float64(h.NSamples())}}
	case "ID":
		if r.ID == "." {
			return value{isStr: true}
		}
		return value{isStr: true, strs: strings.Split(r.ID, ";")}
	case "REF":
		return value{isStr: true, strs: []string{r.Alleles[0]}}
	case "ALT":
		v := value{isStr: true}
		if r.NAllele > 1 {
			v.strs = r.Alleles[1:]
		}
		if f.idx >= 0 {
			if f.idx+1 < r.NAllele {
				v.strs = []string{r.Alleles[f.idx+1]}
			} else {
				v.strs = nil
			}
		}
		return v
	case "CHROM":
		return value{isStr: true, strs: []string{h.Ctgs[r.Rid]}}
	case "FILTER":
		v := value{flt: true}
		for _, id := range r.Flt {
			v.fltIDs = append(v.fltIDs, h.IDs[id])
		}
		return v
	case "TYPE":
		t := VariantTypes(r)
		if t == 0 {
			t = 1
		} else {
			t <<= 1
		}
		return value{isType: true, typ: t}
	case "GT":
		v := value{gt: true, smpl: true}
		fm := r.FindFmt(f.id)
		for s := 0; s < r.NSample; s++ {
			g := "."
			if fm != nil {
				g = string(FormatGT(nil, nil, fm, s))
			}
			v.sstrs = append(v.sstrs, []string{g})
		}
		return v
	case "CALC_AF", "CALC_AC", "CALC_AN", "CALC_MAF", "CALC_MAC":
		ac := calcAC(h, r)
		var an float64
		for _, v := range ac {
			an += float64(v)
		}
		var out []float64
		switch f.kind {
		case "CALC_AN":
			return value{nums: []float64{an}}
		case "CALC_AC":
			for _, v := range ac[1:] {
				out = append(out, float64(v))
			}
		case "CALC_AF":
			for _, v := range ac[1:] {
				if an == 0 {
					out = append(out, nan())
				} else {
					out = append(out, float64(v)/an)
				}
			}
		case "CALC_MAC", "CALC_MAF":
			for _, v := range ac[1:] {
				x := float64(v)
				if an-x < x {
					x = an - x
				}
				if f.kind == "CALC_MAF" {
					if an == 0 {
						x = nan()
					} else {
						x /= an
					}
				}
				out = append(out, x)
			}
		}
		return value{nums: out}
	case "FLAG":
		if r.FindInfo(f.id) != nil {
			return value{nums: []float64{1}}
		}
		return value{nums: []float64{0}}
	case "INFO":
		in := r.FindInfo(f.id)
		if in == nil {
			if f.isStr {
				return value{isStr: true}
			}
			return value{nums: []float64{nan()}}
		}
		if f.isStr {
			s := string(FmtArray(nil, in.Len, in.Type, in.Data))
			parts := []string{s}
			if strings.Contains(s, ",") {
				parts = append(parts, strings.Split(s, ",")...)
			}
			return value{isStr: true, strs: parts}
		}
		var nums []float64
		for i := 0; i < in.Len; i++ {
			nums = append(nums, numAt(in.Type, in.Data, i))
		}
		if f.idx >= 0 {
			if f.idx < len(nums) {
				nums = nums[f.idx : f.idx+1]
			} else {
				nums = []float64{nan()}
			}
		}
		return value{nums: nums}
	case "FMT":
		fm := r.FindFmt(f.id)
		v := value{smpl: true, isStr: f.isStr}
		for s := 0; s < r.NSample; s++ {
			if fm == nil {
				if f.isStr {
					v.sstrs = append(v.sstrs, nil)
				} else {
					v.snums = append(v.snums, []float64{nan()})
				}
				continue
			}
			sz := fm.Size()
			d := fm.Data[s*sz : (s+1)*sz]
			if f.isStr {
				v.sstrs = append(v.sstrs, []string{string(FmtArray(nil, fm.N, fm.Type, d))})
				continue
			}
			var nums []float64
			for i := 0; i < fm.N; i++ {
				x := numAt(fm.Type, d, i)
				if math.IsInf(x, 1) { // vector end
					break
				}
				nums = append(nums, x)
			}
			if f.idx >= 0 {
				if f.idx < len(nums) {
					nums = nums[f.idx : f.idx+1]
				} else {
					nums = []float64{nan()}
				}
			}
			v.snums = append(v.snums, nums)
		}
		return v
	}
	return value{}
}

// numAt returns value i (NaN for missing, +Inf for vector end).
func numAt(t int, d []byte, i int) float64 {
	if t == BtFloat {
		b := GetFloatBits(d, i)
		if b == FloatMissing {
			return nan()
		}
		if b == FloatVecEnd {
			return math.Inf(1)
		}
		return float64(math.Float32frombits(b))
	}
	v := GetInt(t, d, i)
	if v == Int32Missing {
		return nan()
	}
	if v == Int32VecEnd {
		return math.Inf(1)
	}
	return float64(v)
}

// Variant types (htslib VCF_*).
const (
	VarRef     = 0
	VarSNP     = 1
	VarMNP     = 2
	VarIndel   = 4
	VarOther   = 8
	VarBND     = 16
	VarOverlap = 32
	VarIns     = 64
	VarDel     = 128
	VarAny     = 0xff
)

// VariantTypes is bcf_get_variant_types (the OR over the ALT alleles).
func VariantTypes(r *Record) int {
	r.Unpack()
	t := 0
	for i := 1; i < r.NAllele; i++ {
		t |= alleleType(r.Alleles[0], r.Alleles[i]) & 0x3f
	}
	return t
}

// alleleType is bcf_set_variant_type for one ALT.
func alleleType(ref, alt string) int {
	at := func(s string, i int) byte {
		if i < len(s) {
			return s[i]
		}
		return 0
	}
	up := func(c byte) byte {
		if c >= 'a' && c <= 'z' {
			return c - 32
		}
		return c
	}
	if at(alt, 1) == 0 {
		if at(alt, 0) == '*' {
			return VarOverlap
		}
		if at(alt, 0) == '.' {
			return VarRef
		}
		if at(ref, 1) == 0 {
			if at(ref, 0) == at(alt, 0) || at(alt, 0) == 'X' {
				return VarRef
			}
			return VarSNP
		}
	}
	if at(alt, 0) == '<' {
		if at(alt, 1) == 'X' && at(alt, 2) == '>' || at(alt, 1) == '*' && at(alt, 2) == '>' || alt[1:] == "NON_REF>" {
			return VarRef
		}
		return VarOther
	}
	if at(alt, 0) == ']' || at(alt, 0) == '[' || at(alt, 0) == '.' {
		return VarBND
	}
	r, a := 0, 0
	for at(ref, r) != 0 && at(alt, a) != 0 && up(ref[r]) == up(alt[a]) {
		r++
		a++
	}
	if at(alt, a) != 0 && at(ref, r) == 0 {
		last := alt[len(alt)-1]
		if last == ']' || last == '[' || last == '.' {
			return VarBND
		}
		return VarIndel | VarIns
	} else if at(ref, r) != 0 && at(alt, a) == 0 {
		return VarIndel | VarDel
	} else if at(ref, r) == 0 && at(alt, a) == 0 {
		return VarRef
	}
	re, ae := len(ref)-1, len(alt)-1
	if alt[ae] == ']' || alt[ae] == '[' || alt[ae] == '.' {
		return VarBND
	}
	for re > r && ae > a && up(ref[re]) == up(alt[ae]) {
		re--
		ae--
	}
	if ae == a {
		if re == r {
			return VarSNP
		}
		if up(ref[re]) == up(alt[ae]) {
			return VarIndel | VarDel
		}
		return VarOther
	} else if re == r {
		if up(ref[re]) == up(alt[ae]) {
			return VarIndel | VarIns
		}
		return VarOther
	}
	if re-r == ae-a {
		return VarMNP
	}
	return VarOther
}

// calcAC is bcf_calc_ac(BCF_UN_INFO|BCF_UN_FMT): INFO/AC and AN when both are there, else GT.
func calcAC(h *Header, r *Record) []int64 {
	ac := make([]int64, r.NAllele)
	if anID, acID := h.ID("AN"), h.ID("AC"); anID >= 0 && acID >= 0 {
		an := int64(-1)
		var acf *InfoField
		for i := range r.Info {
			z := &r.Info[i]
			if z.Key == anID {
				an = 0
				if z.Len == 1 {
					an = GetInt(z.Type, z.Data, 0)
					if an == Int32Missing {
						an = rawMissing(z.Type)
					}
				}
			} else if z.Key == acID {
				acf = z
			}
		}
		if an >= 0 && acf != nil {
			if acf.Len != r.NAllele-1 {
				return ac
			}
			var nac int64
			for i := 0; i < acf.Len; i++ {
				v := GetInt(acf.Type, acf.Data, i)
				if v == Int32Missing {
					v = rawMissing(acf.Type)
				}
				ac[i+1] = v
				nac += v
			}
			if an < nac {
				Errorf("[E::bcf_calc_ac] Incorrect AN/AC counts at %s:%d", h.Ctgs[r.Rid], r.Pos+1)
				os.Exit(1)
			}
			ac[0] = an - nac
			return ac
		}
	}
	gt := r.FindFmt(h.ID("GT"))
	if gt == nil {
		return ac
	}
	for s := 0; s < r.NSample; s++ {
		for k := 0; k < gt.N; k++ {
			v := GetInt(gt.Type, gt.Data, s*gt.N+k)
			if v == Int32VecEnd {
				break
			}
			if v == Int32Missing || v>>1 == 0 {
				continue
			}
			if a := int(v>>1) - 1; a >= 0 && a < len(ac) {
				ac[a]++
			}
		}
	}
	return ac
}

// maxAcAnUnpack is filter.c's max_ac_an_unpack: INFO when the header defines INFO/AC and INFO/AN, else FORMAT.
func maxAcAnUnpack(h *Header) int {
	for _, t := range []string{"AC", "AN"} {
		id := h.ID(t)
		if id < 0 || h.IDInfo(id, HlInfo) == infoUndef {
			return UnFmt
		}
	}
	return UnInfo
}
