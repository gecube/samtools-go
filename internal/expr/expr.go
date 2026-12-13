// Package expr is a port of htslib's hts_expr.c, the filter expression
// language of `samtools view -e`.
//
// Like the C, an expression is parsed and evaluated together, on every
// record, straight from its text: a syntax error is only found when a record
// is evaluated, and evaluation never short-cuts (both sides of && and || are
// evaluated). Values reproduce hts_expr_val_t closely, including the kstring
// buffer whose old text strcmp() and regexec() still see after ks_clear().
package expr

import (
	"bytes"
	"fmt"
	"math"
	"os"
)

// KStr is the kstring_t of a value: Valid is s.s != NULL, Data the l bytes,
// C the C string at s.s (what strcmp and regexec see), which keeps its old
// text when the kstring is only cleared.
type KStr struct {
	Valid bool
	Data  []byte
	C     []byte
}

// Clear is ks_clear: l = 0; the buffer and its C string are unchanged.
func (k *KStr) Clear() { k.Data = k.Data[:0] }

// Set is ks_clear followed by writing b and a NUL terminator.
func (k *KStr) Set(b []byte) {
	k.Valid = true
	k.Data = append(k.Data[:0], b...)
	if i := bytes.IndexByte(b, 0); i >= 0 {
		k.C = append(k.C[:0], b[:i]...)
	} else {
		k.C = append(k.C[:0], b...)
	}
}

// Val is hts_expr_val_t.
type Val struct {
	IsStr  bool
	IsTrue bool
	S      KStr
	D      float64
}

// Exists is hts_expr_val_exists.
func (v *Val) Exists() bool {
	return !(v.IsStr && !v.S.Valid) && !(!v.IsStr && math.IsNaN(v.D))
}

// ExistsT is hts_expr_val_existsT.
func (v *Val) ExistsT() bool { return v.IsTrue || v.Exists() }

// Undef is hts_expr_val_undef.
func (v *Val) Undef() {
	v.S.Clear()
	v.IsTrue = false
	v.IsStr = false
	v.D = math.NaN()
}

func b2f(b bool) float64 {
	if b {
		return 1
	}
	return 0
}

// SymFunc looks up a symbol at str[pos:] (hts_expr_sym_func): on success it
// fills res and returns the end position and true.
type SymFunc func(str string, pos int, res *Val) (int, bool)

const maxRegex = 10

// Filter is hts_filter_t.
type Filter struct {
	tmps []*Val // scratch values of the evaluation frames (hts_expr's stack variables), reused
	ntmp int

	str                 string
	currRegex, maxRegex int
	preg                [maxRegex]*ERE
	depth               int

	sym SymFunc
}

// tmp is a fresh value for one evaluation frame (HTS_EXPR_VAL_INIT), reusing an earlier frame's buffers; free
// releases the most recent one.
func (f *Filter) tmp() *Val {
	if f.ntmp == len(f.tmps) {
		f.tmps = append(f.tmps, new(Val))
	}
	v := f.tmps[f.ntmp]
	f.ntmp++
	f.resetVal(v)
	return v
}

func (f *Filter) free() { f.ntmp-- }

func (f *Filter) resetVal(v *Val) {
	*v = Val{S: KStr{Data: v.S.Data[:0], C: v.S.C[:0]}}
}

// New is hts_filter_init; it never fails (errors show at evaluation).
func New(s string) *Filter { return &Filter{str: s} }

func (f *Filter) at(i int) byte {
	if i < len(f.str) {
		return f.str[i]
	}
	return 0
}

func (f *Filter) ws(i int) int {
	for f.at(i) == ' ' || f.at(i) == '\t' {
		i++
	}
	return i
}

func (f *Filter) has(i int, p string) bool {
	return i <= len(f.str) && len(f.str)-i >= len(p) && f.str[i:i+len(p)] == p
}

// isValid is IS_VALID.
func isValid(d float64) bool {
	return !math.IsInf(d, 0) && !math.IsNaN(d) && d > -(1<<53) && d < (1<<53)
}

func logError(format string, a ...any) {
	fmt.Fprintf(os.Stderr, "[E::"+format+"\n", a...)
}

// Eval is hts_filter_eval2: it returns false on error (the caller,
// sam_passes_filter, then logs and returns -1).
func (f *Filter) Eval(sym SymFunc, res *Val) bool {
	*res = Val{}
	f.sym = sym
	f.currRegex = 0
	f.depth = 0
	end := 0
	if f.expression(0, &end, res) != 0 {
		return false
	}
	if f.at(f.ws(end)) != 0 {
		fmt.Fprintf(os.Stderr, "Unable to parse expression at %s\n", f.str)
		return false
	}
	if res.IsStr {
		res.IsTrue = res.IsTrue || res.S.Valid
		res.D = b2f(res.IsTrue)
	} else if res.Exists() {
		res.IsTrue = res.IsTrue || res.D != 0
	}
	return true
}

func (f *Filter) expression(str int, end *int, res *Val) int {
	f.depth++
	if f.depth > 100 {
		logError("expression] Expression depth too high")
		res.Undef()
		return -1
	}
	r := f.andExpr(str, end, res)
	f.depth--
	return r
}

func exprFuncLength(res *Val) int {
	if !res.IsStr {
		return -1
	}
	res.IsStr = false
	res.D = float64(len(res.S.Data))
	return 0
}

func exprFuncMin(res *Val) int {
	if !res.IsStr {
		return -1
	}
	v := math.MaxInt32
	for _, c := range res.S.Data {
		if v > int(c) {
			v = int(c)
		}
	}
	res.IsStr = false
	if v == math.MaxInt32 {
		res.D = math.NaN()
	} else {
		res.D = float64(v)
	}
	return 0
}

func exprFuncMax(res *Val) int {
	if !res.IsStr {
		return -1
	}
	v := math.MinInt32
	for _, c := range res.S.Data {
		if v < int(c) {
			v = int(c)
		}
	}
	res.IsStr = false
	if v == math.MinInt32 {
		res.D = math.NaN()
	} else {
		res.D = float64(v)
	}
	return 0
}

func exprFuncAvg(res *Val) int {
	if !res.IsStr {
		return -1
	}
	v := 0.0
	for _, c := range res.S.Data {
		v += float64(c)
	}
	if l := len(res.S.Data); l != 0 {
		v /= float64(l)
	}
	res.IsStr = false
	res.D = v
	return 0
}

// funcExpr is func_expr: FUNC(expr), "(" right after the name.
func (f *Filter) funcExpr(str int, end *int, res *Val) int {
	funcOK := -1
	unary := func(n int, fn func(float64) float64) int {
		if f.expression(str+n, end, res) != 0 {
			return -1
		}
		res.D = fn(res.D)
		res.IsStr = false
		if math.IsNaN(res.D) {
			res.Undef()
		}
		return 1
	}
	switch f.at(str) {
	case 'a':
		if f.has(str, "avg(") {
			if f.expression(str+4, end, res) != 0 {
				return -1
			}
			funcOK = exprFuncAvg(res)
		}
	case 'd':
		if f.has(str, "default(") {
			if f.expression(str+8, end, res) != 0 {
				return -1
			}
			if f.at(*end) != ',' {
				return -1
			}
			*end++
			val := f.tmp()
			defer f.free()
			if f.expression(f.ws(*end), end, val) != 0 {
				return -1
			}
			funcOK = 1
			if !res.ExistsT() {
				swap := res.S
				*res = *val
				val.S = swap
			}
		}
	case 'e':
		if f.has(str, "exists(") {
			if f.expression(str+7, end, res) != 0 {
				return -1
			}
			funcOK = 1
			res.IsTrue = res.ExistsT()
			res.D = b2f(res.IsTrue)
			res.IsStr = false
		} else if f.has(str, "exp(") {
			if funcOK = unary(4, math.Exp); funcOK < 0 {
				return -1
			}
		}
	case 'l':
		if f.has(str, "length(") {
			if f.expression(str+7, end, res) != 0 {
				return -1
			}
			funcOK = exprFuncLength(res)
		} else if f.has(str, "log(") {
			if funcOK = unary(4, math.Log); funcOK < 0 {
				return -1
			}
		}
	case 'm':
		if f.has(str, "min(") {
			if f.expression(str+4, end, res) != 0 {
				return -1
			}
			funcOK = exprFuncMin(res)
		} else if f.has(str, "max(") {
			if f.expression(str+4, end, res) != 0 {
				return -1
			}
			funcOK = exprFuncMax(res)
		}
	case 'p':
		if f.has(str, "pow(") {
			if f.expression(str+4, end, res) != 0 {
				return -1
			}
			funcOK = 1
			if f.at(*end) != ',' {
				return -1
			}
			*end++
			val := f.tmp()
			defer f.free()
			if f.expression(f.ws(*end), end, val) != 0 {
				return -1
			}
			if !res.Exists() || !val.Exists() {
				res.Undef()
			} else if res.IsStr || val.IsStr {
				return -1
			} else {
				res.D = math.Pow(res.D, val.D)
				res.IsStr = false
			}
			if math.IsNaN(res.D) {
				res.Undef()
			}
		}
	case 's':
		if f.has(str, "sqrt(") {
			if funcOK = unary(5, math.Sqrt); funcOK < 0 {
				return -1
			}
		}
	}
	if funcOK < 0 {
		return -1
	}
	s := f.ws(*end)
	if f.at(s) != ')' {
		fmt.Fprintf(os.Stderr, "Missing ')'\n")
		return -1
	}
	*end = s + 1
	return 0
}

// simpleExpr is simple_expr.
func (f *Filter) simpleExpr(str int, end *int, res *Val) int {
	str = f.ws(str)
	if f.at(str) == '(' {
		if f.expression(str+1, end, res) != 0 {
			return -1
		}
		s := f.ws(*end)
		if f.at(s) != ')' {
			fmt.Fprintf(os.Stderr, "Missing ')'\n")
			return -1
		}
		*end = s + 1
		return 0
	}
	d, e := Strtod(f.str, str)
	*end = e
	if e != str {
		res.IsStr = false
		res.D = d
		return 0
	}
	if f.at(str) == '"' {
		res.IsStr = true
		e := str + 1
		backslash := false
		for f.at(e) != 0 && f.at(e) != '"' {
			if f.at(e) == '\\' {
				backslash = true
				e++
				if f.at(e) != 0 {
					e++
				}
			} else {
				e++
			}
		}
		raw := []byte(f.str[str+1 : min(e, len(f.str))])
		if backslash {
			out := raw[:0:0]
			for i := 0; i < len(raw); i++ {
				out = append(out, raw[i])
				if raw[i] == '\\' {
					i++
					var c byte
					if i < len(raw) {
						c = raw[i]
					}
					switch c {
					case '"':
						out[len(out)-1] = '"'
					case '\\':
						out[len(out)-1] = '\\'
					case 't':
						out[len(out)-1] = '\t'
					case 'n':
						out[len(out)-1] = '\n'
					case 'r':
						out[len(out)-1] = '\r'
					default:
						out = append(out, c)
					}
				}
			}
			raw = out
		}
		res.S.Set(raw)
		if f.at(e) != '"' {
			return -1
		}
		*end = e + 1
		return 0
	}
	if f.sym != nil {
		if e, ok := f.sym(f.str, str, res); ok {
			*end = e
			return 0
		}
		return f.funcExpr(str, end, res)
	}
	return -1
}

// unaryExpr is unary_expr.
func (f *Filter) unaryExpr(str int, end *int, res *Val) int {
	err := 0
	str = f.ws(str)
	switch c := f.at(str); c {
	case '+', '-':
		err = f.simpleExpr(str+1, end, res)
		if !res.Exists() {
			res.Undef()
		} else {
			if res.IsStr {
				err = -1
			}
			if c == '-' {
				res.D = -res.D
			}
			res.IsTrue = res.D != 0
		}
	case '!':
		err = f.unaryExpr(str+1, end, res)
		switch {
		case res.IsTrue:
			res.IsTrue = false
			res.D = 0
		case !res.Exists():
			res.IsTrue = !res.IsTrue
			res.D = b2f(res.IsTrue)
		case res.IsStr:
			res.IsTrue = !res.S.Valid
			res.D = b2f(res.IsTrue)
		case isValid(res.D):
			res.D = b2f(int64(res.D) == 0)
			res.IsTrue = res.D != 0
		default:
			res.Undef()
			err = -1
		}
		res.IsStr = false
	case '~':
		err = f.unaryExpr(str+1, end, res)
		if !res.Exists() {
			res.Undef()
		} else {
			if res.IsStr {
				err = -1
			}
			if !res.Exists() {
				res.Undef()
			} else if isValid(res.D) {
				res.D = float64(^int64(res.D))
				res.IsTrue = res.D != 0
			} else {
				res.Undef()
			}
		}
	default:
		err = f.simpleExpr(str, end, res)
	}
	if err != 0 {
		return -1
	}
	return 0
}

// mulExpr is mul_expr.
func (f *Filter) mulExpr(str int, end *int, res *Val) int {
	if f.unaryExpr(str, end, res) != 0 {
		return -1
	}
	str = *end
	val := f.tmp()
	defer f.free()
	for f.at(str) != 0 {
		str = f.ws(str)
		op := f.at(str)
		if op == '*' || op == '/' || op == '%' {
			if f.unaryExpr(str+1, end, val) != 0 {
				return -1
			}
			if !val.Exists() || !res.Exists() {
				res.Undef()
			} else if val.IsStr || res.IsStr {
				return -1
			}
		}
		switch op {
		case '*':
			res.D *= val.D
		case '/':
			res.D /= val.D
		case '%':
			if isValid(res.D) && isValid(val.D) && int64(val.D) != 0 {
				res.D = float64(int64(res.D) % int64(val.D))
			} else {
				res.Undef()
			}
		default:
			return 0
		}
		res.IsTrue = res.Exists() && res.D != 0
		str = *end
	}
	return 0
}

// addExpr is add_expr.
func (f *Filter) addExpr(str int, end *int, res *Val) int {
	if f.mulExpr(str, end, res) != 0 {
		return -1
	}
	str = *end
	val := f.tmp()
	defer f.free()
	for f.at(str) != 0 {
		str = f.ws(str)
		undef := false
		op := f.at(str)
		if op == '+' || op == '-' {
			if f.mulExpr(str+1, end, val) != 0 {
				return -1
			}
			if !val.Exists() || !res.Exists() {
				undef = true
			} else if val.IsStr || res.IsStr {
				return -1
			}
		}
		switch op {
		case '+':
			res.D += val.D
		case '-':
			res.D -= val.D
		default:
			return 0
		}
		if undef {
			res.Undef()
		} else {
			res.IsTrue = res.D != 0
		}
		str = *end
	}
	return 0
}

// bitExpr is bitand_expr / bitxor_expr / bitor_expr.
func (f *Filter) bitExpr(level int, str int, end *int, res *Val) int {
	sub := func(s int, e *int, r *Val) int {
		if level == 0 {
			return f.addExpr(s, e, r)
		}
		return f.bitExpr(level-1, s, e, r)
	}
	if sub(str, end, res) != 0 {
		return -1
	}
	val := f.tmp()
	defer f.free()
	undef := false
	for {
		s := f.ws(*end)
		c := f.at(s)
		var hit bool
		switch level {
		case 0:
			hit = c == '&' && f.at(s+1) != '&'
		case 1:
			hit = c == '^'
		case 2:
			hit = c == '|' && f.at(s+1) != '|'
		}
		if !hit {
			break
		}
		if sub(s+1, end, val) != 0 {
			return -1
		}
		if !val.Exists() || !res.Exists() {
			undef = true
		} else if res.IsStr || val.IsStr {
			return -1
		} else if isValid(res.D) && isValid(val.D) {
			a, b := int64(res.D), int64(val.D)
			var r int64
			switch level {
			case 0:
				r = a & b
			case 1:
				r = a ^ b
			case 2:
				r = a | b
			}
			res.D = float64(r)
			res.IsTrue = res.D != 0
		} else {
			res.Undef()
			return -1
		}
	}
	if undef {
		res.Undef()
	}
	return 0
}

func cmpStrNum(res, val *Val, op string) bool {
	if res.IsStr && res.S.Valid && val.IsStr && val.S.Valid {
		c := bytes.Compare(res.S.C, val.S.C)
		switch op {
		case ">=":
			return c >= 0
		case ">":
			return c > 0
		case "<=":
			return c <= 0
		}
		return c < 0
	}
	if res.IsStr || val.IsStr {
		return false
	}
	switch op {
	case ">=":
		return res.D >= val.D
	case ">":
		return res.D > val.D
	case "<=":
		return res.D <= val.D
	}
	return res.D < val.D
}

// cmpExpr is cmp_expr (right-recursive, as in the C).
func (f *Filter) cmpExpr(str int, end *int, res *Val) int {
	if f.bitExpr(2, str, end, res) != 0 {
		return -1
	}
	s := f.ws(*end)
	val := f.tmp()
	defer f.free()
	err := 0
	op := ""
	switch {
	case f.at(s) == '>' && f.at(s+1) == '=':
		op = ">="
	case f.at(s) == '>':
		op = ">"
	case f.at(s) == '<' && f.at(s+1) == '=':
		op = "<="
	case f.at(s) == '<':
		op = "<"
	}
	if op != "" {
		err = f.cmpExpr(s+len(op), end, val)
		if !res.Exists() || !val.Exists() {
			res.Undef()
		} else {
			res.IsTrue = cmpStrNum(res, val, op)
			res.D = b2f(res.IsTrue)
			res.IsStr = false
		}
		if !val.Exists() || !res.Exists() {
			res.Undef()
		}
	}
	if err != 0 {
		return -1
	}
	return 0
}

// eqExpr is eq_expr.
func (f *Filter) eqExpr(str int, end *int, res *Val) int {
	if f.cmpExpr(str, end, res) != 0 {
		return -1
	}
	s := f.ws(*end)
	err := 0
	eqDone := false
	val := f.tmp()
	defer f.free()
	c0, c1 := f.at(s), f.at(s+1)
	switch {
	case c0 == '=' && c1 == '=':
		eqDone = true
		if err = f.eqExpr(s+2, end, val); err != 0 {
			res.IsTrue, res.D = false, 0
		} else if !res.Exists() || !val.Exists() {
			res.Undef()
		} else {
			if res.IsStr {
				res.IsTrue = res.S.Valid && val.S.Valid && bytes.Equal(res.S.C, val.S.C)
			} else {
				res.IsTrue = !res.IsStr && !val.IsStr && res.D == val.D
			}
			res.D = b2f(res.IsTrue)
		}
		res.IsStr = false
	case c0 == '!' && c1 == '=':
		eqDone = true
		if err = f.eqExpr(s+2, end, val); err != 0 {
			res.IsTrue, res.D = false, 0
		} else if !res.Exists() || !val.Exists() {
			res.Undef()
		} else {
			if res.IsStr {
				if res.S.Valid && val.S.Valid {
					res.IsTrue = !bytes.Equal(res.S.C, val.S.C)
				} else {
					res.IsTrue = true
				}
			} else {
				res.IsTrue = res.IsStr != val.IsStr || res.D != val.D
			}
			res.D = b2f(res.IsTrue)
		}
		res.IsStr = false
	case (c0 == '=' || c0 == '!') && c1 == '~':
		eqDone = true
		err = f.eqExpr(s+2, end, val)
		if !val.IsStr || !res.IsStr {
			return -1
		}
		if val.S.Valid && res.S.Valid {
			var preg *ERE
			if f.currRegex >= f.maxRegex {
				cached := f.currRegex < maxRegex
				// Known memory-exhausting cases: 5 quantifiers in a row.
				nquant := 0
				for _, ch := range val.S.Data {
					if ch == '+' || ch == '*' || ch == '?' {
						nquant++
						if nquant >= 5 {
							break
						}
					} else if ch != ')' {
						nquant = 0
					}
				}
				var cerr error = errBadRpt
				if nquant < 5 {
					preg, cerr = CompileERE(val.S.C)
				}
				if cerr != nil {
					fmt.Fprintf(os.Stderr, "Failed regex: %s\n", cerr)
					res.Undef()
					return -1
				}
				if cached {
					f.preg[f.currRegex] = preg
					f.maxRegex++
				}
			} else {
				preg = f.preg[f.currRegex]
			}
			m := preg.Match(res.S.C)
			if c0 == '=' {
				res.IsTrue = m
			} else {
				res.IsTrue = !m
			}
			res.D = b2f(res.IsTrue)
			f.currRegex++
		} else {
			res.IsTrue = false
		}
		res.IsStr = false
	}
	if eqDone && (!val.Exists() || !res.Exists()) {
		res.Undef()
	}
	if err != 0 {
		return -1
	}
	return 0
}

func truthy(v *Val) bool { return v.IsTrue || (v.IsStr && v.S.Valid) || v.D != 0 }

// andExpr is and_expr: && and || at one level, left to right.
func (f *Filter) andExpr(str int, end *int, res *Val) int {
	if f.eqExpr(str, end, res) != 0 {
		return -1
	}
	val := f.tmp()
	defer f.free()
	for {
		f.resetVal(val)
		s := f.ws(*end)
		switch {
		case f.at(s) == '&' && f.at(s+1) == '&':
			if f.eqExpr(s+2, end, val) != 0 {
				return -1
			}
			if !res.ExistsT() || !val.ExistsT() {
				res.Undef()
				res.D = 0
			} else {
				res.IsTrue = truthy(res) && truthy(val)
				res.D = b2f(res.IsTrue)
				res.IsStr = false
			}
		case f.at(s) == '|' && f.at(s+1) == '|':
			if f.eqExpr(s+2, end, val) != 0 {
				return -1
			}
			switch {
			case !res.ExistsT() && !val.ExistsT():
				res.Undef()
				res.D = 0
			case !res.ExistsT() && !truthy(val):
				res.Undef()
				res.D = 0
			case !val.ExistsT() && !truthy(res):
				res.Undef()
				res.D = 0
			default:
				res.IsTrue = truthy(res) || truthy(val)
				res.D = b2f(res.IsTrue)
				res.IsStr = false
			}
		default:
			return 0
		}
	}
}
