package expr

import (
	"errors"
)

// POSIX extended regular expressions as the platform's regcomp(REG_EXTENDED |
// REG_NOSUB) reads them (hts_expr.c's =~ and !~), matched byte by byte in the
// C locale: macOS libc on darwin (the oracle's platform), glibc elsewhere
// (gnuRegex; the GNU differences are listed further down). Go's regexp is not
// used: its syntax and semantics differ from both in ways that change results.
// macOS (BSD):
//
//   - "\d", "\w", "\1", "\n", "\<" ... are the literal second character
//     (BSD), not classes, backreferences, escapes or word boundaries;
//   - "()" is an empty group, but an empty branch ("a|", "(|a)", "") and a
//     repetition with no operand or a second repetition ("*a", "a**",
//     "a+?", "a{1}{2}", "^*") are errors;
//   - "{" not followed by a digit is a literal, a top-level ")" is a literal;
//   - inside brackets "\" is literal, "]" first is literal, [:class:],
//     [=c=], [.name.] and the word-boundary kludges [[:<:]] / [[:>:]] exist;
//   - "." and bracket sets match one byte, not one UTF-8 character, and
//     match newline; classes are ASCII (C locale);
//   - counts are limited to 255.
//
// Matching only answers "is there a match" (REG_NOSUB), so leftmost-longest
// versus leftmost-first does not matter. A Thompson NFA simulation is used.
//
// Checked against the oracle's regcomp/regexec on 560,000 random
// pattern/subject pairs. Known difference: in macOS's engine a branch made
// only of [[:<:]] or [[:>:]] stops later zero-width branches from matching
// ("[[:<:]]|$" does not match "-", "$|[[:<:]]" does); here both match.
// Collating names are Spencer's cname.h table; multi-character collating
// elements are errors, as in the C locale.
//
// glibc (RE_SYNTAX_POSIX_EXTENDED, regcomp.c), where it differs:
//
//   - "\w", "\W", "\s", "\S" are classes, "\b", "\B", "\<", "\>", "\`",
//     "\'" assertions, and "\1".."\9" backreferences to a group closed
//     before them (otherwise an error); other escapes are the literal byte;
//   - empty branches are allowed ("a|", "(|a)", "" match the empty string);
//   - repetitions may follow each other ("a**", "a+?", "a{1}{2}"), but a
//     '{' with nothing to repeat is an error, and after an atom "{" must
//     open a valid count: "{,n}" is {0,n}, "{}" and "{x}" are errors;
//   - counts go up to 32767 (RE_DUP_MAX);
//   - there are no [[:<:]] / [[:>:]], and collating names are single bytes.
//
// A pattern with a backreference is matched by backtracking over the parse
// tree (any assignment of the groups that matches is a match, as REG_NOSUB
// only asks whether one exists); others by the NFA.

var (
	errEmpty    = errors.New("empty (sub)expression")
	errBadRpt   = errors.New("repetition-operator operand invalid")
	errEParen   = errors.New("parentheses not balanced")
	errEBrack   = errors.New("brackets ([ ]) not balanced")
	errEBrace   = errors.New("braces not balanced")
	errBadBr    = errors.New("invalid repetition count(s)")
	errERange   = errors.New("invalid character range")
	errECtype   = errors.New("invalid character class")
	errECollate = errors.New("invalid collating element")
	errEEscape  = errors.New("trailing backslash (\\)")
	errESpace   = errors.New("out of memory")
	errESubreg  = errors.New("invalid backreference number")
	errESize    = errors.New("regular expression too big")
)

const dupMax = 255
const dupMaxGNU = 0x7fff
const repInf = -1

type nodeKind int

const (
	nSet nodeKind = iota
	nCat
	nAlt
	nRep
	nAssert
	nGroup   // glibc: a capturing group (min holds its number), for backreferences
	nBackref // glibc: \1..\9 (min holds the group number)
)

const (
	aBOL = iota
	aEOL
	aBOW
	aEOW
	aWordB    // glibc \b
	aNotWordB // glibc \B
)

type node struct {
	kind     nodeKind
	set      *[256]bool
	subs     []*node
	min, max int
	assert   int
}

type ereParser struct {
	p   []byte
	i   int
	err error
	// glibc dialect: group numbering and the groups closed so far (a
	// backreference may only name one of those).
	gnu       bool
	ngroups   int
	completed uint32
	backrefs  bool
}

func (q *ereParser) more() bool  { return q.i < len(q.p) }
func (q *ereParser) more2() bool { return q.i+1 < len(q.p) }
func (q *ereParser) peek() byte {
	if q.i < len(q.p) {
		return q.p[q.i]
	}
	return 0
}
func (q *ereParser) peek2() byte {
	if q.i+1 < len(q.p) {
		return q.p[q.i+1]
	}
	return 0
}
func (q *ereParser) next() byte { c := q.peek(); q.i++; return c }
func (q *ereParser) see(c byte) bool {
	return q.more() && q.peek() == c
}
func (q *ereParser) seeTwo(a, b byte) bool {
	return q.more() && q.more2() && q.peek() == a && q.peek2() == b
}
func (q *ereParser) eat(c byte) bool {
	if q.see(c) {
		q.i++
		return true
	}
	return false
}
func (q *ereParser) eatTwo(a, b byte) bool {
	if q.seeTwo(a, b) {
		q.i += 2
		return true
	}
	return false
}
func (q *ereParser) fail(e error) {
	if q.err == nil {
		q.err = e
	}
	q.i = len(q.p) // stop parsing, as SETERROR does
}

func isDig(c byte) bool { return c >= '0' && c <= '9' }

func lit(c byte) *node {
	var s [256]bool
	s[c] = true
	return &node{kind: nSet, set: &s}
}

// pERE is p_ere: branches separated by '|', each non-empty (glibc: may be
// empty). glibc's parse_reg_exp lets a backreference name only a group closed
// before the alternation or in its own branch.
func (q *ereParser) pERE(stop int) *node {
	var alts []*node
	initial, accumulated := q.completed, uint32(0)
	for {
		if len(alts) > 0 {
			accumulated |= q.completed
			q.completed = initial
		}
		var cat []*node
		for q.more() && q.peek() != '|' && int(q.peek()) != stop {
			cat = append(cat, q.pEREExp())
			if q.err != nil {
				return nil
			}
		}
		if len(cat) == 0 && !q.gnu {
			q.fail(errEmpty)
			return nil
		}
		alts = append(alts, &node{kind: nCat, subs: cat})
		if !q.eat('|') {
			break
		}
	}
	q.completed |= accumulated
	if len(alts) == 1 {
		return alts[0]
	}
	return &node{kind: nAlt, subs: alts}
}

func isRepStart(q *ereParser) bool {
	c := q.peek()
	if q.gnu {
		return c == '*' || c == '+' || c == '?' || c == '{'
	}
	return c == '*' || c == '+' || c == '?' || (c == '{' && q.more2() && isDig(q.peek2()))
}

// pEREExp is p_ere_exp: one atom and an optional repetition.
func (q *ereParser) pEREExp() *node {
	c := q.next()
	var atom *node
	wascaret := false
	switch c {
	case '(':
		if !q.more() {
			q.fail(errEParen)
			return nil
		}
		q.ngroups++
		group := q.ngroups
		inner := &node{kind: nCat}
		if !q.see(')') {
			inner = q.pERE(')')
			if q.err != nil {
				return nil
			}
		}
		if !q.eat(')') {
			q.fail(errEParen)
			return nil
		}
		atom = inner
		if q.gnu {
			if group < 32 {
				q.completed |= 1 << group
			}
			atom = &node{kind: nGroup, subs: []*node{inner}, min: group}
		}
	case '^':
		atom = &node{kind: nAssert, assert: aBOL}
		wascaret = true
	case '$':
		// macOS also refuses a repetition of '$' (Spencer only of '^').
		atom = &node{kind: nAssert, assert: aEOL}
		wascaret = true
	case '*', '+', '?':
		q.fail(errBadRpt)
		return nil
	case '.':
		var s [256]bool
		for i := 1; i < 256; i++ {
			s[i] = true
		}
		atom = &node{kind: nSet, set: &s}
	case '[':
		atom = q.pBracket()
		if q.err != nil {
			return nil
		}
		// [[:<:]] and [[:>:]] are assertions: no repetition either.
		wascaret = atom.kind == nAssert
	case '\\':
		if !q.more() {
			q.fail(errEEscape)
			return nil
		}
		e := q.next()
		atom = lit(e)
		if q.gnu {
			atom, wascaret = q.gnuEscape(e)
			if q.err != nil {
				return nil
			}
		}
	case '{':
		if q.gnu || (q.more() && isDig(q.peek())) {
			q.fail(errBadRpt)
			return nil
		}
		atom = lit(c)
	default:
		atom = lit(c)
	}
	if !q.more() || !isRepStart(q) {
		return atom
	}
	if q.gnu {
		// An assertion takes no repetition: the operator then starts the next
		// expression, where it has nothing to repeat.
		if wascaret {
			q.fail(errBadRpt)
			return nil
		}
		for q.more() && isRepStart(q) {
			atom = q.gnuRepeat(atom)
			if q.err != nil {
				return nil
			}
		}
		return atom
	}
	c = q.next()
	if wascaret {
		q.fail(errBadRpt)
		return nil
	}
	rep := &node{kind: nRep, subs: []*node{atom}}
	switch c {
	case '*':
		rep.min, rep.max = 0, repInf
	case '+':
		rep.min, rep.max = 1, repInf
	case '?':
		rep.min, rep.max = 0, 1
	case '{':
		count := q.pCount()
		if q.err != nil {
			return nil
		}
		count2 := count
		if q.eat(',') {
			if isDig(q.peek()) {
				count2 = q.pCount()
				if q.err != nil {
					return nil
				}
				if count > count2 {
					q.fail(errBadBr)
					return nil
				}
			} else {
				count2 = repInf
			}
		}
		if !q.eat('}') {
			for q.more() && q.peek() != '}' {
				q.next()
			}
			if !q.more() {
				q.fail(errEBrace)
				return nil
			}
			q.fail(errBadBr)
			return nil
		}
		rep.min, rep.max = count, count2
	}
	if q.more() && isRepStart(q) {
		q.fail(errBadRpt)
		return nil
	}
	return rep
}

// pCount is p_count.
func (q *ereParser) pCount() int {
	count, nd := 0, 0
	for q.more() && isDig(q.peek()) && count <= dupMax {
		count = count*10 + int(q.next()-'0')
		nd++
	}
	if nd == 0 || count > dupMax {
		q.fail(errBadBr)
	}
	return count
}

// gnuEscape is glibc's reading of "\\e" (peek_token): GNU classes and
// assertions, backreferences, otherwise the literal byte. The bool is true for
// an assertion (no repetition may follow).
func (q *ereParser) gnuEscape(e byte) (*node, bool) {
	cls := func(fn func(byte) bool, neg bool) *node {
		var s [256]bool
		for i := 1; i < 256; i++ {
			s[i] = fn(byte(i)) != neg
		}
		return &node{kind: nSet, set: &s}
	}
	switch e {
	case 'w', 'W':
		return cls(isWord, e == 'W'), false
	case 's', 'S':
		return cls(cclasses["space"], e == 'S'), false
	case '<':
		return &node{kind: nAssert, assert: aBOW}, true
	case '>':
		return &node{kind: nAssert, assert: aEOW}, true
	case 'b':
		return &node{kind: nAssert, assert: aWordB}, true
	case 'B':
		return &node{kind: nAssert, assert: aNotWordB}, true
	case '`':
		return &node{kind: nAssert, assert: aBOL}, true
	case '\'':
		return &node{kind: nAssert, assert: aEOL}, true
	}
	if e >= '1' && e <= '9' {
		k := int(e - '0')
		if q.completed&(1<<k) == 0 {
			q.fail(errESubreg)
			return nil, false
		}
		q.backrefs = true
		return &node{kind: nBackref, min: k}, false
	}
	return lit(e), false
}

// gnuRepeat is glibc's parse_dup_op: one of * + ? {n} {n,} {,m} {n,m} {,}
// applied to atom.
func (q *ereParser) gnuRepeat(atom *node) *node {
	c := q.next()
	lo, hi := 0, repInf
	switch c {
	case '+':
		lo = 1
	case '?':
		hi = 1
	case '{':
		// fetch_number: bytes up to '}' or ','; anything but digits makes the
		// count invalid. Running off the end is REG_EBRACE, the rest REG_BADBR.
		num := func() (int, byte, bool) {
			n, ok := -1, true
			for q.more() {
				d := q.next()
				if d == '}' || d == ',' {
					return n, d, ok
				}
				if d == '\\' && q.more() {
					q.next() // one token: never a digit
					ok = false
					continue
				}
				if !isDig(d) || !ok {
					ok = false
					continue
				}
				if n < 0 {
					n = 0
				}
				n = min(dupMaxGNU+1, n*10+int(d-'0'))
			}
			return 0, 0, false
		}
		start, end, ok := num()
		if end == 0 {
			q.fail(errEBrace)
			return nil
		}
		if !ok || (start < 0 && end != ',') {
			q.fail(errBadBr)
			return nil
		}
		if start < 0 {
			start = 0
		}
		lo, hi = start, start
		if end == ',' {
			n2, end2, ok2 := num()
			if end2 == 0 {
				q.fail(errEBrace)
				return nil
			}
			if !ok2 || end2 != '}' {
				q.fail(errBadBr)
				return nil
			}
			hi = n2
			if n2 < 0 {
				hi = repInf
			}
		}
		if hi != repInf && lo > hi {
			q.fail(errBadBr)
			return nil
		}
		if max(lo, hi) > dupMaxGNU {
			q.fail(errESize)
			return nil
		}
	}
	return &node{kind: nRep, subs: []*node{atom}, min: lo, max: hi}
}

// pBracket is p_bracket ('[' already eaten).
func (q *ereParser) pBracket() *node {
	rest := q.p[q.i:]
	if q.gnu {
		rest = nil // no word-boundary kludges in glibc
	}
	if len(rest) >= 6 && string(rest[:6]) == "[:<:]]" {
		q.i += 6
		return &node{kind: nAssert, assert: aBOW}
	}
	if len(rest) >= 6 && string(rest[:6]) == "[:>:]]" {
		q.i += 6
		return &node{kind: nAssert, assert: aEOW}
	}
	var s [256]bool
	invert := q.eat('^')
	// A leading ']' or '-' is literal, and (macOS, unlike Spencer) may
	// start a range: "[]-a]", "[--a]".
	if q.see(']') || q.see('-') {
		q.pBRange(&s, q.next())
		if q.err != nil {
			return nil
		}
	}
	for q.more() && q.peek() != ']' && !q.seeTwo('-', ']') {
		q.pBTerm(&s)
		if q.err != nil {
			return nil
		}
	}
	if q.eat('-') {
		s['-'] = true
	}
	if !q.eat(']') {
		q.fail(errEBrack)
		return nil
	}
	if invert {
		for i := range s {
			s[i] = !s[i]
		}
	}
	s[0] = false // C strings never hold NUL
	return &node{kind: nSet, set: &s}
}

// pBTerm is p_b_term.
func (q *ereParser) pBTerm(s *[256]bool) {
	var c byte
	switch q.peek() {
	case '[':
		c = q.peek2()
	case '-':
		q.fail(errERange)
		return
	}
	switch c {
	case ':':
		q.i += 2
		if !q.more() {
			q.fail(errEBrack)
			return
		}
		if c := q.peek(); c == '-' || c == ']' {
			q.fail(errECtype)
			return
		}
		st := q.i
		for q.more() && isAlphaC(q.peek()) {
			q.i++
		}
		fn, ok := cclasses[string(q.p[st:q.i])]
		if !ok {
			q.fail(errECtype)
			return
		}
		for i := 0; i < 256; i++ {
			if fn(byte(i)) {
				s[i] = true
			}
		}
		if !q.more() {
			q.fail(errEBrack)
			return
		}
		if !q.eatTwo(':', ']') {
			q.fail(errECtype)
		}
	case '=':
		q.i += 2
		if !q.more() {
			q.fail(errEBrack)
			return
		}
		if c := q.peek(); c == '-' || c == ']' {
			q.fail(errECollate)
			return
		}
		ch := q.pBCollElem('=')
		if q.err != nil {
			return
		}
		s[ch] = true
		if !q.more() {
			q.fail(errEBrack)
			return
		}
		if !q.eatTwo('=', ']') {
			q.fail(errECollate)
		}
	default:
		start := q.pBSymbol()
		if q.err != nil {
			return
		}
		q.pBRange(s, start)
	}
}

// pBRange finishes a term whose first symbol is start: a single byte or a
// range start-finish.
func (q *ereParser) pBRange(s *[256]bool, start byte) {
	{
		finish := start
		if q.see('-') && q.more2() && q.peek2() != ']' {
			q.i++
			if q.eat('-') {
				finish = '-'
			} else {
				// macOS: a [:class:] or [=equiv=] cannot end a range.
				if q.seeTwo('[', ':') || q.seeTwo('[', '=') {
					q.fail(errERange)
					return
				}
				finish = q.pBSymbol()
				if q.err != nil {
					return
				}
			}
		}
		// Bytes compare unsigned (macOS; Spencer's signed char would not).
		if start > finish {
			q.fail(errERange)
			return
		}
		for i := int(start); i <= int(finish); i++ {
			s[i] = true
		}
	}
}

// pBSymbol is p_b_symbol.
func (q *ereParser) pBSymbol() byte {
	if !q.eatTwo('[', '.') {
		if !q.more() {
			q.fail(errEBrack)
			return 0
		}
		return q.next()
	}
	v := q.pBCollElem('.')
	if q.err != nil {
		return 0
	}
	if !q.eatTwo('.', ']') {
		q.fail(errECollate)
	}
	return v
}

// pBCollElem is p_b_coll_elem.
func (q *ereParser) pBCollElem(endc byte) byte {
	st := q.i
	for q.more() && !q.seeTwo(endc, ']') {
		q.i++
	}
	if !q.more() {
		q.fail(errEBrack)
		return 0
	}
	name := string(q.p[st:q.i])
	if c, ok := cnames[name]; ok && !q.gnu {
		return c
	}
	if len(name) == 1 {
		return name[0]
	}
	q.fail(errECollate)
	return 0
}

func isAlphaC(c byte) bool { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') }

// C-locale character classes.
var cclasses = map[string]func(byte) bool{
	"alnum":  func(c byte) bool { return isAlphaC(c) || isDig(c) },
	"alpha":  isAlphaC,
	"blank":  func(c byte) bool { return c == ' ' || c == '\t' },
	"cntrl":  func(c byte) bool { return c < 32 || c == 127 },
	"digit":  isDig,
	"graph":  func(c byte) bool { return c > 32 && c < 127 },
	"lower":  func(c byte) bool { return c >= 'a' && c <= 'z' },
	"print":  func(c byte) bool { return c >= 32 && c < 127 },
	"punct":  func(c byte) bool { return c > 32 && c < 127 && !isAlphaC(c) && !isDig(c) },
	"space":  func(c byte) bool { return c == ' ' || (c >= '\t' && c <= '\r') },
	"upper":  func(c byte) bool { return c >= 'A' && c <= 'Z' },
	"xdigit": func(c byte) bool { return isDig(c) || (c|0x20 >= 'a' && c|0x20 <= 'f') },
}

// cnames is Spencer's cname.h (collating element names).
var cnames = map[string]byte{
	"NUL": 0, "SOH": 1, "STX": 2, "ETX": 3, "EOT": 4, "ENQ": 5, "ACK": 6, "BEL": 7, "alert": 7,
	"BS": 8, "backspace": 8, "HT": 9, "tab": 9, "LF": 10, "newline": 10, "VT": 11,
	"vertical-tab": 11, "FF": 12, "form-feed": 12, "CR": 13, "carriage-return": 13, "SO": 14,
	"SI": 15, "DLE": 16, "DC1": 17, "DC2": 18, "DC3": 19, "DC4": 20, "NAK": 21, "SYN": 22,
	"ETB": 23, "CAN": 24, "EM": 25, "SUB": 26, "ESC": 27, "IS4": 28, "FS": 28, "IS3": 29,
	"GS": 29, "IS2": 30, "RS": 30, "IS1": 31, "US": 31, "space": ' ', "exclamation-mark": '!',
	"quotation-mark": '"', "number-sign": '#', "dollar-sign": '$', "percent-sign": '%',
	"ampersand": '&', "apostrophe": '\'', "left-parenthesis": '(', "right-parenthesis": ')',
	"asterisk": '*', "plus-sign": '+', "comma": ',', "hyphen": '-', "hyphen-minus": '-',
	"period": '.', "full-stop": '.', "slash": '/', "solidus": '/', "zero": '0', "one": '1',
	"two": '2', "three": '3', "four": '4', "five": '5', "six": '6', "seven": '7', "eight": '8',
	"nine": '9', "colon": ':', "semicolon": ';', "less-than-sign": '<', "equals-sign": '=',
	"greater-than-sign": '>', "question-mark": '?', "commercial-at": '@',
	"left-square-bracket": '[', "backslash": '\\', "reverse-solidus": '\\',
	"right-square-bracket": ']', "circumflex": '^', "circumflex-accent": '^', "underscore": '_',
	"low-line": '_', "grave-accent": '`', "left-brace": '{', "left-curly-bracket": '{',
	"vertical-line": '|', "right-brace": '}', "right-curly-bracket": '}', "tilde": '~', "DEL": 127,
}

// NFA.

type sKind uint8

const (
	sSet sKind = iota
	sSplit
	sAssert
	sMatch
)

type state struct {
	kind   sKind
	set    *[256]bool
	assert int
	outs   []int
}

// ERE is a compiled regular expression: an NFA, or the parse tree when the
// pattern has a backreference (glibc).
type ERE struct {
	states []state
	start  int
	tree   *node
}

const maxStates = 1 << 21

type nfaBuilder struct {
	st  []state
	err error
}

func (b *nfaBuilder) add(s state) int {
	if len(b.st) >= maxStates {
		b.err = errESpace
		return 0
	}
	b.st = append(b.st, s)
	return len(b.st) - 1
}

// compile builds n so that it continues at next; it returns the entry.
func (b *nfaBuilder) compile(n *node, next int) int {
	if b.err != nil {
		return 0
	}
	switch n.kind {
	case nSet:
		return b.add(state{kind: sSet, set: n.set, outs: []int{next}})
	case nAssert:
		return b.add(state{kind: sAssert, assert: n.assert, outs: []int{next}})
	case nGroup:
		return b.compile(n.subs[0], next)
	case nCat:
		s := next
		for i := len(n.subs) - 1; i >= 0; i-- {
			s = b.compile(n.subs[i], s)
		}
		return s
	case nAlt:
		outs := make([]int, len(n.subs))
		for i, sub := range n.subs {
			outs[i] = b.compile(sub, next)
		}
		return b.add(state{kind: sSplit, outs: outs})
	case nRep:
		e := n.subs[0]
		s := next
		if n.max == repInf {
			loop := b.add(state{kind: sSplit})
			body := b.compile(e, loop)
			if b.err != nil {
				return 0
			}
			b.st[loop].outs = []int{body, next}
			s = loop
		} else {
			for k := 0; k < n.max-n.min; k++ {
				body := b.compile(e, s)
				s = b.add(state{kind: sSplit, outs: []int{body, next}})
			}
		}
		for k := 0; k < n.min; k++ {
			s = b.compile(e, s)
		}
		return s
	}
	return next
}

// CompileERE is regcomp(REG_EXTENDED | REG_NOSUB) as the platform's libc
// reads the pattern (gnuRegex).
func CompileERE(pat []byte) (*ERE, error) { return compileERE(pat, gnuRegex) }

func compileERE(pat []byte, gnu bool) (*ERE, error) {
	q := &ereParser{p: pat, gnu: gnu}
	n := q.pERE(-1)
	if q.err != nil {
		return nil, q.err
	}
	if q.backrefs {
		return &ERE{tree: n}, nil
	}
	b := &nfaBuilder{}
	match := b.add(state{kind: sMatch})
	start := b.compile(n, match)
	if b.err != nil {
		return nil, b.err
	}
	return &ERE{states: b.st, start: start}, nil
}

func isWord(c byte) bool { return isAlphaC(c) || isDig(c) || c == '_' }

// Match is regexec(..., 0, NULL, 0) == 0 on the C string s: is there a
// match anywhere.
func (r *ERE) Match(s []byte) bool {
	if r.tree != nil {
		return backtrack(r.tree, s)
	}
	return r.run(s)
}

func assertOK(a int, s []byte, pos int) bool {
	switch a {
	case aBOL:
		return pos == 0
	case aEOL:
		return pos == len(s)
	case aBOW:
		return (pos == 0 || !isWord(s[pos-1])) && pos < len(s) && isWord(s[pos])
	case aEOW:
		return pos > 0 && isWord(s[pos-1]) && (pos == len(s) || !isWord(s[pos]))
	case aWordB, aNotWordB:
		prev := pos > 0 && isWord(s[pos-1])
		next := pos < len(s) && isWord(s[pos])
		return (prev != next) == (a == aWordB)
	}
	return false
}

// backtrack reports whether n matches somewhere in s, trying every way the
// groups can be assigned (for backreferences).
func backtrack(n *node, s []byte) bool {
	var caps [32][2]int
	for i := range caps {
		caps[i] = [2]int{-1, -1}
	}
	var m func(n *node, pos int, k func(int) bool) bool
	var rep func(n *node, count, pos int, k func(int) bool) bool
	m = func(n *node, pos int, k func(int) bool) bool {
		switch n.kind {
		case nSet:
			return pos < len(s) && n.set[s[pos]] && k(pos+1)
		case nAssert:
			return assertOK(n.assert, s, pos) && k(pos)
		case nCat:
			var seq func(i, pos int) bool
			seq = func(i, pos int) bool {
				if i == len(n.subs) {
					return k(pos)
				}
				return m(n.subs[i], pos, func(p int) bool { return seq(i+1, p) })
			}
			return seq(0, pos)
		case nAlt:
			for _, sub := range n.subs {
				if m(sub, pos, k) {
					return true
				}
			}
			return false
		case nGroup:
			g := n.min
			return m(n.subs[0], pos, func(e int) bool {
				old := caps[g]
				caps[g] = [2]int{pos, e}
				if k(e) {
					return true
				}
				caps[g] = old
				return false
			})
		case nBackref:
			c := caps[n.min]
			if c[0] < 0 {
				return false
			}
			l := c[1] - c[0]
			return pos+l <= len(s) && string(s[pos:pos+l]) == string(s[c[0]:c[1]]) && k(pos+l)
		case nRep:
			return rep(n, 0, pos, k)
		}
		return false
	}
	rep = func(n *node, count, pos int, k func(int) bool) bool {
		if count < n.min {
			return m(n.subs[0], pos, func(p int) bool { return rep(n, count+1, p, k) })
		}
		if n.max != repInf && count >= n.max {
			return k(pos)
		}
		// One more iteration, if it moves on (an empty one would loop).
		if m(n.subs[0], pos, func(p int) bool { return p > pos && rep(n, count+1, p, k) }) {
			return true
		}
		return k(pos)
	}
	for start := 0; start <= len(s); start++ {
		if m(n, start, func(int) bool { return true }) {
			return true
		}
	}
	return false
}

// run simulates the NFA over s, starting a new thread at every position.
func (r *ERE) run(s []byte) bool {
	n := len(r.states)
	mark := make([]int32, n)
	gen := int32(0)
	stack := make([]int, 0, 16)
	closure := func(list []int, st int, pos int) ([]int, bool) {
		stack = append(stack[:0], st)
		matched := false
		for len(stack) > 0 {
			x := stack[len(stack)-1]
			stack = stack[:len(stack)-1]
			if mark[x] == gen {
				continue
			}
			mark[x] = gen
			ss := &r.states[x]
			switch ss.kind {
			case sMatch:
				matched = true
			case sSet:
				list = append(list, x)
			case sSplit:
				for i := len(ss.outs) - 1; i >= 0; i-- {
					stack = append(stack, ss.outs[i])
				}
			case sAssert:
				if assertOK(ss.assert, s, pos) {
					stack = append(stack, ss.outs[0])
				}
			}
		}
		return list, matched
	}
	gen = 1
	cur, m := closure(nil, r.start, 0)
	if m {
		return true
	}
	var nxt []int
	for pos := 0; pos < len(s); pos++ {
		gen++
		nxt = nxt[:0]
		c := s[pos]
		for _, x := range cur {
			ss := &r.states[x]
			if ss.set[c] {
				var mm bool
				nxt, mm = closure(nxt, ss.outs[0], pos+1)
				if mm {
					return true
				}
			}
		}
		var mm bool
		nxt, mm = closure(nxt, r.start, pos+1)
		if mm {
			return true
		}
		cur, nxt = nxt, cur
	}
	return false
}
