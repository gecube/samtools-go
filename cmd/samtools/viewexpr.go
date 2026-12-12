package main

import (
	"github.com/gecube/hts-ports/go/internal/expr"
	"github.com/gecube/hts-ports/go/internal/hts"
)

// compileViewFilter is hts_filter_init for view -e. As in htslib it never
// fails: the expression is parsed while each record is evaluated, so a
// syntax error shows up as an error on the first record (sam_passes_filter
// returns -1, view stops with "error reading file" and exit 1, after the
// records already written).
func compileViewFilter(s string) (viewFilter, error) {
	f := expr.New(s)
	var res expr.Val
	return func(h *hts.Header, b *hts.Record) int {
		sym := func(str string, pos int, v *expr.Val) (int, bool) {
			return h.ExprSym(b, str, pos, v)
		}
		if !f.Eval(sym, &res) {
			hts.Errorf("sam_passes_filter] Couldn't process filter expression")
			return -1
		}
		if res.IsTrue {
			return 1
		}
		return 0
	}, nil
}
