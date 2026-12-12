//go:build cgo

package expr

import (
	"fmt"
	"math/rand/v2"
	"runtime"
	"sort"
	"strings"
	"testing"

	"github.com/gecube/samtools-go/internal/libctest"
)

// ereTokens are the pieces random patterns are built from: the operators, the
// escapes and bracket forms where regcomp implementations differ, and plain
// bytes. [[:<:]] and [[:>:]] are left out: a branch made only of one of them
// is the one known difference from macOS (ere.go), covered by TestEREMacOS.
var ereTokens = []string{
	"a", "b", "c", "-", "_", " ", ".", "\xe9", "*", "+", "?", "{", "}", "{1}", "{1,2}", "{,2}", "{2,}", "{0}", ",",
	"1", "(", ")", "()", "|", "^", "$", "\\", "\\w", "\\W", "\\s", "\\S", "\\b", "\\B", "\\<", "\\>", "\\`", "\\'",
	"\\d", "\\1", "\\.", "\\{", "\\n", "[", "]", "[abc]", "[^a]", "[]a]", "[a-c]", "[c-a]", "[a-]", "[[:alpha:]]",
	"[[:digit:]]", "[[:space:]]", "[[:foo:]]", "[[.a.]]", "[[.hyphen.]]", "[[=a=]]", "[\\]", "[\\w]", "a{256}",
}

// The engine against this platform's regcomp/regexec. On macOS (the oracle's
// platform, the engine's dialect) every pair must agree. Elsewhere samtools
// uses glibc, whose dialect differs; there the differences are listed by kind
// and the test is skipped (ere.go documents them).
func TestEREAgainstLibc(t *testing.T) {
	r := rand.New(rand.NewPCG(3, 4))
	subjects := "abc -_1.\xe9{}*"
	n, bad := 60000, 0
	kinds := map[string]int{}
	examples := map[string]string{}
	for range n {
		var pb strings.Builder
		for range 1 + r.IntN(6) {
			pb.WriteString(ereTokens[r.IntN(len(ereTokens))])
		}
		var sb strings.Builder
		for range r.IntN(7) {
			sb.WriteByte(subjects[r.IntN(len(subjects))])
		}
		pat, subj := []byte(pb.String()), []byte(sb.String())
		got := "E"
		if re, err := CompileERE(pat); err == nil {
			got = "0"
			if re.Match(subj) {
				got = "1"
			}
		}
		want := libctest.ERE(pat, subj)
		if got == want {
			continue
		}
		bad++
		k := "match differs"
		if got == "E" {
			k = "engine refuses, libc compiles"
		} else if want == "E" {
			k = "engine compiles, libc refuses"
		}
		kinds[k]++
		key := fmt.Sprintf("%s: %q", k, pat)
		if len(examples) < 60 {
			examples[key] = fmt.Sprintf("%q on %q: engine %s, libc %s", pat, subj, got, want)
		}
	}
	if bad == 0 {
		return
	}
	var ex []string
	for _, v := range examples {
		ex = append(ex, v)
	}
	sort.Strings(ex)
	report := fmt.Sprintf("%d of %d pairs differ from %s's regcomp: %v\n  %s", bad, n, runtime.GOOS, kinds, strings.Join(ex, "\n  "))
	if runtime.GOOS == "darwin" {
		t.Error(report)
		return
	}
	t.Skip(report)
}
