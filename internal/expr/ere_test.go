package expr

import "testing"

// Results of macOS regcomp(REG_EXTENDED|REG_NOSUB) + regexec (the oracle's
// libc): "E" compile error, "1" match, "0" no match.
func TestEREMacOS(t *testing.T) {
	cases := []struct{ pat, subj, want string }{
		{"abc", "xabcx", "1"}, {"\\d", "5", "0"}, {"\\d", "d", "1"}, {"\\w", "a", "0"},
		{"[[:alpha:]]+", "abc", "1"}, {"a{2}", "aa", "1"}, {"a{", "a{", "1"}, {"*a", "a", "E"},
		{"a|", "b", "E"}, {"()", "x", "1"}, {"(a|)", "b", "E"}, {"\\1", "1", "1"}, {"(a)\\1", "aa", "0"},
		{"[]a]", "]", "1"}, {"[^]a]", "b", "1"}, {"a**", "aa", "E"}, {"+a", "a", "E"},
		{".", "\xc3\xa9", "1"}, {"^.$", "\xc3\xa9", "0"}, {"\\n", "n", "1"}, {"a{,2}", "a", "0"},
		{"a{1,2}{2}", "aa", "E"}, {"[[.a.]]", "a", "1"}, {"[[=a=]]", "a", "1"}, {"[a-]", "-", "1"},
		{"[z-a]", "z", "E"}, {"\\<a", "b a", "0"}, {"a\\", "a", "E"}, {"^*", "*", "E"},
		{"$a", "$a", "0"}, {"(^a)", "a", "1"}, {"", "x", "E"}, {"a)", "a)", "1"},
		{"a{256}", "a", "E"}, {"a{1", "a{1", "E"}, {"a{2,1}", "aa", "E"}, {"({1})", "x", "E"},
		{"[[:<:]]ab", "x ab", "1"}, {"[[:<:]]b", "ab", "0"}, {"b[[:>:]]", "ab c", "1"},
		{"[[:foo:]]", "a", "E"}, {"[[.hyphen.]]", "-", "1"}, {"[[.ab.]]", "a", "E"},
		{"[a-c-e]", "d", "E"}, {"[--a]", "-", "1"}, {"[a", "a", "E"}, {"(a", "a", "E"},
		{"a+?", "a", "E"}, {"[]-a]", "^", "1"}, {"^^", "x", "1"}, {"(^)*", "x", "1"},
		{"[a-[:digit:]]", "5", "E"}, {"$*", "x", "E"}, {"[[:<:]]*", "x", "E"},
		{"[\xe0-\xff]", "\xe9", "1"}, {"[[:alpha:]]", "\xe9", "0"}, {"[\xe9-.]", "a", "E"},
	}
	for _, c := range cases {
		got := "E"
		if re, err := CompileERE([]byte(c.pat)); err == nil {
			got = "0"
			if re.Match([]byte(c.subj)) {
				got = "1"
			}
		}
		if got != c.want {
			t.Errorf("%q on %q: got %s, want %s", c.pat, c.subj, got, c.want)
		}
	}
}
