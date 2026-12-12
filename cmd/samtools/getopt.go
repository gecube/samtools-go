package main

import "strings"

// A small getopt_long: short options string ("ab:c"), long options, GNU
// argument permutation, "--name=value", unique-prefix long names, "--".

const (
	noArg  = 0
	reqArg = 1
)

type longOpt struct {
	name   string
	hasArg int
	val    int // returned code
}

type opt struct {
	code int    // option code; '?' for an error
	arg  string // argument
	bad  string // offending text for errors
}

// getopt parses args (without the command name). It returns the options in
// order and the remaining operands.
func getopt(args []string, short string, long []longOpt) ([]opt, []string) {
	var opts []opt
	var operands []string
	shortArg := func(c byte) (bool, bool) {
		i := strings.IndexByte(short, c)
		if i < 0 || c == ':' {
			return false, false
		}
		return true, i+1 < len(short) && short[i+1] == ':'
	}
	for i := 0; i < len(args); i++ {
		a := args[i]
		switch {
		case a == "--":
			operands = append(operands, args[i+1:]...)
			return opts, operands
		case strings.HasPrefix(a, "--"):
			name, val, hasVal := strings.Cut(a[2:], "=")
			var match *longOpt
			exact := false
			n := 0
			for j := range long {
				if long[j].name == name {
					match, exact = &long[j], true
					break
				}
				if strings.HasPrefix(long[j].name, name) {
					if match == nil || match.val != long[j].val || match.hasArg != long[j].hasArg {
						n++
					}
					if match == nil {
						match = &long[j]
					}
				}
			}
			if match == nil || (!exact && n > 1) {
				opts = append(opts, opt{code: '?', bad: a})
				continue
			}
			o := opt{code: match.val}
			if match.hasArg == reqArg {
				if hasVal {
					o.arg = val
				} else if i+1 < len(args) {
					i++
					o.arg = args[i]
				} else {
					opts = append(opts, opt{code: '?', bad: a})
					continue
				}
			} else if hasVal {
				opts = append(opts, opt{code: '?', bad: a})
				continue
			}
			opts = append(opts, o)
		case len(a) > 1 && a[0] == '-':
			for k := 1; k < len(a); k++ {
				ok, needs := shortArg(a[k])
				if !ok {
					opts = append(opts, opt{code: '?', bad: "-" + string(a[k])})
					continue
				}
				if needs {
					if k+1 < len(a) {
						opts = append(opts, opt{code: int(a[k]), arg: a[k+1:]})
					} else if i+1 < len(args) {
						i++
						opts = append(opts, opt{code: int(a[k]), arg: args[i]})
					} else {
						opts = append(opts, opt{code: '?', bad: "-" + string(a[k])})
					}
					break
				}
				opts = append(opts, opt{code: int(a[k])})
			}
		default:
			operands = append(operands, a)
		}
	}
	return opts, operands
}
