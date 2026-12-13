// Command samtools is a Go port of a subset of samtools 1.25 (view, index,
// idxstats, flagstat, quickcheck) whose output matches the C tool.
package main

import (
	"fmt"
	"os"
	"strings"
)

// atExit runs before the process exits normally (the pprof build's profile writers).
var atExit []func()

func main() {
	code := run(os.Args[1:])
	for _, f := range atExit {
		f()
	}
	os.Exit(code)
}

func run(args []string) int {
	if len(args) == 0 {
		fmt.Fprint(os.Stderr, "\nProgram: samtools (Tools for alignments in the SAM format)\nVersion: 1.25 (Go port)\n\nUsage:   samtools <command> [options]\n\nCommands: view index idxstats flagstat quickcheck\n")
		return 1
	}
	switch args[0] {
	case "view":
		return mainView(args[1:])
	case "index":
		return mainIndex(args[1:])
	case "idxstats":
		return mainIdxstats(args[1:])
	case "flagstat", "flagstats":
		return mainFlagstat(args[1:])
	case "quickcheck":
		return mainQuickcheck(args[1:])
	case "faidx":
		return mainFaidx(args[1:])
	case "sort":
		return mainSort(args[1:])
	case "merge":
		return mainMerge(args[1:])
	case "cat":
		return mainCat(args[1:])
	case "reheader":
		return mainReheader(args[1:])
	case "fixmate":
		return mainFixmate(args[1:])
	case "collate":
		return mainCollate(args[1:])
	case "fastq", "fasta", "bam2fq":
		return mainFastq(args[0], args[1:])
	case "import":
		return mainImport(args[1:])
	case "markdup":
		return mainMarkdup(args[1:])
	case "version", "--version":
		fmt.Println("samtools 1.25 (Go port)")
		return 0
	}
	fmt.Fprintf(os.Stderr, "[main] unrecognized command '%s'\n", args[0])
	return 1
}

// printError is samtools' print_error.
func printError(sub, format string, a ...any) {
	fmt.Fprintf(os.Stderr, "samtools %s: %s\n", sub, fmt.Sprintf(format, a...))
}

// strtol parses like C strtol(s, &end, base) and returns the value and the
// number of bytes consumed (0 when no conversion), with errno-style range
// failure reported by ok=false.
func strtol(s string, base int) (v int64, n int, ok bool) {
	i := 0
	for i < len(s) && (s[i] == ' ' || (s[i] >= '\t' && s[i] <= '\r')) {
		i++
	}
	neg := false
	if i < len(s) && (s[i] == '+' || s[i] == '-') {
		neg = s[i] == '-'
		i++
	}
	if (base == 0 || base == 16) && i+1 < len(s) && s[i] == '0' && (s[i+1] == 'x' || s[i+1] == 'X') && i+2 < len(s) && isHex(s[i+2]) {
		i += 2
		base = 16
	} else if base == 0 && i < len(s) && s[i] == '0' {
		base = 8
	} else if base == 0 {
		base = 10
	}
	digStart := i
	var u uint64
	over := false
	for i < len(s) {
		d := digitVal(s[i])
		if d < 0 || d >= base {
			break
		}
		if u > (1<<63)/uint64(base) {
			over = true
		} else {
			u = u*uint64(base) + uint64(d)
			if u > 1<<63 {
				over = true
			}
		}
		i++
	}
	if i == digStart {
		return 0, 0, true // no conversion
	}
	ok = true
	if neg {
		if over || u > 1<<63 {
			return -1 << 63, i, false
		}
		return -int64(u), i, true
	}
	if over || u > 1<<63-1 {
		return 1<<63 - 1, i, false
	}
	return int64(u), i, ok
}

func isHex(c byte) bool { return digitVal(c) >= 0 && digitVal(c) < 16 }

func digitVal(c byte) int {
	switch {
	case c >= '0' && c <= '9':
		return int(c - '0')
	case c >= 'a' && c <= 'z':
		return int(c-'a') + 10
	case c >= 'A' && c <= 'Z':
		return int(c-'A') + 10
	}
	return -1
}

// parseIntValue is samtools' parse_int_value.
func parseIntValue(s string) (int, bool) {
	v, n, ok := strtol(s, 10)
	if n == 0 || n != len(s) || !ok || v < -1<<31 || v > 1<<31-1 {
		return 0, false
	}
	return int(v), true
}

// str2flag is htslib's bam_str2flag.
func str2flag(s string) int {
	v, n, _ := strtol(s, 0)
	if n > 0 {
		return int(int32(v))
	}
	names := map[string]int{"PAIRED": 0x1, "PROPER_PAIR": 0x2, "UNMAP": 0x4, "MUNMAP": 0x8,
		"REVERSE": 0x10, "MREVERSE": 0x20, "READ1": 0x40, "READ2": 0x80, "SECONDARY": 0x100,
		"QCFAIL": 0x200, "DUP": 0x400, "SUPPLEMENTARY": 0x800}
	order := []string{"PAIRED", "PROPER_PAIR", "UNMAP", "MUNMAP", "REVERSE", "MREVERSE", "READ1",
		"READ2", "SECONDARY", "QCFAIL", "DUP", "SUPPLEMENTARY"}
	flag := 0
	if s == "" {
		return 0
	}
	for _, tok := range strings.Split(s, ",") {
		found := false
		// STRNCMP: strncasecmp over the token length and equal lengths.
		for _, name := range order {
			if strings.EqualFold(name, tok) {
				flag |= names[name]
				found = true
				break
			}
		}
		if !found {
			return -1
		}
	}
	return flag
}

// threadsArg parses -@.
func threadsArg(s string) (int, bool) {
	return parseIntValue(s)
}
