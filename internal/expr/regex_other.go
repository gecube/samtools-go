//go:build !darwin

package expr

// gnuRegex: elsewhere samtools compiles =~ patterns with glibc's regcomp.
const gnuRegex = true
