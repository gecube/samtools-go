//go:build !darwin

package hts

// macLibc: elsewhere samtools prints %g through glibc, which always strips the trailing zeros and prints a NaN whose
// sign bit is set as "-nan".
const macLibc = false
