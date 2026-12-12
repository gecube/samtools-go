package hts

// macLibc: samtools on macOS prints %g through macOS libc (gdtoa). An exact tie rounded down to even keeps the
// mantissa's trailing zeros in %e style (printf("%g", 1000005.0) is "1.00000e+06"), and every NaN prints as "nan".
const macLibc = true
