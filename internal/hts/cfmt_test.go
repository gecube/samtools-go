package hts

import (
	"math"
	"testing"
)

// Expected strings are the oracle's (samtools 1.25 / libhts on macOS):
// printf("%g") and kputd.
func TestCFormat(t *testing.T) {
	cases := []struct {
		in        float64
		g, kputd string
	}{
		{7608205, "7.60820e+06", "7.60820e+06"}, // exact tie rounded down: macOS keeps the zero
		{1000105, "1.00010e+06", "1.00010e+06"},
		{1000095, "1.0001e+06", "1.0001e+06"}, // tie rounded up: zeros stripped
		{1200000.5, "1.2e+06", "1.2e+06"},
		{123456.5, "123456", "123456"},
		{2.5, "2.5", "2.5"},
		{0.00012345650000000001, "0.000123457", "0.000123457"},
		{9.094992492464371e-07, "9.09499e-07", "9.09499e-07"},
		{float64(float32(123456.7)), "123457", "123457"},
		{float64(float32(3.14159265)), "3.14159", "3.14159"},
		{float64(float32(0.1)), "0.1", "0.1"},
		{1e-05, "1e-05", "1e-05"},
		{0.0001, "0.0001", "0.0001"},
		{100000, "100000", "100000"},
		{math.Copysign(0, -1), "-0", "-0"},
		{math.Inf(1), "inf", "inf"},
		{math.Inf(-1), "-inf", "-inf"},
		{math.NaN(), "nan", "nan"},
	}
	for _, c := range cases {
		if got := string(AppendCG(nil, c.in)); got != c.g {
			t.Errorf("%%g(%v) = %q, want %q", c.in, got, c.g)
		}
		if got := string(AppendKputd(nil, c.in)); got != c.kputd {
			t.Errorf("kputd(%v) = %q, want %q", c.in, got, c.kputd)
		}
	}
}

func TestReg2Bin(t *testing.T) {
	for _, c := range []struct {
		beg, end int64
		bin      int
	}{{0, 1, 4681}, {16383, 16385, 585}, {0, 1 << 29, 0}, {20000, 20010, 4682}} {
		if got := Reg2Bin(c.beg, c.end, 14, 5); got != c.bin {
			t.Errorf("reg2bin(%d,%d) = %d, want %d", c.beg, c.end, got, c.bin)
		}
	}
}
