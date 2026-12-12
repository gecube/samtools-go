//go:build cgo

package hts

import (
	"math"
	"math/rand/v2"
	"testing"

	"github.com/gecube/samtools-go/internal/libctest"
)

// AppendCG against this platform's own printf("%g"), which is what samtools
// prints with here: exact ties at the sixth digit (where macOS and glibc
// differ), float32 values (SAM f tags), random bit patterns (NaN payloads and
// signs included) and binary fractions.
func TestCFormatAgainstLibc(t *testing.T) {
	r := rand.New(rand.NewPCG(1, 2))
	vals := []float64{math.NaN(), math.Copysign(math.NaN(), -1), math.Inf(1), math.Inf(-1), 0, math.Copysign(0, -1)}
	for range 40000 {
		k := int64(r.IntN(900_000) + 100_000)
		vals = append(vals, float64(k*10+5), -float64(k*10+5), float64(k*100+50), float64(k*10+5)/1024)
		vals = append(vals, float64(math.Float32frombits(r.Uint32())), math.Float64frombits(r.Uint64()))
		vals = append(vals, float64(r.IntN(2_000_000))/float64(int(1)<<r.IntN(24)))
	}
	bad := 0
	for _, d := range vals {
		if got, want := string(AppendCG(nil, d)), libctest.G(d); got != want {
			if bad < 20 {
				t.Errorf("%%g(%v, bits %016x) = %q, libc %q", d, math.Float64bits(d), got, want)
			}
			bad++
		}
	}
	if bad > 0 {
		t.Errorf("%d of %d values differ from libc", bad, len(vals))
	}
}
