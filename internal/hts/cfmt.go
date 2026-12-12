package hts

import (
	"math"
	"math/big"
	"strconv"
)

// findings/biogo-sam-float-format.md: biogo's sam package writes the
// shortest round-trip digits; htslib uses %g (f) and kputd (B:f).

// AppendCG appends d formatted like C's printf("%g", d) as the platform's libc
// prints it (macOS libc on darwin, glibc elsewhere; macLibc): precision 6,
// trailing zeros removed, at least two exponent digits, "inf"/"-inf", and
// "nan" for every NaN on macOS, "-nan" for a negative one with glibc.
func AppendCG(dst []byte, d float64) []byte {
	return appendCGPrec(dst, d, 6)
}

func appendCGPrec(dst []byte, d float64, p int) []byte {
	switch {
	case math.IsNaN(d):
		if !macLibc && math.Signbit(d) {
			return append(dst, "-nan"...)
		}
		return append(dst, "nan"...)
	case math.IsInf(d, 1):
		return append(dst, "inf"...)
	case math.IsInf(d, -1):
		return append(dst, "-inf"...)
	case d == 0:
		if math.Signbit(d) {
			return append(dst, "-0"...)
		}
		return append(dst, '0')
	}
	if p == 0 {
		p = 1
	}
	// The exponent X that %e would use with precision p-1.
	e := strconv.AppendFloat(nil, d, 'e', p-1, 64)
	x := 0
	for i := len(e) - 1; i >= 0; i-- {
		if e[i] == 'e' {
			v, _ := strconv.Atoi(string(e[i+1:]))
			x = v
			break
		}
	}
	if x >= -4 && x < p {
		f := strconv.AppendFloat(nil, d, 'f', p-1-x, 64)
		return append(dst, trimFracZeros(f)...)
	}
	// %e style: strip zeros in the mantissa, except that macOS libc keeps
	// them when the value was an exact tie rounded down to even
	// (printf("%g", 1000005.0) gives "1.00000e+06", glibc "1e+06"); glibc
	// always strips them.
	i := 0
	for i < len(e) && e[i] != 'e' {
		i++
	}
	m := e[:i:i]
	if !macLibc || !tieRoundedDown(d, p) {
		m = trimFracZeros(m)
	}
	dst = append(dst, m...)
	return append(dst, e[i:]...)
}

// tieRoundedDown reports whether d lies exactly half-way between two
// p-significant-digit decimals and was rounded towards zero.
func tieRoundedDown(d float64, p int) bool {
	sh := strconv.FormatFloat(math.Abs(d), 'e', -1, 64)
	k := 0
	for k < len(sh) && sh[k] != 'e' {
		k++
	}
	digits := 0
	for _, c := range sh[:k] {
		if c >= '0' && c <= '9' {
			digits++
		}
	}
	if digits != p+1 || sh[k-1] != '5' {
		return false
	}
	var exact, dec big.Rat
	exact.SetFloat64(math.Abs(d))
	if _, ok := dec.SetString(sh); !ok || exact.Cmp(&dec) != 0 {
		return false
	}
	// Exact tie: rounded down when the p-digit mantissa equals the
	// truncated one.
	r := strconv.FormatFloat(math.Abs(d), 'e', p-1, 64)
	return r[:k-1] == sh[:k-1]
}

func trimFracZeros(b []byte) []byte {
	dot := -1
	for i, c := range b {
		if c == '.' {
			dot = i
			break
		}
	}
	if dot < 0 {
		return b
	}
	j := len(b)
	for j > dot+1 && b[j-1] == '0' {
		j--
	}
	if j == dot+1 {
		j = dot
	}
	return b[:j]
}

const dig2r = "00010203040506070809" +
	"10111213141516171819" +
	"20212223242526272829" +
	"30313233343536373839" +
	"40414243444546474849" +
	"50515253545556575859" +
	"60616263646566676869" +
	"70717273747576777879" +
	"80818283848586878889" +
	"90919293949596979899"

// AppendKputd is htslib's kputd (kstring.c): its own "%g" used for B:f
// arrays. Within [0.0001, 999999] it rounds through rint() on a scaled
// integer, which is not always what printf("%g") gives.
func AppendKputd(dst []byte, d float64) []byte {
	if d == 0 {
		if math.Signbit(d) {
			return append(dst, "-0"...)
		}
		return append(dst, '0')
	}
	if d < 0 {
		dst = append(dst, '-')
		d = -d
	}
	if !(d >= 0.0001 && d <= 999999) {
		return AppendCG(dst, d)
	}
	var buf [21]byte
	cp := 20
	var i uint32
	switch {
	case d < 0.001:
		i = uint32(math.RoundToEven(d * 1000000000))
		cp -= 1
	case d < 0.01:
		i = uint32(math.RoundToEven(d * 100000000))
		cp -= 2
	case d < 0.1:
		i = uint32(math.RoundToEven(d * 10000000))
		cp -= 3
	case d < 1:
		i = uint32(math.RoundToEven(d * 1000000))
		cp -= 4
	case d < 10:
		i = uint32(math.RoundToEven(d * 100000))
		cp -= 5
	case d < 100:
		i = uint32(math.RoundToEven(d * 10000))
		cp -= 6
	case d < 1000:
		i = uint32(math.RoundToEven(d * 1000))
		cp -= 7
	case d < 10000:
		i = uint32(math.RoundToEven(d * 100))
		cp -= 8
	case d < 100000:
		i = uint32(math.RoundToEven(d * 10))
		cp -= 9
	default:
		i = uint32(math.RoundToEven(d))
		cp -= 10
	}
	cp -= 2
	copy(buf[cp:], dig2r[2*(i%100):2*(i%100)+2])
	i /= 100
	cp -= 2
	copy(buf[cp:], dig2r[2*(i%100):2*(i%100)+2])
	i /= 100
	cp -= 2
	copy(buf[cp:], dig2r[2*(i%100):2*(i%100)+2])
	if i >= 100 {
		cp--
		buf[cp] = byte('0' + i/100)
	}
	p := 20 - cp
	var ep int
	if p <= 10 {
		ep = cp + 5
		for p < 10 {
			cp--
			buf[cp] = '0'
			p++
		}
		cp--
		buf[cp] = '.'
		cp--
		buf[cp] = '0'
	} else {
		cp--
		xp := cp
		ep = cp + 6
		for p > 10 {
			buf[xp] = buf[xp+1]
			xp++
			p--
		}
		buf[xp] = '.'
	}
	for buf[ep] == '0' && ep > cp {
		ep--
	}
	if buf[ep] != 0 && buf[ep] != '.' {
		ep++
	}
	return append(dst, buf[cp:ep]...)
}
