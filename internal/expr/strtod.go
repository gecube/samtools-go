package expr

import (
	"math"
	"strconv"
)

func isCSpace(c byte) bool { return c == ' ' || (c >= '\t' && c <= '\r') }
func isDigitC(c byte) bool { return c >= '0' && c <= '9' }
func isHexC(c byte) bool {
	return isDigitC(c) || (c >= 'a' && c <= 'f') || (c >= 'A' && c <= 'F')
}

// Strtod is C's strtod(s+pos, &end) in the C locale (which is also what
// htslib's hts_str2dbl returns: its fast path gives the same value and end).
// It returns the value and the end position; end == pos when nothing was
// converted.
func Strtod(s string, pos int) (float64, int) {
	at := func(i int) byte {
		if i < len(s) {
			return s[i]
		}
		return 0
	}
	i := pos
	for isCSpace(at(i)) {
		i++
	}
	neg := false
	if c := at(i); c == '+' || c == '-' {
		neg = c == '-'
		i++
	}
	sign := func(v float64) float64 {
		if neg {
			return -v
		}
		return v
	}
	// Case-insensitive prefix (p is lower-case letters; c|0x20 lower-cases a letter and maps no other byte to one).
	fold := func(p string) bool {
		if len(s)-i < len(p) {
			return false
		}
		for k := 0; k < len(p); k++ {
			if s[i+k]|0x20 != p[k] {
				return false
			}
		}
		return true
	}
	switch {
	case fold("infinity"):
		return sign(math.Inf(1)), i + 8
	case fold("inf"):
		return sign(math.Inf(1)), i + 3
	case fold("nan"):
		j := i + 3
		if at(j) == '(' {
			k := j + 1
			for c := at(k); isDigitC(c) || (c|0x20 >= 'a' && c|0x20 <= 'z') || c == '_'; c = at(k) {
				k++
			}
			if at(k) == ')' {
				j = k + 1
			}
		}
		return math.NaN(), j
	}
	// Hexadecimal: 0x, at least one hex digit (possibly after the point).
	if at(i) == '0' && (at(i+1) == 'x' || at(i+1) == 'X') &&
		(isHexC(at(i+2)) || (at(i+2) == '.' && isHexC(at(i+3)))) {
		j := i + 2
		mant := []byte{}
		for isHexC(at(j)) {
			mant = append(mant, at(j))
			j++
		}
		if at(j) == '.' {
			mant = append(mant, '.')
			j++
			for isHexC(at(j)) {
				mant = append(mant, at(j))
				j++
			}
		}
		exp := "0"
		if c := at(j); c == 'p' || c == 'P' {
			k := j + 1
			if at(k) == '+' || at(k) == '-' {
				k++
			}
			if isDigitC(at(k)) {
				for isDigitC(at(k)) {
					k++
				}
				exp = s[j+1 : k]
				j = k
			}
		}
		if mant[0] == '.' {
			mant = append([]byte{'0'}, mant...)
		}
		v, err := strconv.ParseFloat("0x"+string(mant)+"p"+exp, 64)
		if err != nil && !math.IsInf(v, 0) && v != 0 {
			return 0, pos
		}
		return sign(v), j
	}
	// Decimal.
	j := i
	digits := 0
	for isDigitC(at(j)) {
		j++
		digits++
	}
	if at(j) == '.' {
		k := j + 1
		for isDigitC(at(k)) {
			k++
			digits++
		}
		if digits > 0 {
			j = k
		}
	}
	if digits == 0 {
		return 0, pos
	}
	if c := at(j); c == 'e' || c == 'E' {
		k := j + 1
		if at(k) == '+' || at(k) == '-' {
			k++
		}
		if isDigitC(at(k)) {
			for isDigitC(at(k)) {
				k++
			}
			j = k
		}
	}
	v, _ := strconv.ParseFloat(s[i:j], 64)
	return sign(v), j
}
