package vcf

import (
	"bufio"
	"compress/gzip"
	"fmt"
	"io"
	"os"
	"sort"
	"strconv"
	"strings"
)

// Region is a 0-based inclusive interval on a named sequence.
type Region struct {
	Beg, End int64
}

// Regions is bcf_sr_regions_t: per sequence (in order of first appearance)
// sorted, merged intervals.
type Regions struct {
	Names []string
	Regs  map[string][]Region
}

const maxCsiCoor = int64(1)<<44 - 1

func (rs *Regions) add(chr string, from, to int64) {
	if rs.Regs == nil {
		rs.Regs = map[string][]Region{}
	}
	var b, e int64
	if from == -1 && to == -1 {
		b, e = 0, maxCsiCoor-1
	} else {
		b, e = from-1, to-1
	}
	if _, ok := rs.Regs[chr]; !ok {
		rs.Names = append(rs.Names, chr)
		rs.Regs[chr] = nil
	}
	rs.Regs[chr] = append(rs.Regs[chr], Region{b, e})
}

// sortMerge is _regions_sort_and_merge.
func (rs *Regions) sortMerge() {
	for _, n := range rs.Names {
		r := rs.Regs[n]
		sort.SliceStable(r, func(i, j int) bool {
			if r[i].Beg != r[j].Beg {
				return r[i].Beg < r[j].Beg
			}
			return r[i].End > r[j].End
		})
		var out []Region
		for _, x := range r {
			if len(out) > 0 && x.Beg <= out[len(out)-1].End {
				if x.End > out[len(out)-1].End {
					out[len(out)-1].End = x.End
				}
				continue
			}
			out = append(out, x)
		}
		rs.Regs[n] = out
	}
}

// parseDecimal is hts_parse_decimal (digits, commas ignored, k/M/G suffixes).
func parseDecimal(s string) (int64, int) {
	i := 0
	for i < len(s) && (s[i] == ' ' || s[i] == '\t') {
		i++
	}
	neg := false
	if i < len(s) && (s[i] == '-' || s[i] == '+') {
		neg = s[i] == '-'
		i++
	}
	start := i
	var n int64
	digits := 0
	for i < len(s) && (s[i] >= '0' && s[i] <= '9' || s[i] == ',' && i+1 < len(s) && s[i+1] >= '0' && s[i+1] <= '9' && digits > 0) {
		if s[i] != ',' {
			n = n*10 + int64(s[i]-'0')
			digits++
		}
		i++
	}
	frac, nfrac := int64(0), 0
	if i < len(s) && s[i] == '.' {
		i++
		for i < len(s) && s[i] >= '0' && s[i] <= '9' {
			frac = frac*10 + int64(s[i]-'0')
			nfrac++
			i++
		}
	}
	if digits == 0 && nfrac == 0 {
		return 0, 0
	}
	_ = start
	mult := int64(1)
	if i < len(s) {
		switch s[i] {
		case 'k', 'K':
			mult = 1000
			i++
		case 'm', 'M':
			mult = 1000000
			i++
		case 'g', 'G':
			mult = 1000000000
			i++
		}
	}
	v := n * mult
	if nfrac > 0 {
		p := int64(1)
		for k := 0; k < nfrac; k++ {
			p *= 10
		}
		v += frac * mult / p
	}
	if neg {
		v = -v
	}
	return v, i
}

// ParseRegionString is _regions_init_string: "chr", "chr:beg", "chr:beg-end", "{name}:..." joined by commas.
func ParseRegionString(s string) (*Regions, error) {
	rs := &Regions{Regs: map[string][]Region{}}
	i := 0
	for i < len(s) {
		var name string
		if s[i] == '{' {
			j := strings.IndexByte(s[i:], '}')
			if j < 0 {
				return nil, fmt.Errorf("bad region")
			}
			name = s[i+1 : i+j]
			i += j + 1
		} else {
			j := i
			for j < len(s) && s[j] != ',' && s[j] != ':' {
				j++
			}
			name = s[i:j]
			i = j
		}
		from, to := int64(-1), int64(-1)
		if i < len(s) && s[i] == ':' {
			i++
			v, n := parseDecimal(s[i:])
			if n == 0 {
				return nil, fmt.Errorf("Could not parse the region(s): %s", s)
			}
			from, to = v, maxCsiCoor
			i += n
			if i < len(s) && s[i] == '-' {
				i++
				if i < len(s) && s[i] != ',' {
					v, n = parseDecimal(s[i:])
					if n == 0 {
						return nil, fmt.Errorf("Could not parse the region(s): %s", s)
					}
					to = v
					i += n
				}
			} else {
				to = from
			}
			if from < 1 {
				from = 1
			}
		}
		if i < len(s) && s[i] != ',' {
			return nil, fmt.Errorf("Could not parse the region(s): %s", s)
		}
		if name != "" {
			rs.add(name, from, to)
		}
		if i < len(s) {
			i++
		}
	}
	rs.sortMerge()
	return rs, nil
}

// parseRegionLine is _regions_parse_line for columns ichr=0, ifrom, ito.
func parseRegionLine(line string, ifrom, ito int) (chr string, from, to int64, ret int) {
	if strings.HasPrefix(line, "#") {
		return "", 0, 0, 0
	}
	cols := strings.Split(line, "\t")
	k, l := ifrom, ito
	if k > l {
		k, l = l, k
	}
	if len(cols) <= k || len(cols) <= l || (len(cols) == 1 && cols[0] == "") {
		return "", 0, 0, -1
	}
	num := func(c string) (int64, bool) {
		v, n := parseDecimal(c)
		return v, n > 0 && n == len(c)
	}
	if k == l {
		v, ok := num(cols[k])
		if !ok {
			return "", 0, 0, -1
		}
		from, to = v, v
	} else {
		v1, ok1 := num(cols[k])
		v2, ok2 := num(cols[l])
		if !ok1 || !ok2 {
			return "", 0, 0, -1
		}
		from, to = v1, v2
	}
	return cols[0], from, to, 1
}

// ReadRegionFile is bcf_sr_regions_init for a file (columns 1,2[,3], .bed 0-based).
func ReadRegionFile(path string) (*Regions, error) {
	f, err := os.Open(path)
	if err != nil {
		Errorf("[E::bcf_sr_regions_init] Could not open file: %s", path)
		return nil, err
	}
	defer f.Close()
	var src io.Reader = f
	br := bufio.NewReader(f)
	if b, _ := br.Peek(2); len(b) == 2 && b[0] == 0x1f && b[1] == 0x8b {
		zr, err := gzip.NewReader(br)
		if err != nil {
			return nil, err
		}
		src = zr
	} else {
		src = br
	}
	low := strings.ToLower(path)
	isBed := strings.HasSuffix(low, ".bed") || strings.HasSuffix(low, ".bed.gz")
	rs := &Regions{Regs: map[string][]Region{}}
	sc := bufio.NewScanner(src)
	sc.Buffer(make([]byte, 1<<20), 1<<30)
	ito := -2
	n := 0
	for sc.Scan() {
		line := strings.TrimSuffix(sc.Text(), "\r")
		if line == "" {
			break // hts_getline returns 0 for an empty line: the loop stops
		}
		n++
		a := ito
		if a < 0 {
			a = -a
		}
		chr, from, to, ret := parseRegionLine(line, 1, a)
		if ret < 0 {
			if ito < 0 {
				chr, from, to, ret = parseRegionLine(line, 1, 1)
			}
			if ret < 0 {
				Errorf("[E::bcf_sr_regions_init] Could not parse %d-th line of file %s, using the columns %d,%d[,%d]", n, path, 1, 2, ito+1)
				return nil, fmt.Errorf("regions")
			}
			ito = 1
		} else if ito < 0 {
			ito = -ito
		}
		if ret == 0 {
			continue
		}
		if isBed {
			from++
		}
		rs.add(chr, from, to)
	}
	if len(rs.Names) == 0 {
		return nil, fmt.Errorf("empty regions")
	}
	rs.sortMerge()
	return rs, nil
}

// Overlaps reports whether [beg,end] (0-based inclusive) overlaps a region of chr.
func (rs *Regions) Overlaps(chr string, beg, end int64) bool {
	r := rs.Regs[chr]
	i := sort.Search(len(r), func(i int) bool { return r[i].End >= beg })
	return i < len(r) && r[i].Beg <= end
}

// Has reports whether chr has regions.
func (rs *Regions) Has(chr string) bool { _, ok := rs.Regs[chr]; return ok }

func itoa(v int64) string { return strconv.FormatInt(v, 10) }
