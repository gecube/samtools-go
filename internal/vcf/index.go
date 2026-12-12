package vcf

import (
	"bytes"
	"encoding/binary"
	"fmt"
	"io"
	"os"
	"strings"

	"github.com/gecube/samtools-go/internal/hts"
	"github.com/klauspost/compress/gzip"
)

func binMaxpos(minShift, nLvls int) int64 { return int64(1) << (minShift + nLvls*3) }

// adjustCSI is hts_adjust_csi_settings.
func adjustCSI(maxLenIn int64, minShift, nLvls int) (int, int) {
	const maxNLvls = 9
	maxLen := maxLenIn + 256
	if maxLen <= binMaxpos(minShift, maxNLvls) {
		maxpos := binMaxpos(minShift, nLvls)
		for maxLen > maxpos {
			nLvls++
			maxpos *= 8
		}
		return minShift, nLvls
	}
	nLvls = maxNLvls
	maxpos := binMaxpos(minShift, nLvls)
	for maxLen > maxpos {
		minShift++
		maxpos *= 2
	}
	Warnf("[W::hts_adjust_csi_settings] Adjusted min_shift from %d to %d due to longest reference of %d bases.", minShift, minShift, maxLenIn)
	return minShift, nLvls
}

// tbxMeta is the tabix conf for VCF plus the names.
func tbxMeta(names []string) []byte {
	le := binary.LittleEndian
	var m []byte
	for _, v := range []uint32{2, 1, 2, 0, '#', 0} {
		m = le.AppendUint32(m, v)
	}
	l := 0
	for _, n := range names {
		l += len(n) + 1
	}
	m = le.AppendUint32(m, uint32(l))
	for _, n := range names {
		m = append(m, n...)
		m = append(m, 0)
	}
	return m
}

// BuildIndex is bcf_index_build3: a CSI (minShift > 0) or TBI (0) for a BGZF VCF or BCF.
// It returns the uncompressed index bytes.
func BuildIndex(fn string, minShift int) ([]byte, int) {
	r, err := Open(fn)
	if err != nil && r == nil {
		return nil, -2
	}
	defer r.Close()
	if r.Comp != BGZF {
		return nil, -3
	}
	if err != nil {
		return nil, -1
	}
	if r.IsBCF {
		if minShift == 0 {
			Errorf("[E::bcf_index_build3] TBI indices for BCF files are not supported")
			return nil, -1
		}
		h := r.Header
		var maxLen int64
		nids := 0
		for i := range h.Ctgs {
			if h.ctgVals[i] == nil {
				continue
			}
			if maxLen < h.ctgVals[i].Len {
				maxLen = h.ctgVals[i].Len
			}
			nids++
		}
		if maxLen == 0 {
			maxLen = 1<<31 - 1
		}
		ms, nl := adjustCSI(maxLen, minShift, 0)
		idx := hts.NewIndex(nids, r.Tell(), ms, nl)
		var rec Record
		for {
			ok, err := r.Read(&rec)
			if err != nil {
				return nil, -1
			}
			if !ok {
				break
			}
			if e := idx.Push(rec.Rid, rec.Pos, rec.Pos+rec.Rlen, r.Tell(), true); e != nil {
				return nil, -1
			}
		}
		idx.Finish(r.Tell())
		return idx.AppendCSI(nil, nil), 0
	}
	// VCF: tbx_index
	fmtCSI := minShift > 0
	nLvls := 5
	if fmtCSI {
		nLvls = (31 - minShift + 2) / 3
	} else {
		minShift = 14
	}
	var maxRefLen int64
	for _, hr := range r.Header.Hrecs {
		if hr.Key != "contig" {
			continue
		}
		line := string(hr.format(true))
		if i := strings.Index(line[8:], "length"); i >= 0 {
			p := line[8+i+6:]
			p = strings.TrimLeft(p, " =")
			v, _ := strtoll(p)
			if maxRefLen < v {
				maxRefLen = v
			}
		}
	}
	lastOff := r.Tell()
	var idx *hts.Index
	tids := map[string]int{}
	var names []string
	first := true
	for {
		line, err := r.ReadLine()
		if err != nil {
			return nil, -1
		}
		if line == nil {
			break
		}
		if len(line) > 0 && line[0] == '#' {
			lastOff = r.Tell()
			continue
		}
		if first {
			if fmtCSI {
				if maxRefLen > 0 {
					minShift, nLvls = adjustCSI(maxRefLen, minShift, nLvls)
				} else {
					const maxN = 9
					switch {
					case minShift < 10:
						nLvls = maxN
					case minShift < 25:
						nLvls = maxN - (minShift-10)/3
					default:
						nLvls = 4
					}
				}
			}
			idx = hts.NewIndex(0, lastOff, minShift, nLvls)
			first = false
		}
		name, beg, end, ok := tbxParse(line)
		if !ok {
			return nil, -1
		}
		tid, seen := tids[name]
		if !seen {
			tid = len(names)
			tids[name] = tid
			names = append(names, name)
		}
		if e := idx.Push(tid, beg, end, r.Tell(), true); e != nil {
			return nil, -1
		}
	}
	if idx == nil {
		idx = hts.NewIndex(0, lastOff, minShift, nLvls)
	}
	idx.Finish(r.Tell())
	meta := tbxMeta(names)
	if fmtCSI {
		return idx.AppendCSI(nil, meta), 0
	}
	return idx.AppendTBI(nil, meta), 0
}

// tbxParse is tbx_parse1 for the VCF preset: name, 0-based begin, end.
func tbxParse(line []byte) (string, int64, int64, bool) {
	var name string
	beg, end := int64(-1), int64(-1)
	gotName := false
	alcnt := 0
	useSvlen, getlen := false, false
	svl := map[int]bool{}
	var reflen, svlen, fmtlen int64
	lenpos := -1
	id := 1
	b := 0
	for i := 0; i <= len(line); i++ {
		if i < len(line) && line[i] != '\t' {
			continue
		}
		f := line[b:i]
		switch {
		case id == 1:
			name, gotName = string(f), true
		case id == 2:
			v, n := strtoll(string(f))
			if n == 0 {
				return "", 0, 0, false
			}
			beg = v
			end = beg
			beg--
			if beg < 0 {
				Warnf("[W::tbx_parse1] Coordinate <= 0 detected. Did you forget to use the -0 option?")
				beg = 0
			}
			if end < 1 {
				end = 1
			}
		case id == 4:
			if b < i {
				end = beg + int64(i-b)
			}
			alcnt++
			reflen = int64(i - b)
		case id == 5:
			for _, a := range bytes.Split(f, []byte(",")) {
				alcnt++
				if alcnt > 65535 {
					break
				}
				s := string(a)
				if svlenOnRef(s) {
					svl[alcnt-1] = true
					useSvlen = true
				} else if s == "<*>" || s == "<NON_REF>" {
					getlen = true
				}
			}
		case id == 8:
			s := string(f)
			if p := infoValue(s, "END="); p >= 0 && p < len(s) && s[p] != '.' {
				v, _ := strtoll(s[p:])
				if v <= beg {
					warnOnce("tbxend", "[W::tbx_parse1] VCF INFO/END=%d is smaller than POS at %s:%d\nThis tag will be ignored. Note: only one invalid END tag will be reported.", v, name, beg)
				} else {
					end = v
				}
			}
			if p := infoValue(s, "SVLEN="); p >= 0 {
				d := 1
				rest := s[p:]
				for d < alcnt {
					var tmp int64
					if useSvlen && svl[d] {
						tmp, _ = strtoll(rest)
						if tmp < 0 {
							tmp = -tmp
						}
					} else {
						tmp = 1
					}
					if svlen < tmp {
						svlen = tmp
					}
					c := strings.IndexByte(rest, ',')
					d++
					if c < 0 {
						break
					}
					rest = rest[c+1:]
				}
			}
		case getlen && id == 9:
			for k, key := range strings.Split(string(f), ":") {
				if key == "LEN" {
					lenpos = k
					break
				}
			}
		case id > 9 && getlen && lenpos != -1:
			parts := strings.Split(string(f), ":")
			var tmp int64
			if lenpos < len(parts) {
				tmp = atoll(parts[lenpos])
			}
			if fmtlen < tmp {
				fmtlen = tmp
			}
		}
		if getlen && id == 9 && lenpos == -1 {
			// LEN not in FORMAT: stop scanning the samples (break out of the loop)
			b = i + 1
			id++
			break
		}
		b = i + 1
		id++
	}
	tmp := reflen
	if tmp < svlen {
		tmp = svlen
	}
	if tmp < fmtlen {
		tmp = fmtlen
	}
	tmp += beg
	if end < tmp {
		end = tmp
	}
	if !gotName || beg < 0 || end < 0 {
		return "", 0, 0, false
	}
	return name, beg, end, true
}

func atoll(s string) int64 { v, _ := strtoll(s); return v }

// infoValue finds "KEY=" at the start of INFO or after ';' (strstr semantics of tbx_parse1).
func infoValue(s, key string) int {
	i := strings.Index(s, key)
	if i < 0 {
		return -1
	}
	if i == 0 {
		return len(key)
	}
	j := strings.Index(s, ";"+key)
	if j < 0 {
		return -1
	}
	return j + 1 + len(key)
}

// WriteIndexFile writes index bytes BGZF-compressed (hts_idx_save_as).
func WriteIndexFile(path string, data []byte) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	w := hts.NewBGZFWriter(f, -1, 0)
	if _, err := w.Write(data); err != nil {
		f.Close()
		return err
	}
	if err := w.Close(); err != nil {
		f.Close()
		return err
	}
	return f.Close()
}

// LoadIndex reads a CSI/TBI index (gzip/BGZF compressed).
func LoadIndex(path string) (*hts.Loaded, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	zr, err := gzip.NewReader(f)
	if err != nil {
		return nil, err
	}
	b, err := io.ReadAll(zr)
	if err != nil {
		return nil, err
	}
	return hts.LoadCSITBI(b)
}

// FindIndex returns the index path for a VCF/BCF file (bcf_index_load / tbx_index_load order).
func FindIndex(fn string, isBCF bool) (string, error) {
	cands := []string{fn + ".csi", fn + ".tbi"}
	if !isBCF {
		cands = []string{fn + ".tbi", fn + ".csi"}
	}
	for _, c := range cands {
		if st, err := os.Stat(c); err == nil && !st.IsDir() {
			return c, nil
		}
	}
	return "", fmt.Errorf("no index")
}

// TbxNames returns the sequence names of a tabix meta block.
func TbxNames(meta []byte) []string {
	if len(meta) < 28 {
		return nil
	}
	l := int(binary.LittleEndian.Uint32(meta[24:]))
	if 28+l > len(meta) {
		return nil
	}
	var out []string
	for _, n := range bytes.Split(meta[28:28+l], []byte{0}) {
		if len(n) > 0 {
			out = append(out, string(n))
		}
	}
	return out
}
