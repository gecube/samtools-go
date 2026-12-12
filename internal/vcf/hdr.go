// Package vcf ports htslib's vcf.c (header, VCF parse/format, BCF records)
// as bcftools 1.25 uses it. Records are kept as htslib keeps them: BCF-typed
// "shared" and "indiv" byte blocks, so text output, BCF output and typing
// follow htslib's encoding exactly.
package vcf

import (
	"bytes"
	"fmt"
	"strconv"
	"strings"
)

// Header line types (BCF_HL_*).
const (
	HlFlt  = 0
	HlInfo = 1
	HlFmt  = 2
	HlCtg  = 3
	HlStr  = 4
	HlGen  = 5
)

// Value types (BCF_HT_*) and lengths (BCF_VL_*).
const (
	HtFlag = 0
	HtInt  = 1
	HtReal = 2
	HtStr  = 3
	HtLong = HtInt | 0x100

	VlFixed = 0
	VlVar   = 1
	VlA     = 2
	VlG     = 3
	VlR     = 4
	VlP     = 5
	VlLA    = 6
	VlLG    = 7
	VlLR    = 8
	VlM     = 9
)

// Hrec is bcf_hrec_t.
type Hrec struct {
	Type  int
	Key   string
	Value string // generic lines only (HasValue)
	Keys  []string
	Vals  []string
	// Generic lines ("##key=value") have a value; structured ones keys.
	HasValue bool
}

func (h *Hrec) FindKey(k string) int {
	for i, x := range h.Keys {
		if x == k {
			return i
		}
	}
	return -1
}

func (h *Hrec) setType() {
	switch {
	case h.Key == "contig":
		h.Type = HlCtg
	case h.Key == "INFO":
		h.Type = HlInfo
	case h.Key == "FILTER":
		h.Type = HlFlt
	case h.Key == "FORMAT":
		h.Type = HlFmt
	case len(h.Keys) > 0:
		h.Type = HlStr
	default:
		h.Type = HlGen
	}
}

func (h *Hrec) Clone() *Hrec {
	c := *h
	c.Keys = append([]string(nil), h.Keys...)
	c.Vals = append([]string(nil), h.Vals...)
	return &c
}

// IdInfo is bcf_idinfo_t: info[BCF_HL_*] (type/length/number word), hrecs, id.
type IdInfo struct {
	Info [3]uint32 // FLT, INFO, FMT; for contigs Info[0] is the length
	Len  int64
	Hrec [3]*Hrec
	ID   int
}

// Undefined info word (htslib bcf_idinfo_def: info 15 = no line of this type).
const infoUndef = 15

func newIdInfo() *IdInfo { return &IdInfo{Info: [3]uint32{infoUndef, infoUndef, infoUndef}, ID: -1} }

// Header is bcf_hdr_t (with its aux: version and the generic-line dictionary).
type Header struct {
	Hrecs   []*Hrec
	idDict  map[string]*IdInfo // BCF_DT_ID
	ctgDict map[string]*IdInfo // BCF_DT_CTG
	IDs     []string           // id -> key (h->id[BCF_DT_ID]); "" for a hole
	idVals  []*IdInfo
	Ctgs    []string
	ctgVals []*IdInfo
	Samples []string
	sampIdx map[string]int
	gen     map[string]bool // "##key=value" and "##key=<ID=x>" already present
	Version int
}

// VCF versions as htslib numbers them (VCF4x).
const (
	VCF41 = 0x040001
	VCF42 = 0x040002
	VCF43 = 0x040003
	VCF44 = 0x040004
	VCF45 = 0x040005
)

func NewHeader() *Header {
	return &Header{idDict: map[string]*IdInfo{}, ctgDict: map[string]*IdInfo{}, sampIdx: map[string]int{},
		gen: map[string]bool{}, Version: VCF42}
}

// versionOf is bcf_get_version on a "VCFv4.x" value.
func versionOf(v string) int {
	if !strings.HasPrefix(v, "VCFv") {
		return VCF42
	}
	p := strings.SplitN(v[4:], ".", 2)
	if len(p) != 2 {
		return VCF42
	}
	maj, e1 := strconv.Atoi(p[0])
	min, e2 := strconv.Atoi(strings.TrimRight(p[1], " \r"))
	if e1 != nil || e2 != nil {
		// sscanf("%d.%d") stops at the first non-digit
		maj = atoiPrefix(p[0])
		min = atoiPrefix(p[1])
	}
	return maj<<16 | min
}

func atoiPrefix(s string) int {
	n := 0
	for _, c := range s {
		if c < '0' || c > '9' {
			break
		}
		n = n*10 + int(c-'0')
	}
	return n
}

func (h *Header) NSamples() int { return len(h.Samples) }

// ID returns the id of a FILTER/INFO/FORMAT key, or -1.
func (h *Header) ID(key string) int {
	if v, ok := h.idDict[key]; ok {
		return v.ID
	}
	return -1
}

// IDType reports whether id has a line of type hl (FLT/INFO/FMT) and its info word.
func (h *Header) IDInfo(id, hl int) uint32 {
	if id < 0 || id >= len(h.idVals) || h.idVals[id] == nil {
		return infoUndef
	}
	return h.idVals[id].Info[hl]
}

func (h *Header) IDHrec(id, hl int) *Hrec {
	if id < 0 || id >= len(h.idVals) || h.idVals[id] == nil {
		return nil
	}
	return h.idVals[id].Hrec[hl]
}

func (h *Header) Rid(name string) int {
	if v, ok := h.ctgDict[name]; ok {
		return v.ID
	}
	return -1
}

func (h *Header) CtgLen(rid int) int64 {
	if rid < 0 || rid >= len(h.ctgVals) || h.ctgVals[rid] == nil {
		return 0
	}
	return h.ctgVals[rid].Len
}

func (h *Header) NCtg() int { return len(h.Ctgs) }

// Type of a key in its line type: (info>>4)&0xf.
func TypeOf(info uint32) int   { return int(info >> 4 & 0xf) }
func LengthOf(info uint32) int { return int(info >> 8 & 0xf) }
func NumberOf(info uint32) int { return int(info >> 12) }

var validCtg, validTag [256]bool

func init() {
	for _, c := range "!#$%&*+./:;=?@^_|~-" {
		validCtg[c] = true
	}
	for c := 'a'; c <= 'z'; c++ {
		validCtg[c], validTag[c] = true, true
	}
	for c := 'A'; c <= 'Z'; c++ {
		validCtg[c], validTag[c] = true, true
	}
	for c := '0'; c <= '9'; c++ {
		validCtg[c], validTag[c] = true, true
	}
	validTag['_'], validTag['.'] = true, true
}

func isAlpha(c byte) bool { return c >= 'a' && c <= 'z' || c >= 'A' && c <= 'Z' }
func isAlnum(c byte) bool { return isAlpha(c) || c >= '0' && c <= '9' }
func isSpace(c byte) bool { return c == ' ' || c >= '\t' && c <= '\r' }

func isEscaped(s string, min, i int) bool {
	n := 0
	for i--; i >= min && s[i] == '\\'; i-- {
		n++
	}
	return n%2 == 1
}

// ParseLine is bcf_hdr_parse_line: the record and the number of bytes used
// (n > 0 with nil: a malformed line skipped; 0: not a ## line).
func ParseLine(line string) (*Hrec, int) {
	if len(line) < 2 || line[0] != '#' || line[1] != '#' {
		return nil, 0
	}
	p := 2
	q := p
	for q < len(line) && line[q] != '=' && line[q] != '\n' {
		q++
	}
	eol := func(q int) int {
		for q < len(line) && line[q] != '\n' {
			q++
		}
		if q < len(line) {
			return q + 1
		}
		return q
	}
	if q >= len(line) || line[q] != '=' || q == p {
		Warnf("[W::bcf_hdr_parse_line] Could not parse header line: missing '='")
		return nil, eol(q)
	}
	h := &Hrec{Key: line[p:q], Type: -1}
	q++
	p = q
	if p >= len(line) || line[p] != '<' {
		for q < len(line) && line[q] != '\n' {
			q++
		}
		h.Value, h.HasValue = line[p:q], true
		if q < len(line) {
			q++
		}
		return h, q
	}
	at := func(i int) byte {
		if i < len(line) {
			return line[i]
		}
		return 0
	}
	nopen := 1
	for at(q) != 0 && at(q) != '\n' && nopen > 0 {
		q++
		p = q
		for at(q) == ' ' {
			p++
			q++
		}
		if p == q && at(q) != 0 && (isAlpha(at(q)) || at(q) == '_') {
			q++
			for at(q) != 0 && (isAlnum(at(q)) || at(q) == '_' || at(q) == '.') {
				q++
			}
		}
		n := q - p
		m := 0
		for at(q) == ' ' {
			q++
			m++
		}
		if at(q) != '=' || n == 0 {
			Warnf("[W::bcf_hdr_parse_line] Could not parse header line: missing '='")
			return nil, eol(q)
		}
		h.Keys = append(h.Keys, line[p:q-m])
		h.Vals = append(h.Vals, "")
		q++
		p = q
		for at(q) == ' ' {
			p++
			q++
		}
		quoted := false
		var ending byte
		switch at(p) {
		case '"':
			quoted, ending = true, '"'
			p++
		case '[':
			quoted, ending = true, ']'
		}
		if quoted {
			q++
		}
		for at(q) != 0 && at(q) != '\n' {
			if quoted {
				if at(q) == ending && !isEscaped(line, p, q) {
					break
				}
			} else {
				if at(q) == '<' {
					nopen++
				}
				if at(q) == '>' {
					nopen--
				}
				if nopen == 0 {
					break
				}
				if at(q) == ',' && nopen == 1 {
					break
				}
			}
			q++
		}
		r := q
		if quoted && ending == ']' {
			if at(q) == ending {
				r++
				q++
				quoted = false
			} else {
				Warnf("[W::bcf_hdr_parse_line] Could not parse header line: missing ']'")
				return nil, eol(q)
			}
		}
		for r > p && line[r-1] == ' ' {
			r--
		}
		if r < p {
			r = p
		}
		v := line[p:r]
		if quoted {
			v = "\"" + v + "\""
		}
		h.Vals[len(h.Vals)-1] = v
		if quoted && at(q) == ending {
			q++
		}
		if at(q) == '>' {
			if nopen > 0 {
				nopen--
			}
			q++
		}
	}
	if nopen > 0 {
		Warnf("[W::bcf_hdr_parse_line] Could not parse header line: incomplete")
		return nil, eol(q)
	}
	for at(q) != 0 && at(q) != '\n' {
		q++
	}
	if q < len(line) {
		q++
	}
	return h, q
}

func (h *Header) setIdx(dict map[string]*IdInfo, isCtg bool, tag string, v *IdInfo) bool {
	ids := &h.IDs
	vals := &h.idVals
	if isCtg {
		ids, vals = &h.Ctgs, &h.ctgVals
	}
	if v.ID == -1 {
		v.ID = len(*ids)
	} else if v.ID < len(*ids) && (*ids)[v.ID] != "" {
		Errorf("[E::bcf_hdr_set_idx] Conflicting IDX=%d lines in the header dictionary, the new tag is %s", v.ID, tag)
		return false
	}
	for len(*ids) <= v.ID {
		*ids = append(*ids, "")
		*vals = append(*vals, nil)
	}
	(*ids)[v.ID] = tag
	(*vals)[v.ID] = v
	return true
}

func parseIdx(s string) (int, bool) {
	n, err := strconv.ParseInt(s, 10, 64)
	if err != nil || n < 0 || n >= 1<<31-2 {
		return 0, false
	}
	return int(n), true
}

func (h *Header) registerCtg(r *Hrec) int {
	ii := r.FindKey("ID")
	if ii < 0 {
		return 0
	}
	id := r.Vals[ii]
	var ln int64
	if li := r.FindKey("length"); li >= 0 {
		s := r.Vals[li]
		if strings.HasPrefix(s, "\"") {
			s = s[1:]
		}
		v, n := strtoll(s)
		if n == 0 || v < 0 {
			v = 0
		}
		ln = v
	}
	if old, ok := h.ctgDict[id]; ok && old.Hrec[0] != nil {
		return 0
	}
	idx := -1
	if xi := r.FindKey("IDX"); xi >= 0 {
		v, ok := parseIdx(r.Vals[xi])
		if !ok {
			return 0
		}
		idx = v
	}
	v := newIdInfo()
	v.ID = idx
	v.Len = ln
	v.Hrec[0] = r
	if !h.setIdx(h.ctgDict, true, id, v) {
		return -1
	}
	h.ctgDict[id] = v
	if idx == -1 {
		r.Keys = append(r.Keys, "IDX")
		r.Vals = append(r.Vals, strconv.Itoa(v.ID))
	}
	return 1
}

func (h *Header) registerInfo(r *Hrec) int {
	var id string
	hasID := false
	typ, vl := uint32(0xffffffff), uint32(0xffffffff)
	num := -1
	idx := -1
	for i, k := range r.Keys {
		switch k {
		case "ID":
			id, hasID = r.Vals[i], true
		case "IDX":
			v, ok := parseIdx(r.Vals[i])
			if !ok {
				return 0
			}
			idx = v
		case "Type":
			switch r.Vals[i] {
			case "Integer":
				typ = HtInt
			case "Float":
				typ = HtReal
			case "String", "Character":
				typ = HtStr
			case "Flag":
				typ = HtFlag
			default:
				Warnf("[W::bcf_hdr_register_hrec] The type \"%s\" is not supported, assuming \"String\"", r.Vals[i])
				typ = HtStr
			}
		case "Number":
			isFmt := r.Type == HlFmt
			v := r.Vals[i]
			switch {
			case v == "A":
				vl = VlA
			case v == "R":
				vl = VlR
			case v == "G":
				vl = VlG
			case v == ".":
				vl = VlVar
			case isFmt && v == "P":
				vl = VlP
			case isFmt && v == "LA":
				vl = VlLA
			case isFmt && v == "LR":
				vl = VlLR
			case isFmt && v == "LG":
				vl = VlLG
			case isFmt && v == "M":
				vl = VlM
			default:
				if n, ok := scanInt(v); ok {
					num = n
					vl = VlFixed
				} else {
					Warnf("[W::bcf_hdr_register_hrec] Invalid Number: \"%s\"", v)
				}
			}
			if vl != VlFixed {
				num = 0xfffff
			}
		}
	}
	if r.Type == HlInfo || r.Type == HlFmt {
		if typ == 0xffffffff {
			typ = HtStr
		}
		if vl == 0xffffffff {
			vl = VlVar
		}
		if typ == HtFlag && (vl != VlFixed || num != 0) {
			vl, num = VlFixed, 0
		}
	}
	info := (uint32(num)&0xfffff)<<12 | (vl&0xf)<<8 | (typ&0xf)<<4 | uint32(r.Type)&0xf
	if !hasID {
		return 0
	}
	ht := int(info & 0xf)
	if v, ok := h.idDict[id]; ok {
		if v.Hrec[ht] != nil {
			if id == "PASS" && ht == HlFlt && len(h.Hrecs) > 1 && h.Hrecs[1].Type == HlFlt {
				if idx == -1 {
					r.Keys = append(r.Keys, "IDX")
					r.Vals = append(r.Vals, strconv.Itoa(v.ID))
				}
				// The file's own PASS line takes the place of the default one (hrec[1]).
				old := *h.Hrecs[1]
				*h.Hrecs[1] = *r
				*r = old
				v.Hrec[ht] = h.Hrecs[1]
			}
			return 0
		}
		v.Info[ht] = info
		v.Hrec[ht] = r
		if idx == -1 {
			r.Keys = append(r.Keys, "IDX")
			r.Vals = append(r.Vals, strconv.Itoa(v.ID))
		}
		return 1
	}
	v := newIdInfo()
	v.Info[ht] = info
	v.Hrec[ht] = r
	v.ID = idx
	if !h.setIdx(h.idDict, false, id, v) {
		return -1
	}
	h.idDict[id] = v
	if idx == -1 {
		r.Keys = append(r.Keys, "IDX")
		r.Vals = append(r.Vals, strconv.Itoa(v.ID))
	}
	return 1
}

func scanInt(s string) (int, bool) {
	i := 0
	for i < len(s) && isSpace(s[i]) {
		i++
	}
	j := i
	if j < len(s) && (s[j] == '-' || s[j] == '+') {
		j++
	}
	k := j
	for k < len(s) && s[k] >= '0' && s[k] <= '9' {
		k++
	}
	if k == j {
		return 0, false
	}
	n, err := strconv.ParseInt(s[i:k], 10, 64)
	if err != nil {
		return int(int32(n)), true
	}
	return int(int32(n)), true
}

func (h *Header) register(r *Hrec) int {
	r.setType()
	switch r.Type {
	case HlCtg:
		return h.registerCtg(r)
	case HlInfo, HlFlt, HlFmt:
		return h.registerInfo(r)
	case HlStr:
		return 1
	}
	return 0
}

func (h *Header) check(r *Hrec) {
	r.setType()
	i := r.FindKey("ID")
	switch r.Type {
	case HlCtg:
		if i < 0 {
			Warnf("[W::bcf_hrec_check] Missing ID attribute in one or more header lines")
			return
		}
		v := r.Vals[i]
		bad := v == "" || v[0] == '*' || v[0] == '=' || !validCtg[v[0]]
		for j := 1; !bad && j < len(v); j++ {
			bad = !validCtg[v[j]]
		}
		if bad {
			Warnf("[W::bcf_hrec_check] Invalid contig name: \"%s\"", v)
		}
	case HlInfo, HlFmt:
		if i < 0 {
			Warnf("[W::bcf_hrec_check] Missing ID attribute in one or more header lines")
			return
		}
		v := r.Vals[i]
		if r.Type == HlInfo && v == "1000G" {
			return
		}
		bad := v == "" || v[0] == '.' || v[0] >= '0' && v[0] <= '9' || !validTag[v[0]]
		for j := 1; !bad && j < len(v); j++ {
			bad = !validTag[v[j]]
		}
		if bad {
			Warnf("[W::bcf_hrec_check] Invalid tag name: \"%s\"", v)
		}
	}
}

// AddHrec is bcf_hdr_add_hrec: 1 when added and registered, 0 otherwise.
func (h *Header) AddHrec(r *Hrec) int {
	if r == nil {
		return 0
	}
	h.check(r)
	res := h.register(r)
	if res < 0 {
		return -1
	}
	var key string
	if res == 0 {
		if r.Type != HlGen {
			return 0
		}
		key = "##" + r.Key + "=" + r.Value
		if h.gen[key] {
			return 0
		}
		if r.Key == "fileformat" {
			h.Version = versionOf(r.Value)
		}
	}
	if r.Type == HlStr {
		if i := r.FindKey("ID"); i >= 0 {
			key = "##" + r.Key + "=<ID=" + r.Vals[i] + ">"
			if h.gen[key] {
				return 0
			}
		}
	}
	if key != "" {
		h.gen[key] = true
	}
	h.Hrecs = append(h.Hrecs, r)
	if r.Type == HlGen {
		return 0
	}
	return 1
}

// Append is bcf_hdr_append.
func (h *Header) Append(line string) bool {
	r, _ := ParseLine(line)
	if r == nil {
		return false
	}
	return h.AddHrec(r) >= 0
}

// AddSample is bcf_hdr_add_sample.
func (h *Header) AddSample(s string) error {
	t := strings.TrimLeft(s, " \t\n\v\f\r")
	if t == "" {
		return fmt.Errorf("empty sample name")
	}
	if _, ok := h.sampIdx[s]; ok {
		Errorf("[E::bcf_hdr_add_sample_len] Duplicated sample name '%s'", s)
		return fmt.Errorf("duplicate sample")
	}
	h.sampIdx[s] = len(h.Samples)
	h.Samples = append(h.Samples, s)
	return nil
}

func (h *Header) SampleIndex(s string) int {
	if i, ok := h.sampIdx[s]; ok {
		return i
	}
	return -1
}

// parseSampleLine is bcf_hdr_parse_sample_line.
func (h *Header) parseSampleLine(s string) error {
	const mandatory = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
	if !strings.HasPrefix(s, mandatory) {
		Errorf("[E::bcf_hdr_parse_sample_line] Could not parse the \"#CHROM..\" line, either the fields are incorrect or spaces are present instead of tabs:\n\t%s", strings.TrimRight(s, "\n"))
		return fmt.Errorf("bad #CHROM line")
	}
	s = strings.TrimRight(s, "\n")
	if len(s) == len(mandatory) {
		return nil
	}
	rest := s[len(mandatory):]
	if !strings.HasPrefix(rest, "\tFORMAT") {
		Errorf("[E::bcf_hdr_parse_sample_line] Could not parse the \"#CHROM..\" line, either FORMAT is missing or spaces are present instead of tabs:\n\t%s", s)
		return fmt.Errorf("bad #CHROM line")
	}
	rest = rest[len("\tFORMAT"):]
	if rest == "" {
		return nil
	}
	if rest[0] != '\t' {
		Errorf("[E::bcf_hdr_parse_sample_line] Could not parse the \"#CHROM..\" line, either FORMAT is missing or spaces are present instead of tabs:\n\t%s", s)
		return fmt.Errorf("bad #CHROM line")
	}
	for _, name := range strings.Split(rest[1:], "\t") {
		if err := h.AddSample(name); err != nil {
			return err
		}
	}
	return nil
}

// Parse is bcf_hdr_parse on the header text (lines up to and including #CHROM).
func Parse(text string) (*Header, error) {
	h := NewHeader()
	first, _ := ParseLine(text)
	if first == nil || first.Key != "fileformat" {
		Warnf("[W::bcf_hdr_parse] The first line should be ##fileformat; is the VCF/BCF header broken?")
	}
	if h.AddHrec(first) < 0 {
		return nil, fmt.Errorf("header")
	}
	pass, _ := ParseLine("##FILTER=<ID=PASS,Description=\"All filters passed\">")
	h.AddHrec(pass)
	p := 0
	for {
		for {
			r, n := ParseLine(text[p:])
			if r == nil {
				if n > 0 {
					p += n
					continue
				}
				break
			}
			if h.AddHrec(r) < 0 {
				return nil, fmt.Errorf("header")
			}
			p += n
		}
		if strings.HasPrefix(text[p:], "#CHROM\t") || strings.HasPrefix(text[p:], "#CHROM ") {
			break
		}
		eol := strings.IndexByte(text[p:], '\n')
		if p < len(text) {
			line := text[p:]
			if eol >= 0 {
				line = text[p : p+eol]
			}
			Warnf("[W::bcf_hdr_parse] Could not parse header line: %s", quoteStr(line))
		}
		if eol < 0 {
			Errorf("[E::bcf_hdr_parse] Could not find the header line with sample names, please check the input")
			return nil, fmt.Errorf("no #CHROM line")
		}
		p += eol + 1
	}
	if err := h.parseSampleLine(text[p:]); err != nil {
		return nil, err
	}
	return h, nil
}

func quoteStr(s string) string { return "\"" + s + "\"" }

// Format is bcf_hdr_format (isBCF keeps the IDX keys).
func (h *Header) Format(isBCF bool) []byte {
	var b bytes.Buffer
	for _, r := range h.Hrecs {
		b.Write(r.format(isBCF))
	}
	b.WriteString("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
	if len(h.Samples) > 0 {
		b.WriteString("\tFORMAT")
		for _, s := range h.Samples {
			b.WriteByte('\t')
			b.WriteString(s)
		}
	}
	b.WriteByte('\n')
	return b.Bytes()
}

func (r *Hrec) format(isBCF bool) []byte {
	var b []byte
	if !r.HasValue {
		b = append(b, "##"...)
		b = append(b, r.Key...)
		b = append(b, "=<"...)
		n := 0
		for j, k := range r.Keys {
			if !isBCF && k == "IDX" {
				continue
			}
			if n > 0 {
				b = append(b, ',')
			}
			b = append(b, k...)
			b = append(b, '=')
			b = append(b, r.Vals[j]...)
			n++
		}
		return append(b, ">\n"...)
	}
	b = append(b, "##"...)
	b = append(b, r.Key...)
	b = append(b, '=')
	b = append(b, r.Value...)
	return append(b, '\n')
}

// Dup is bcf_hdr_dup: the header re-parsed from its own BCF text.
func (h *Header) Dup() *Header {
	n, err := Parse(string(h.Format(true)))
	if err != nil {
		panic(err)
	}
	return n
}

// Subset is bcf_hdr_subset: keep the samples listed (in the order of the
// original header), return the new header and the map new->old index.
func (h *Header) Subset(keep []string) (*Header, []int) {
	set := map[string]bool{}
	for _, s := range keep {
		set[s] = true
	}
	txt := h.Format(true)
	// Drop the sample columns, then add the kept ones back.
	i := bytes.LastIndex(txt[:len(txt)-1], []byte("\n#CHROM"))
	base := string(txt[:i+1]) + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
	n, err := Parse(base)
	if err != nil {
		panic(err)
	}
	var imap []int
	for j, s := range h.Samples {
		if set[s] {
			n.AddSample(s)
			imap = append(imap, j)
		}
	}
	return n, imap
}

// RemoveSamples drops all samples (bcf_hdr_set_samples(h, NULL, 0) as used by -G).
func (h *Header) RemoveSamples() *Header {
	n, _ := h.Subset(nil)
	return n
}

// strtoll parses a leading integer like strtoll(s, &end, 10); n is the number of bytes used.
func strtoll(s string) (int64, int) {
	i := 0
	for i < len(s) && isSpace(s[i]) {
		i++
	}
	j := i
	neg := false
	if j < len(s) && (s[j] == '-' || s[j] == '+') {
		neg = s[j] == '-'
		j++
	}
	k := j
	var v uint64
	over := false
	for k < len(s) && s[k] >= '0' && s[k] <= '9' {
		d := uint64(s[k] - '0')
		if v > (1<<63)/10 || v*10+d > 1<<63 {
			over = true
		}
		v = v*10 + d
		k++
	}
	if k == j {
		return 0, 0
	}
	if over {
		if neg {
			return -1 << 63, k
		}
		return 1<<63 - 1, k
	}
	if neg {
		return -int64(v), k
	}
	if v == 1<<63 {
		return 1<<63 - 1, k
	}
	return int64(v), k
}
