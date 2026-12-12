package hts

import (
	"errors"
	"strconv"
)

// hrecs is the part of htslib's sam_hrecs_t (header.c) that decides whether
// a header parses, which names map to which reference, and how the
// reference arrays change: sam_hdr_fill_hrecs and sam_hrecs_update_hashes.
type hrecs struct {
	refs        []hrecRef
	refHash     map[string]int
	rgHash      map[string]int
	pgHash      map[string]int
	refsChanged int

	// Lines in output order (htslib's global list) and the last line of
	// each type (the type ring's prev).
	first      *hline
	lastOfType map[string]*hline
	nlines     int

	// @PG lines in the order seen, for sam_hdr_link_pg.
	pgs   []*hline
	idCnt int
}

type hrecRef struct {
	name string
	len  int64
	ty   *hline
}

type hline struct {
	typ        string // two letters
	tags       []string
	next, prev *hline
}

// listAdd is sam_hrecs_global_list_add: after the given line, at the end
// when after is nil, and an @HD at the front unless one is there already.
func (hr *hrecs) listAdd(l, after *hline) {
	hr.nlines++
	if hr.first == nil {
		hr.first = l
		l.next, l.prev = l, l
		return
	}
	front := false
	if l.typ == "HD" && hr.first.typ != "HD" {
		after = hr.first.prev
		front = true
	}
	if after == nil {
		after = hr.first.prev
	}
	l.prev = after
	l.next = after.next
	l.prev.next = l
	l.next.prev = l
	if front {
		hr.first = l
	}
}

// add is sam_hrecs_add / sam_hrecs_vadd for a new line of the given type:
// tags with an empty value are dropped; the line goes after the last line of
// its type, or at the end.
func (hr *hrecs) add(typ string, kv ...string) error {
	l := &hline{typ: typ}
	for i := 0; i+1 < len(kv); i += 2 {
		if kv[i+1] == "" {
			continue
		}
		l.tags = append(l.tags, kv[i]+":"+kv[i+1])
	}
	hr.listAdd(l, hr.lastOfType[typ])
	hr.lastOfType[typ] = l
	return hr.updateHashes(l)
}

var errHeaderParse = errors.New("header parse failed")

func isAlpha(c byte) bool { return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') }

// FillHrecs is sam_hdr_fill_hrecs: it parses the header text against the
// binary reference list. On success the parsed form is kept and the target
// arrays may be extended or renamed, as in htslib.
func (h *Header) FillHrecs() error {
	if h.hrecs != nil {
		return nil
	}
	hr := &hrecs{refHash: map[string]int{}, rgHash: map[string]int{}, pgHash: map[string]int{},
		refsChanged: -1, lastOfType: map[string]*hline{}, idCnt: 1}
	for tid, name := range h.TargetName {
		if _, ok := hr.refHash[name]; ok {
			Errorf("sam_hrecs_refs_from_targets_array] Duplicate entry \"%s\" in target list", name)
			return errHeaderParse
		}
		hr.refs = append(hr.refs, hrecRef{name: name, len: int64(h.TargetLen[tid])})
		hr.refHash[name] = tid
	}
	if len(h.Text) > 0 {
		if err := hr.parseLines(h.Text); err != nil {
			return err
		}
	}
	// add_stub_ref_sq_lines
	for tid := range hr.refs {
		if hr.refs[tid].ty == nil {
			if err := hr.add("SQ", "SN", hr.refs[tid].name, "LN", strconv.FormatInt(hr.refs[tid].len, 10)); err != nil {
				return err
			}
			if hr.refs[tid].ty == nil {
				Errorf("add_stub_ref_sq_lines] Reference stub with tid=%d could not be filled", tid)
				return errHeaderParse
			}
		}
	}
	h.hrecs = hr
	if hr.refsChanged >= 0 {
		// sam_hdr_update_target_arrays
		for i := hr.refsChanged; i < len(hr.refs); i++ {
			if i >= len(h.TargetName) {
				h.TargetName = append(h.TargetName, hr.refs[i].name)
				h.TargetLen = append(h.TargetLen, 0)
			} else {
				h.TargetName[i] = hr.refs[i].name
			}
			if hr.refs[i].len < 0xffffffff {
				h.TargetLen[i] = uint32(hr.refs[i].len)
			} else {
				h.TargetLen[i] = 0xffffffff
			}
		}
		h.TargetName = h.TargetName[:len(hr.refs)]
		h.TargetLen = h.TargetLen[:len(hr.refs)]
		hr.refsChanged = -1
	}
	return nil
}

// parseLines is sam_hrecs_parse_lines.
func (hr *hrecs) parseLines(hdr []byte) error {
	n := len(hdr)
	if n < 3 {
		if n == 0 || hdr[0] == 0 {
			return nil
		}
		Errorf("sam_hrecs_error] Header line too short")
		return errHeaderParse
	}
	var parsed []*hline
	for i := 0; i < n-3 && hdr[i] != 0; {
		l, lineLen, err := parseSingleLine(hdr[i:])
		if err != nil {
			return err
		}
		hr.listAdd(l, nil)
		hr.lastOfType[l.typ] = l
		parsed = append(parsed, l)
		i += lineLen + 1
	}
	for _, l := range parsed {
		if l.typ == "HD" {
			continue
		}
		if err := hr.updateHashes(l); err != nil {
			return err
		}
	}
	return nil
}

// parseSingleLine is sam_hrecs_parse_single_line; it returns the parsed line
// and its length without the terminating newline.
func parseSingleLine(hdr []byte) (*hline, int, error) {
	n := len(hdr)
	if hdr[0] != '@' {
		Errorf("sam_hrecs_error] Header line does not start with '@'")
		return nil, 0, errHeaderParse
	}
	if !isAlpha(hdr[1]) || !isAlpha(hdr[2]) {
		Errorf("sam_hrecs_error] Header line does not have a two character key")
		return nil, 0, errHeaderParse
	}
	if n < 3 || hdr[3] == '\n' {
		return nil, 0, errHeaderParse
	}
	l := &hline{typ: string(hdr[1:3])}
	rest := hdr[3:]
	ln := len(rest)
	var lineLen int
	if l.typ == "CO" {
		if ln == 0 || rest[0] != '\t' {
			Errorf("sam_hrecs_error] Missing tab")
			return nil, 0, errHeaderParse
		}
		j := 1
		for j < ln && rest[j] != 0 && rest[j] != '\n' {
			j++
		}
		l.tags = append(l.tags, string(rest[1:j]))
		lineLen = j
	} else {
		i := 0
		for {
			if i == ln || rest[i] != '\t' {
				Errorf("sam_hrecs_error] Missing tab")
				return nil, 0, errHeaderParse
			}
			i++
			j := i
			for j < ln && rest[j] != 0 && rest[j] != '\n' && rest[j] != '\t' {
				j++
			}
			if j-i < 3 || rest[i+2] != ':' {
				Errorf("sam_hrecs_error] Malformed key:value pair")
				return nil, 0, errHeaderParse
			}
			l.tags = append(l.tags, string(rest[i:j]))
			i = j
			if !(i < ln && rest[i] != 0 && rest[i] != '\n') {
				break
			}
		}
		lineLen = i
	}
	return l, lineLen + 3, nil
}

// strtoll is C's strtoll(s, NULL, 10).
func strtoll(s string) int64 {
	i := 0
	for i < len(s) && (s[i] == ' ' || (s[i] >= '\t' && s[i] <= '\r')) {
		i++
	}
	neg := false
	if i < len(s) && (s[i] == '+' || s[i] == '-') {
		neg = s[i] == '-'
		i++
	}
	var v uint64
	over := false
	for ; i < len(s) && s[i] >= '0' && s[i] <= '9'; i++ {
		d := uint64(s[i] - '0')
		if v > (1<<63)/10 || v*10 > (1<<63)-d {
			over = true
		}
		if !over {
			v = v*10 + d
		}
	}
	if neg {
		if over || v > 1<<63 {
			return -1 << 63
		}
		return -int64(v)
	}
	if over || v > 1<<63-1 {
		return 1<<63 - 1
	}
	return int64(v)
}

// updateHashes is sam_hrecs_update_hashes.
func (hr *hrecs) updateHashes(l *hline) error {
	switch l.typ {
	case "SQ":
		var name, altnames string
		hasName, hasAlt := false, false
		var ln int64 = -1
		invLN := false
		for _, t := range l.tags {
			switch {
			case t[0] == 'S' && t[1] == 'N':
				name, hasName = t[3:], true
			case t[0] == 'L' && t[1] == 'N':
				tmp := ln
				ln = strtoll(t[3:])
				if tmp != -1 && tmp != ln {
					invLN = true
				}
			case t[0] == 'A' && t[1] == 'N':
				altnames, hasAlt = t[3:], true
			}
		}
		if !hasName {
			Errorf("sam_hrecs_update_hashes] Header includes @SQ line with no SN: tag")
			return errHeaderParse
		}
		if ln <= 0 {
			Errorf("sam_hrecs_update_hashes] Header includes @SQ line \"%s\" with invalid or no LN: tag", name)
			return errHeaderParse
		}
		if invLN {
			Errorf("sam_hrecs_update_hashes] Header includes @SQ line \"%s\" with multiple LN: tag with different values.", name)
			return errHeaderParse
		}
		nref := len(hr.refs)
		if k, ok := hr.refHash[name]; ok {
			nref = k
			if hr.refs[nref].ty == nil {
				hr.refs[nref].ty = l
				changed := false
				if ln != hr.refs[nref].len {
					// sam_hrecs_update(..., "LN", <binary length>)
					for i, t := range l.tags {
						if t[:2] == "LN" {
							l.tags[i] = "LN:" + strconv.FormatInt(hr.refs[nref].len, 10)
							break
						}
					}
					changed = true
				}
				if hasAlt {
					hr.addAltnames(nref, altnames)
				}
				if changed && (hr.refsChanged < 0 || hr.refsChanged > nref) {
					hr.refsChanged = nref
				}
				return nil
			}
			if hr.refs[nref].ty == l {
				return nil
			}
			if hr.refs[nref].name == name {
				Errorf("sam_hrecs_update_hashes] Duplicate entry \"%s\" in sam header", name)
				return errHeaderParse
			}
			Warn("sam_hrecs_update_hashes] Ref name SN:\"%s\" is a duplicate of an existing AN key", name)
			nref = len(hr.refs)
		}
		hr.refs = append(hr.refs, hrecRef{name: name, len: ln, ty: l})
		hr.refHash[name] = nref
		if hasAlt {
			hr.addAltnames(nref, altnames)
		}
		if hr.refsChanged < 0 || hr.refsChanged > nref {
			hr.refsChanged = nref
		}
	case "RG":
		id, ok := findKey(l, "ID")
		if !ok {
			Errorf("sam_hrecs_update_hashes] Header includes @RG line with no ID: tag")
			return errHeaderParse
		}
		if _, dup := hr.rgHash[id]; dup {
			Warn("sam_hrecs_update_hashes] Duplicate entry \"%s\" in sam header", id)
			return nil
		}
		hr.rgHash[id] = len(hr.rgHash)
	case "PG":
		id, has := "", false
		for _, t := range l.tags {
			if t[0] == 'I' && t[1] == 'D' && !has {
				id, has = t[3:], true
			}
		}
		if !has {
			return errHeaderParse
		}
		hr.pgHash[id] = len(hr.pgs)
		hr.pgs = append(hr.pgs, l)
	}
	return nil
}

func findKey(l *hline, key string) (string, bool) {
	for _, t := range l.tags {
		if t[:2] == key {
			return t[3:], true
		}
	}
	return "", false
}

// addAltnames is sam_hrecs_add_ref_altnames: comma separated, empty tokens
// skipped, first mapping wins.
func (hr *hrecs) addAltnames(nref int, list string) {
	start := 0
	for i := 0; i <= len(list); i++ {
		if i == len(list) || list[i] == ',' {
			if i > start {
				tok := list[start:i]
				if v, ok := hr.refHash[tok]; !ok {
					hr.refHash[tok] = nref
				} else if v != nref {
					Warn("sam_hrecs_add_ref_altnames] Duplicate entry AN:\"%s\" in sam header", tok)
				}
			}
			start = i + 1
		}
	}
}

// Name2Tid is sam_hdr_name2tid: -1 unknown, -2 the header does not parse.
func (h *Header) Name2Tid(name string) int {
	if h.hrecs == nil {
		if h.FillHrecs() != nil {
			return -2
		}
	}
	if k, ok := h.hrecs.refHash[name]; ok {
		return k
	}
	return -1
}

// pgID is sam_hdr_pg_id.
func (hr *hrecs) pgID(name string) string {
	if _, ok := hr.pgHash[name]; !ok {
		return name
	}
	for {
		id := name + "." + strconv.Itoa(hr.idCnt)
		hr.idCnt++
		if _, ok := hr.pgHash[id]; !ok {
			return id
		}
	}
}

// pgEnds is sam_hdr_link_pg: the @PG lines that end a chain.
func (hr *hrecs) pgEnds() []int {
	npg := len(hr.pgs)
	if npg == 0 {
		return nil
	}
	end := make([]int, npg)
	chain := make([]int, npg)
	for i := range end {
		end[i] = i
	}
	for i, l := range hr.pgs {
		pp, ok := findKey(l, "PP")
		if !ok {
			continue
		}
		k, ok := hr.pgHash[pp]
		if !ok {
			Warn("sam_hdr_link_pg] PG line has a PP link to missing program '%s'", pp)
			continue
		}
		if k == i {
			Warn("sam_hdr_link_pg] PG line has a PP link to itself")
			continue
		}
		end[k] = -1
		chain[i] = chain[k] + 1
	}
	var ends []int
	lastEnd := -1
	for i := range end {
		if end[i] != -1 {
			lastEnd = end[i]
			if chain[i] > 0 {
				ends = append(ends, end[i])
			}
		}
	}
	if len(ends) == 0 && lastEnd >= 0 {
		ends = []int{lastEnd}
	}
	return ends
}

// AddPG is samtools_add_pg_line -> sam_hdr_add_pg(h, "samtools", "VN",
// version, "CL", cl): one @PG line per chain end, each with PP.
func (h *Header) AddPG(version, cl string) error {
	if err := h.FillHrecs(); err != nil {
		return err
	}
	hr := h.hrecs
	ends := hr.pgEnds()
	if len(ends) == 0 {
		return hr.add("PG", "ID", hr.pgID("samtools"), "PN", "samtools", "VN", version, "CL", cl)
	}
	names := make([]string, len(ends))
	for i, e := range ends {
		names[i], _ = findKey(hr.pgs[e], "ID")
	}
	for _, pp := range names {
		if err := hr.add("PG", "ID", hr.pgID("samtools"), "PN", "samtools", "PP", pp, "VN", version, "CL", cl); err != nil {
			return err
		}
	}
	return nil
}

// rebuiltText is sam_hrecs_rebuild_text.
func (hr *hrecs) rebuiltText(dst []byte) []byte {
	if hr.first == nil {
		return dst
	}
	l := hr.first
	for {
		dst = append(dst, '@')
		dst = append(dst, l.typ...)
		for _, t := range l.tags {
			dst = append(dst, '\t')
			dst = append(dst, t...)
		}
		dst = append(dst, '\n')
		l = l.next
		if l == hr.first {
			break
		}
	}
	return dst
}
