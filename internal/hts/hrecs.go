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

	// Lines in output order (htslib's global list) and, per type, the
	// lines in the order they were added (the type ring).
	first  *hline
	byType map[string][]*hline
	nlines int

	// @RG lines (first line of each ID, hrecs->rg) and all @PG lines
	// (hrecs->pg), in the order seen.
	rgs   []*hline
	pgs   []*hline
	idCnt int
}

func newHrecs() *hrecs {
	return &hrecs{refHash: map[string]int{}, rgHash: map[string]int{}, pgHash: map[string]int{},
		refsChanged: -1, byType: map[string][]*hline{}, idCnt: 1}
}

func (hr *hrecs) lastOfType(typ string) *hline {
	if ls := hr.byType[typ]; len(ls) > 0 {
		return ls[len(ls)-1]
	}
	return nil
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
	if typ == "HD" {
		if hd := hr.findTypeID("HD", "", ""); hd != nil {
			hd.update(kv...)
			return nil
		}
	}
	l := &hline{typ: typ}
	for i := 0; i+1 < len(kv); i += 2 {
		if kv[i+1] == "" {
			continue
		}
		l.tags = append(l.tags, kv[i]+":"+kv[i+1])
	}
	hr.listAdd(l, hr.lastOfType(typ))
	hr.byType[typ] = append(hr.byType[typ], l)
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
	hr := newHrecs()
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
	h.syncTargets()
	return nil
}

// syncTargets is rebuild_target_arrays / sam_hdr_update_target_arrays.
func (h *Header) syncTargets() {
	hr := h.hrecs
	if hr.refsChanged >= 0 {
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
		hr.byType[l.typ] = append(hr.byType[l.typ], l)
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
		hr.rgHash[id] = len(hr.rgs)
		hr.rgs = append(hr.rgs, l)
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

// findTypeID is sam_hrecs_find_type_id: SQ/SN, RG/ID and PG/ID through the
// hashes, else the first line of the type (key "") or the first line whose
// key tag (any occurrence) has the value.
func (hr *hrecs) findTypeID(typ, key, val string) *hline {
	if key != "" {
		switch {
		case typ == "SQ" && key == "SN":
			if k, ok := hr.refHash[val]; ok {
				return hr.refs[k].ty
			}
			return nil
		case typ == "RG" && key == "ID":
			if k, ok := hr.rgHash[val]; ok {
				return hr.rgs[k]
			}
			return nil
		case typ == "PG" && key == "ID":
			if k, ok := hr.pgHash[val]; ok {
				return hr.pgs[k]
			}
			return nil
		}
	}
	ls := hr.byType[typ]
	if len(ls) == 0 {
		return nil
	}
	if key == "" {
		return ls[0]
	}
	for _, l := range ls {
		for _, t := range l.tags {
			if t[:2] == key && t[3:] == val {
				return l
			}
		}
	}
	return nil
}

// findTypePos is sam_hrecs_find_type_pos.
func (hr *hrecs) findTypePos(typ string, idx int) *hline {
	if idx < 0 {
		return nil
	}
	switch typ {
	case "SQ":
		if idx < len(hr.refs) {
			return hr.refs[idx].ty
		}
		return nil
	case "RG":
		if idx < len(hr.rgs) {
			return hr.rgs[idx]
		}
		return nil
	case "PG":
		if idx < len(hr.pgs) {
			return hr.pgs[idx]
		}
		return nil
	}
	if ls := hr.byType[typ]; idx < len(ls) {
		return ls[idx]
	}
	return nil
}

// countLines is sam_hdr_count_lines.
func (hr *hrecs) countLines(typ string) int {
	switch typ {
	case "SQ":
		return len(hr.refs)
	case "RG":
		return len(hr.rgs)
	case "PG":
		return len(hr.pgs)
	}
	return len(hr.byType[typ])
}

// text is build_header_line: "@TY\ttag..." without a newline.
func (l *hline) text() string {
	n := 3
	for _, t := range l.tags {
		n += 1 + len(t)
	}
	b := make([]byte, 0, n)
	b = append(b, '@')
	b = append(b, l.typ...)
	for _, t := range l.tags {
		b = append(b, '\t')
		b = append(b, t...)
	}
	return string(b)
}

// tag is sam_hrecs_find_key: the value of the first tag with the key.
func (l *hline) tag(key string) (string, bool) {
	return findKey(l, key)
}

// update is sam_hrecs_vupdate: replace the first tag with each key, or
// append it.
func (l *hline) update(kv ...string) {
	for i := 0; i+1 < len(kv); i += 2 {
		k, v := kv[i], kv[i+1]
		done := false
		for j, t := range l.tags {
			if t[:2] == k {
				l.tags[j] = k + ":" + v
				done = true
				break
			}
		}
		if !done {
			l.tags = append(l.tags, k+":"+v)
		}
	}
}

// removeKey is sam_hrecs_remove_key (no @SQ AN bookkeeping).
func (l *hline) removeKey(key string) {
	for j, t := range l.tags {
		if t[:2] == key {
			l.tags = append(l.tags[:j:j], l.tags[j+1:]...)
			return
		}
	}
}

// EnsureHrecs parses the header if it was not parsed yet.
func (h *Header) EnsureHrecs() error { return h.FillHrecs() }

// AddLines is sam_hdr_add_lines.
func (h *Header) AddLines(text string) error {
	if text == "" {
		return nil
	}
	if err := h.FillHrecs(); err != nil {
		return err
	}
	if err := h.hrecs.parseLines([]byte(text)); err != nil {
		return err
	}
	h.syncTargets()
	return nil
}

// CountLines is sam_hdr_count_lines (-1 when the header does not parse).
func (h *Header) CountLines(typ string) int {
	if h.FillHrecs() != nil {
		return -1
	}
	return h.hrecs.countLines(typ)
}

// FindTagPos is sam_hdr_find_tag_pos: 0 found, -1 not found, -2 error.
func (h *Header) FindTagPos(typ string, pos int, key string) (string, int) {
	if h.FillHrecs() != nil {
		return "", -2
	}
	l := h.hrecs.findTypePos(typ, pos)
	if l == nil {
		return "", -1
	}
	v, ok := l.tag(key)
	if !ok || len(v) < 1 {
		return "", -1
	}
	return v, 0
}

// FindLineID is sam_hdr_find_line_id (key "" for the first line of type).
func (h *Header) FindLineID(typ, key, val string) (string, int) {
	if h.FillHrecs() != nil {
		return "", -2
	}
	l := h.hrecs.findTypeID(typ, key, val)
	if l == nil {
		return "", -1
	}
	return l.text(), 0
}

// FindLinePos is sam_hdr_find_line_pos.
func (h *Header) FindLinePos(typ string, pos int) (string, int) {
	if h.FillHrecs() != nil {
		return "", -2
	}
	l := h.hrecs.findTypePos(typ, pos)
	if l == nil {
		return "", -1
	}
	return l.text(), 0
}

// UpdateHD is sam_hdr_update_line(h, "HD", NULL, NULL, kv...): -1 when the
// header has no @HD line or does not parse.
func (h *Header) UpdateHD(kv ...string) int {
	if h.FillHrecs() != nil {
		return -1
	}
	hd := h.hrecs.findTypeID("HD", "", "")
	if hd == nil {
		return -1
	}
	hd.update(kv...)
	return 0
}

// AddLine is sam_hdr_add_line.
func (h *Header) AddLine(typ string, kv ...string) int {
	if h.FillHrecs() != nil {
		return -1
	}
	if h.hrecs.add(typ, kv...) != nil {
		return -1
	}
	h.syncTargets()
	return 0
}

// RemoveTagHD is sam_hdr_remove_tag_hd / sam_hdr_remove_tag_id(h, "HD",
// NULL, NULL, key): -1 when there is no @HD line.
func (h *Header) RemoveTagHD(key string) int {
	if h.FillHrecs() != nil {
		return -1
	}
	hd := h.hrecs.findTypeID("HD", "", "")
	if hd == nil {
		return -1
	}
	hd.removeKey(key)
	return 0
}

// LineIndex is sam_hdr_line_index for RG/PG (by ID) and SQ (by SN).
func (h *Header) LineIndex(typ, name string) int {
	if h.FillHrecs() != nil {
		return -2
	}
	var m map[string]int
	switch typ {
	case "SQ":
		m = h.hrecs.refHash
	case "RG":
		m = h.hrecs.rgHash
	case "PG":
		m = h.hrecs.pgHash
	default:
		return -1
	}
	if k, ok := m[name]; ok {
		return k
	}
	return -1
}

// LineName is sam_hdr_line_name for RG/PG (ID) and SQ (SN).
func (h *Header) LineName(typ string, pos int) (string, bool) {
	if h.FillHrecs() != nil {
		return "", false
	}
	hr := h.hrecs
	switch typ {
	case "SQ":
		if pos < len(hr.refs) {
			return hr.refs[pos].name, true
		}
	case "RG":
		if pos < len(hr.rgs) {
			v, _ := findKey(hr.rgs[pos], "ID")
			return v, true
		}
	case "PG":
		if pos < len(hr.pgs) {
			v, _ := findKey(hr.pgs[pos], "ID")
			return v, true
		}
	}
	return "", false
}

// Dup is sam_hdr_dup for an unparsed header (text and targets copied).
func (h *Header) Dup() *Header {
	n := &Header{Text: append([]byte(nil), h.Text...),
		TargetName: append([]string(nil), h.TargetName...),
		TargetLen:  append([]uint32(nil), h.TargetLen...)}
	if h.hrecs != nil {
		n.Text = h.hrecs.rebuiltText(nil)
		n.TargetName = append([]string(nil), h.TargetName...)
		_ = n.FillHrecs()
	}
	return n
}
