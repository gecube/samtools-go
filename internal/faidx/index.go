// Package faidx ports htslib's faidx.c (FASTA/FASTQ indexing and random
// access) and the .gzi part of bgzf.c, for samtools faidx.
package faidx

import (
	"bufio"
	"bytes"
	"encoding/binary"
	"errors"
	"fmt"
	"io"
	"os"
	"strconv"

	"github.com/gecube/hts-ports/go/internal/hts"
)

// Format of an indexed file (enum fai_format_options).
const (
	FormatNone = iota
	FormatFASTA
	FormatFASTQ
)

const posMax = int64(^uint64(0) >> 1) // HTS_POS_MAX

// Entry is faidx1_t.
type Entry struct {
	Name       string
	Len        uint64
	LineExtra  uint32
	LineBlen   uint64
	SeqOffset  uint64
	QualOffset uint64
}

// Index is faidx_t without the open file.
type Index struct {
	Format  int
	Entries []Entry
	byName  map[string]int
}

func newIndex() *Index { return &Index{byName: map[string]int{}} }

func logf(level, fn, format string, a ...any) {
	fmt.Fprintf(os.Stderr, "[%s::%s] %s\n", level, fn, fmt.Sprintf(format, a...))
}

// insert is fai_insert_index: duplicates keep the first record.
func (idx *Index) insert(name *string, length, lineLen, lineBlen, seqOffset, qualOffset uint64) error {
	if name == nil {
		logf("E", "fai_insert_index", "Malformed line: no name")
		return errors.New("no name")
	}
	if lineLen > uint64(posMax) || lineBlen > uint64(posMax) {
		logf("E", "fai_insert_index", "Malformed line: length out of bounds")
		return errors.New("bounds")
	}
	if lineLen < lineBlen {
		logf("E", "fai_insert_index", "Malformed line: width (%d) less than base count (%d)", lineLen, lineBlen)
		return errors.New("width")
	}
	if lineLen-lineBlen > 0xffffffff {
		logf("E", "fai_insert_index", "Malformed line: difference between width (%d) and base count (%d) too large", lineLen, lineBlen)
		return errors.New("width")
	}
	if _, dup := idx.byName[*name]; dup {
		logf("W", "fai_insert_index", "Ignoring duplicate sequence \"%s\" at byte offset %d", *name, seqOffset)
		return nil
	}
	idx.byName[*name] = len(idx.Entries)
	idx.Entries = append(idx.Entries, Entry{Name: *name, Len: length, LineExtra: uint32(lineLen - lineBlen),
		LineBlen: lineBlen, SeqOffset: seqOffset, QualOffset: qualOffset})
	return nil
}

// Lookup returns the entry index of a name, or -1.
func (idx *Index) Lookup(name string) int {
	if i, ok := idx.byName[name]; ok {
		return i
	}
	return -1
}

// byteSource is bgzf_getc / bgzf_utell over the uncompressed stream.
type byteSource struct {
	r   *bufio.Reader
	pos uint64
}

// getc returns the next byte, -1 at the end, -2 on error.
func (s *byteSource) getc() int {
	c, err := s.r.ReadByte()
	if err != nil {
		if err == io.EOF {
			return -1
		}
		return -2
	}
	s.pos++
	return int(c)
}

func isSpaceC(c int) bool { return c == ' ' || (c >= '\t' && c <= '\r') }
func isGraph(c int) bool  { return c > ' ' && c <= '~' }
func isPrint(c int) bool  { return c >= ' ' && c <= '~' }

// buildCore is fai_build_core. biogo's fai.NewIndex is not used: it fails on
// lines of 64 KiB or more, indexes records without sequence lines, miscounts
// blank lines and rejects duplicate names.
// findings/biogo-fai-long-lines.md
// findings/biogo-fai-empty-record.md
// findings/biogo-fai-blank-line.md

func buildCore(src *byteSource) (*Index, error) {
	const (
		outRead = iota
		inName
		inSeq
		seqEnd
		inQual
	)
	idx := newIndex()
	idx.Format = FormatNone
	var name []byte
	haveName := false
	state, readDone, lineNum := outRead, false, 1
	var seqOffset, qualOffset, seqLen, qualLen, charLen, cl, lineLen, ll uint64
	fail := func(format string, a ...any) (*Index, error) {
		logf("E", "fai_build_core", format, a...)
		return nil, errors.New("build failed")
	}
	insert := func() error {
		var np *string
		if haveName {
			s := string(name)
			np = &s
		}
		return idx.insert(np, seqLen, lineLen, charLen, seqOffset, qualOffset)
	}
	var c int
	for {
		// while ((c = bgzf_getc(bgzf)) >= 0): every continue reads anew.
		if c = src.getc(); c < 0 {
			break
		}
		switch state {
		case outRead:
			switch c {
			case '>':
				if idx.Format == FormatFASTQ {
					return fail("Found '>' in a FASTQ file, error at line %d", lineNum)
				}
				idx.Format = FormatFASTA
				state = inName
			case '@':
				if idx.Format == FormatFASTA {
					return fail("Found '@' in a FASTA file, error at line %d", lineNum)
				}
				idx.Format = FormatFASTQ
				state = inName
			case '\r':
				if c = src.getc(); c == '\n' {
					lineNum++
				} else {
					return fail("Format error, carriage return not followed by new line at line %d", lineNum)
				}
			case '\n':
				lineNum++
			default:
				if isPrint(c) {
					return fail("Format error, unexpected \"%c\" at line %d", c, lineNum)
				}
				return fail("Format error, unexpected character at line %d", lineNum)
			}
		case inName:
			if readDone {
				if insert() != nil {
					return nil, errors.New("build failed")
				}
				readDone = false
			}
			name = name[:0]
			haveName = true
			for {
				if !isSpaceC(c) {
					name = append(name, byte(c))
				} else if len(name) > 0 || c == '\n' {
					break
				}
				if c = src.getc(); c < 0 {
					break
				}
			}
			if c < 0 {
				return fail("The last entry '%s' has no sequence at line %d", name, lineNum)
			}
			if c != '\n' {
				for {
					if c = src.getc(); c < 0 || c == '\n' {
						break
					}
				}
			}
			state = inSeq
			seqLen, qualLen, charLen, lineLen = 0, 0, 0, 0
			seqOffset = src.pos
			lineNum++
		case inSeq:
			if idx.Format == FormatFASTA {
				if c == '\n' {
					state = outRead
					lineNum++
					continue
				} else if c == '>' {
					state = inName
					continue
				}
			} else if idx.Format == FormatFASTQ {
				if c == '+' {
					state = inQual
					for {
						if c = src.getc(); c < 0 || c == '\n' {
							break
						}
					}
					qualOffset = src.pos
					lineNum++
					continue
				} else if c == '\n' {
					return fail("Inlined empty line is not allowed in sequence '%s' at line %d", name, lineNum)
				}
			}
			ll, cl = 0, 0
			if idx.Format == FormatFASTA {
				readDone = true
			}
			for {
				ll++
				if isGraph(c) {
					cl++
				}
				if c = src.getc(); c < 0 || c == '\n' {
					break
				}
			}
			ll++
			seqLen += cl
			if lineLen == 0 {
				lineLen = ll
				charLen = cl
			} else if lineLen > ll {
				if idx.Format == FormatFASTA {
					state = outRead
				} else {
					state = seqEnd
				}
			} else if lineLen < ll {
				return fail("Different line length in sequence '%s' at line %d", name, lineNum)
			}
			lineNum++
		case seqEnd:
			if c == '+' {
				state = inQual
				for {
					if c = src.getc(); c < 0 || c == '\n' {
						break
					}
				}
				qualOffset = src.pos
				lineNum++
			} else {
				return fail("Format error, expecting '+', got '%c' at line %d", c, lineNum)
			}
		case inQual:
			if c == '\n' {
				if !readDone {
					return fail("Inlined empty line is not allowed in quality of sequence '%s' at line %d", name, lineNum)
				}
				state = outRead
				lineNum++
				continue
			} else if c == '@' && readDone {
				state = inName
				continue
			}
			ll, cl = 0, 0
			for {
				ll++
				if isGraph(c) {
					cl++
				}
				if c = src.getc(); c < 0 || c == '\n' {
					break
				}
			}
			ll++
			qualLen += cl
			if lineLen < ll {
				return fail("Quality line length too long in '%s' at line %d", name, lineNum)
			} else if qualLen == seqLen {
				readDone = true
			} else if qualLen > seqLen {
				return fail("Quality length longer than sequence in '%s' at line %d", name, lineNum)
			} else if lineLen > ll {
				return fail("Quality line length too short in '%s' at line %d", name, lineNum)
			}
			lineNum++
		}
	}
	if readDone {
		if insert() != nil {
			return nil, errors.New("build failed")
		}
	} else {
		return fail("File truncated at line %d", lineNum)
	}
	return idx, nil
}

// AppendFai appends the .fai text (fai_save).
func (idx *Index) AppendFai(dst []byte) []byte {
	for _, e := range idx.Entries {
		dst = append(dst, e.Name...)
		for _, v := range []uint64{e.Len, e.SeqOffset, e.LineBlen, e.LineBlen + uint64(e.LineExtra)} {
			dst = append(dst, '\t')
			dst = strconv.AppendUint(dst, v, 10)
		}
		if idx.Format != FormatFASTA {
			dst = append(dst, '\t')
			dst = strconv.AppendUint(dst, e.QualOffset, 10)
		}
		dst = append(dst, '\n')
	}
	return dst
}

// Compression of a file as bgzf_open sees it.
const (
	plainFile = iota
	bgzfFile
	gzipFile
)

func detect(f *os.File) int {
	var h [18]byte
	n, _ := f.ReadAt(h[:], 0)
	if n != 18 || h[0] != 0x1f || h[1] != 0x8b {
		return plainFile
	}
	if h[3]&4 != 0 && binary.LittleEndian.Uint16(h[10:]) == 6 && h[12] == 'B' && h[13] == 'C' &&
		binary.LittleEndian.Uint16(h[14:]) == 2 {
		return bgzfFile
	}
	return gzipFile
}

// gziEntry is one bgzidx1_t.
type gziEntry struct{ caddr, uaddr uint64 }

// gziScan lists the non-empty BGZF blocks of a file with the uncompressed
// offset at which each starts, as bgzf_index_add_block records them while
// reading (empty blocks are skipped by bgzf_read_block).
func gziScan(f *os.File) ([]gziEntry, error) {
	fi, err := f.Stat()
	if err != nil {
		return nil, err
	}
	size := uint64(fi.Size())
	var out []gziEntry
	var caddr, uaddr uint64
	var h [18]byte
	var tail [4]byte
	for caddr < size {
		if _, err := f.ReadAt(h[:], int64(caddr)); err != nil {
			return nil, err
		}
		bsize := uint64(binary.LittleEndian.Uint16(h[16:])) + 1
		if _, err := f.ReadAt(tail[:], int64(caddr+bsize-4)); err != nil {
			return nil, err
		}
		isize := uint64(binary.LittleEndian.Uint32(tail[:]))
		if isize > 0 {
			out = append(out, gziEntry{caddr, uaddr})
			uaddr += isize
		}
		caddr += bsize
	}
	return out, nil
}

// appendGzi is bgzf_index_dump_hfile for an index built while reading: the
// count without the first block, then (compressed, uncompressed) offsets.
func appendGzi(dst []byte, e []gziEntry) []byte {
	n := uint64(0)
	if len(e) > 0 {
		n = uint64(len(e) - 1)
	}
	dst = binary.LittleEndian.AppendUint64(dst, n)
	for _, x := range e[min(1, len(e)):] {
		dst = binary.LittleEndian.AppendUint64(dst, x.caddr)
		dst = binary.LittleEndian.AppendUint64(dst, x.uaddr)
	}
	return dst
}

// Build is fai_build3: it indexes fn and writes fnfai (default fn.fai) and,
// for BGZF input, fngzi (default fn.gzi).
func Build(fn, fnfai, fngzi string) error {
	f, err := os.Open(fn)
	if err != nil {
		logf("E", "fai_build3_core", "Failed to open the file %s : %v", fn, err)
		return err
	}
	defer f.Close()
	comp := detect(f)
	src := &byteSource{}
	switch comp {
	case plainFile:
		src.r = bufio.NewReaderSize(f, 1<<16)
	case gzipFile:
		logf("E", "fai_build_core", "File truncated at line 1")
		logf("E", "fai_build3_core", "Cannot index files compressed with gzip, please use bgzip")
		return errors.New("gzip")
	case bgzfFile:
		bg := hts.NewBGZFReader(f, f, 0)
		defer bg.Close()
		src.r = bufio.NewReaderSize(bg, 1<<16)
	}
	idx, err := buildCore(src)
	if err != nil {
		return err
	}
	if fnfai == "" {
		fnfai = fn + ".fai"
	}
	if fngzi == "" {
		fngzi = fn + ".gzi"
	}
	if comp == bgzfFile {
		ents, err := gziScan(f)
		if err != nil {
			logf("E", "fai_build3_core", "Failed to make bgzf index %s", fngzi)
			return err
		}
		if err := os.WriteFile(fngzi, appendGzi(nil, ents), 0o644); err != nil {
			logf("E", "bgzf_index_dump", "Error opening %s : %v", fngzi, err)
			logf("E", "fai_build3_core", "Failed to make bgzf index %s", fngzi)
			return err
		}
	}
	file := "FASTA"
	if idx.Format != FormatFASTA {
		file = "FASTQ"
	}
	if err := os.WriteFile(fnfai, idx.AppendFai(nil), 0o644); err != nil {
		logf("E", "fai_build3_core", "Failed to open %s index %s : %v", file, fnfai, err)
		return err
	}
	return nil
}

// ReadFai is fai_read.
func ReadFai(fnfai string, format int) (*Index, error) {
	data, err := os.ReadFile(fnfai)
	if err != nil {
		return nil, err
	}
	idx := newIndex()
	idx.Format = format
	lnum := 1
	for len(data) > 0 {
		// hgetln with a 64 KiB buffer: lines are read in pieces of at most
		// 0xffff bytes.
		k := bytes.IndexByte(data, '\n')
		var line []byte
		if k < 0 {
			line = data
		} else {
			line = data[:k+1]
		}
		if len(line) > 0xffff {
			line = line[:0xffff]
		}
		data = data[len(line):]
		p := 0
		for p < len(line) && line[p] != 0 && !isSpaceC(int(line[p])) {
			p++
		}
		name := string(line[:p])
		rest := ""
		if p < len(line) {
			rest = string(line[p+1:])
			if z := bytes.IndexByte([]byte(rest), 0); z >= 0 {
				rest = rest[:z]
			}
		}
		want := 4
		if format != FormatFASTA {
			want = 5
		}
		vals, n := scanU64(rest, want)
		if n != want {
			if format == FormatFASTA {
				logf("E", "fai_read", "Could not understand FASTA index %s line %d", fnfai, lnum)
			} else if n == 4 {
				logf("E", "fai_read", "Possibly this is a FASTA index, try using faidx.  Problem in %s line %d", fnfai, lnum)
			} else {
				logf("E", "fai_read", "Could not understand FASTQ index %s line %d", fnfai, lnum)
			}
			return nil, errors.New("bad index")
		}
		var qual uint64
		if want == 5 {
			qual = vals[4]
		}
		if err := idx.insert(&name, vals[0], vals[3], vals[2], vals[1], qual); err != nil {
			return nil, err
		}
		if line[len(line)-1] == '\n' {
			lnum++
		}
	}
	return idx, nil
}

// scanU64 is sscanf("%llu%llu...") on up to n values: whitespace skipped,
// optional sign, decimal digits; it returns the values and how many parsed.
func scanU64(s string, n int) ([]uint64, int) {
	out := make([]uint64, n)
	i := 0
	for k := 0; k < n; k++ {
		for i < len(s) && isSpaceC(int(s[i])) {
			i++
		}
		neg := false
		if i < len(s) && (s[i] == '+' || s[i] == '-') {
			neg = s[i] == '-'
			i++
		}
		st := i
		var v uint64
		over := false
		for i < len(s) && s[i] >= '0' && s[i] <= '9' {
			d := uint64(s[i] - '0')
			if v > (^uint64(0)-d)/10 {
				over = true
			}
			v = v*10 + d
			i++
		}
		if i == st {
			return out, k
		}
		if over {
			v = ^uint64(0)
		}
		if neg {
			v = -v
		}
		out[k] = v
	}
	return out, n
}
