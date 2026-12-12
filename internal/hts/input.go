package hts

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"encoding/binary"
	"errors"
	"io"
	"os"

	"github.com/biogo/hts/bgzf"
)

// Format is the detected content format of an input (hts_detect_format2).
type Format int

const (
	FormatUnknown Format = iota
	FormatEmpty
	FormatBAM
	FormatSAM
	FormatText
)

// Compression of an input.
type Compression int

const (
	NoCompression Compression = iota
	Gzip
	BGZF
)

// Input is an opened file (or standard input) after format detection, read
// through biogo's BGZF reader.
type Input struct {
	Name        string
	Format      Format
	Compression Compression

	f        *os.File
	src      io.Reader
	seekable bool
	threads  int

	bg  *bgzf.Reader
	err error

	// readErr is set once a read failed (htslib's fp->errcode), which makes
	// bgzf_close, and so hts_close, fail.
	readErr error

	// stream buffers reads for sequential use (no Tell or Seek).
	stream *bufio.Reader

	// Size of the gzip member starting at a file offset, read from the
	// raw file to normalise virtual offsets as htslib's bgzf_tell does.
	bsize map[int64]int64
}

// IsSequence reports whether the input is sequence data (format category
// sequence_data in htslib); only BAM here.
func (in *Input) IsSequence() bool { return in.Format == FormatBAM || in.Format == FormatSAM }

// Open opens name ("-" is standard input) and detects its format. threads
// is the number of concurrent BGZF decompressors biogo may use.
func Open(name string, threads int) (*Input, error) {
	in := &Input{Name: name, threads: threads, bsize: map[int64]int64{}}
	var peek func(n int) []byte
	if name == "-" {
		in.f = os.Stdin
		br := bufio.NewReaderSize(os.Stdin, 1<<16)
		in.src = br
		peek = func(n int) []byte {
			b, _ := br.Peek(n)
			return b
		}
	} else {
		f, err := os.Open(name)
		if err != nil {
			return nil, err
		}
		if fi, err := f.Stat(); err == nil && fi.IsDir() {
			f.Close()
			return nil, &os.PathError{Op: "open", Path: name, Err: errors.New("is a directory")}
		}
		in.f = f
		in.src = f
		in.seekable = true
		peek = func(n int) []byte {
			b := make([]byte, n)
			k, _ := f.ReadAt(b, 0)
			return b[:k]
		}
	}
	s := peek(18)
	var d []byte
	if len(s) >= 2 && s[0] == 0x1f && s[1] == 0x8b {
		in.Compression = Gzip
		if len(s) >= 18 && s[3]&4 != 0 && string(s[12:16]) == "BC\x02\x00" {
			in.Compression = BGZF
		}
		d = peekGzip(peek(2048), 1024)
	} else {
		d = peek(1024)
	}
	switch {
	case len(d) == 0:
		in.Format = FormatEmpty
	case len(d) >= 4 && string(d[:4]) == "BAM\x01":
		in.Format = FormatBAM
	case looksLikeSAM(d):
		in.Format = FormatSAM
	default:
		in.Format = FormatText
	}
	return in, nil
}

// peekGzip inflates the start of a (possibly multi-member) gzip stream, as
// htslib's decompress_peek_gz does, ignoring errors.
func peekGzip(raw []byte, n int) []byte {
	zr, err := gzip.NewReader(bytes.NewReader(raw))
	if err != nil {
		return nil
	}
	out := make([]byte, n)
	k, _ := io.ReadFull(zr, out)
	return out[:k]
}

func looksLikeSAM(d []byte) bool {
	if len(d) >= 4 && d[0] == '@' && d[3] == '\t' {
		switch string(d[1:3]) {
		case "HD", "SQ", "RG", "PG", "CO":
			return true
		}
	}
	return false
}

// Close releases the input. Like bgzf_close it fails when a read failed.
func (in *Input) Close() error {
	if in.bg != nil {
		in.bg.Close()
	}
	if in.f != nil && in.f != os.Stdin {
		if err := in.f.Close(); err != nil {
			return err
		}
	}
	return in.readErr
}

// start creates the BGZF reader on first use.
func (in *Input) start() error {
	if in.bg != nil || in.err != nil {
		return in.err
	}
	if in.Compression != BGZF {
		in.err = errors.New("not BGZF compressed")
		return in.err
	}
	bg, err := bgzf.NewReader(in.src, in.threads)
	if err != nil {
		in.err = err
		in.readErr = err
		return err
	}
	in.bg = bg
	return nil
}

// Read reads exactly len(p) bytes unless the stream ends or fails, like
// htslib's bgzf_read: it returns the number of bytes read, and an error only
// when the stream is damaged (a clean end of data is n < len(p), nil).
// biogo also rejects blocks whose ISIZE is wrong, which htslib accepts; no
// workaround (findings/biogo-bgzf-isize-mismatch.md).
func (in *Input) Read(p []byte) (int, error) {
	if err := in.start(); err != nil {
		return 0, err
	}
	var r io.Reader = in.bg
	if in.stream != nil {
		r = in.stream
	}
	n := 0
	for n < len(p) {
		k, err := r.Read(p[n:])
		n += k
		if err != nil {
			if err == io.EOF {
				return n, nil
			}
			in.readErr = err
			return n, err
		}
		if k == 0 {
			return n, nil
		}
	}
	return n, nil
}

// Stream switches the input to buffered sequential reading: faster for
// record-by-record reads, but Tell and Seek may no longer be used.
func (in *Input) Stream() {
	if in.start() == nil && in.stream == nil {
		in.stream = bufio.NewReaderSize(in.bg, 1<<16)
	}
}

// Tell returns the virtual offset of the next byte to read, normalised as
// htslib's bgzf_tell: at the end of a block it points at the start of the
// next block, offset 0. biogo's LastChunk().End keeps (block, length)
// instead; see findings/biogo-bgzf-virtual-offset-block-end.md.
func (in *Input) Tell() uint64 {
	if in.bg == nil {
		return 0
	}
	if in.stream != nil {
		panic("hts: Tell on a streaming input")
	}
	end := in.bg.LastChunk().End
	if in.bg.BlockLen() == 0 && end.Block > 0 {
		// findings/biogo-bgzf-virtual-offset-block-end.md
		if next, ok := in.nextBlock(end.File); ok {
			return uint64(next) << 16
		}
	}
	return uint64(end.File)<<16 | uint64(end.Block)
}

// nextBlock returns the file offset after the block at base, from the block's
// own BSIZE field: biogo's Reader.Header can be stale after Seek.
// findings/biogo-bgzf-seek-stale-header.md
func (in *Input) nextBlock(base int64) (int64, bool) {
	if sz, ok := in.bsize[base]; ok {
		return base + sz, true
	}
	if !in.seekable {
		return 0, false
	}
	var h [18]byte
	if _, err := in.f.ReadAt(h[:], base); err != nil {
		return 0, false
	}
	sz := int64(binary.LittleEndian.Uint16(h[16:])) + 1
	in.bsize[base] = sz
	return base + sz, true
}

// Seek moves to a virtual offset.
func (in *Input) Seek(voff uint64) error {
	if err := in.start(); err != nil {
		return err
	}
	if in.stream != nil {
		panic("hts: Seek on a streaming input")
	}
	return in.bg.Seek(bgzf.Offset{File: int64(voff >> 16), Block: uint16(voff & 0xffff)})
}

var eofMarker = []byte("\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00")

// CheckEOF is htslib's hts_check_EOF: 1 when the BGZF EOF marker is present,
// 0 when missing, 2 when the input cannot seek, 3 when the format has no
// EOF marker, -1 on error.
func (in *Input) CheckEOF() int {
	if in.Compression != BGZF {
		return 3
	}
	if !in.seekable {
		// Standard input redirected from a file can still seek.
		fi, err := in.f.Stat()
		if err != nil || !fi.Mode().IsRegular() {
			return 2
		}
	}
	fi, err := in.f.Stat()
	if err != nil {
		return -1
	}
	size := fi.Size()
	if size < 28 {
		return 0
	}
	var b [28]byte
	if _, err := in.f.ReadAt(b[:], size-28); err != nil {
		return -1
	}
	if bytes.Equal(b[:], eofMarker) {
		return 1
	}
	return 0
}
