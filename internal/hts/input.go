package hts

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"errors"
	"io"
	"os"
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
// through the BGZF reader of bgzf.go.
type Input struct {
	Name        string
	Format      Format
	Compression Compression

	f        *os.File
	src      io.Reader
	seekable bool
	threads  int

	bg  *BGZFReader
	err error

	// readErr is set once a read failed (htslib's fp->errcode), which makes
	// bgzf_close, and so hts_close, fail.
	readErr error

	// stream marks sequential use (Tell and Seek are not used then).
	stream bool
}

// IsSequence reports whether the input is sequence data (format category
// sequence_data in htslib); only BAM here.
func (in *Input) IsSequence() bool { return in.Format == FormatBAM || in.Format == FormatSAM }

// Open opens name ("-" is standard input) and detects its format. threads
// is the number of BGZF decompression workers (samtools -@; 0 decompresses
// in the caller).
func Open(name string, threads int) (*Input, error) {
	in := &Input{Name: name, threads: threads}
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
	var ra io.ReaderAt
	if in.seekable {
		ra = in.f
	}
	in.bg = NewBGZFReader(in.src, ra, in.threads)
	return nil
}

// Read reads exactly len(p) bytes unless the stream ends or fails, like
// htslib's bgzf_read: it returns the number of bytes read, and an error only
// when the stream is damaged (a clean end of data is n < len(p), nil).
// Like htslib, and unlike biogo, a wrong ISIZE is not an error
// (findings/biogo-bgzf-isize-mismatch.md).
func (in *Input) Read(p []byte) (int, error) {
	if err := in.start(); err != nil {
		return 0, err
	}
	r := in.bg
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

// Stream marks the input as read sequentially only (kept for callers; the
// reader needs no extra buffering).
func (in *Input) Stream() {
	if in.start() == nil {
		in.stream = true
	}
}

// Tell returns the virtual offset of the next byte to read, normalised as
// htslib's bgzf_tell: at the end of a block it points at the start of the
// next block, offset 0 (biogo's LastChunk().End keeps (block, length):
// findings/biogo-bgzf-virtual-offset-block-end.md).
func (in *Input) Tell() uint64 {
	if in.bg == nil {
		return 0
	}
	return in.bg.Tell()
}

// Seek moves to a virtual offset.
func (in *Input) Seek(voff uint64) error {
	if err := in.start(); err != nil {
		return err
	}
	return in.bg.Seek(voff)
}

// RestOfBlock is the state bam_cat / bam_reheader copy from after reading
// the header: the uncompressed bytes left in the current block, and the file
// offset of the next block (raw copying starts there).
func (in *Input) RestOfBlock() ([]byte, int64, error) {
	if err := in.start(); err != nil {
		return nil, 0, err
	}
	if !in.seekable {
		return nil, 0, errors.New("raw block copy needs a seekable file")
	}
	var rest []byte
	if n := in.bg.BlockLen(); n > 0 {
		rest = make([]byte, n)
		if k, err := in.Read(rest); k != n || err != nil {
			return nil, 0, errors.New("short read")
		}
	}
	return rest, int64(in.bg.Tell() >> 16), nil
}

// File returns the underlying file (for raw copies), nil for stdin.
func (in *Input) File() *os.File {
	if !in.seekable {
		return nil
	}
	return in.f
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
