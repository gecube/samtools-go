package hts

// A BGZF reader and writer over github.com/klauspost/compress/flate, with
// htslib's semantics (bgzf.c): empty blocks are skipped, the CRC32 is
// checked but ISIZE is not, virtual offsets are normalised at block ends,
// and -@ N decides the number of decompression / compression workers (0 =
// synchronous, no extra goroutines). It replaces biogo's bgzf package, which
// decodes through compress/gzip (findings/biogo-bgzf-compress-gzip-throughput.md).

import (
	"bufio"
	"bytes"
	"encoding/binary"
	"errors"
	"fmt"
	"hash/crc32"
	"io"
	"sync"

	"github.com/klauspost/compress/flate"
)

const (
	bgzfMaxBlock   = 0x10000 // BGZF_MAX_BLOCK_SIZE
	bgzfBlockData  = 0xff00  // BGZF_BLOCK_SIZE: uncompressed bytes per written block
	bgzfHeaderLen  = 18
	bgzfFooterLen  = 8
	bgzfReadBuffer = 1 << 20
)

var (
	errBGZFHeader    = errors.New("bgzf: invalid BGZF header")
	errBGZFTruncated = errors.New("bgzf: truncated block")
	errBGZFCRC       = errors.New("bgzf: CRC32 checksum mismatch")
	errBGZFInflate   = errors.New("bgzf: inflate failed")
	errBGZFSeek      = errors.New("bgzf: cannot seek")
)

// block is one decoded BGZF block.
type block struct {
	base  int64 // file offset of the block
	csize int64 // compressed size (BSIZE+1)
	data  []byte
	err   error // set when the block could not be read or decoded
	eof   bool  // no more blocks
}

// rawBlock reads the next compressed block from r at file offset base
// (bgzf_read_block's header and data reads). eof is set at a clean end.
func rawBlock(r *bufio.Reader, base int64) (raw []byte, eof bool, err error) {
	var h [bgzfHeaderLen]byte
	n, err := io.ReadFull(r, h[:])
	if n == 0 && (err == io.EOF || err == io.ErrUnexpectedEOF) {
		return nil, true, nil
	}
	if n != bgzfHeaderLen {
		return nil, false, fmt.Errorf("%w at offset %d", errBGZFHeader, base)
	}
	// check_header: gzip magic and deflate; BGZF needs FEXTRA, XLEN 6, BC.
	if h[0] != 31 || h[1] != 139 || h[2] != 8 || h[3]&4 == 0 ||
		binary.LittleEndian.Uint16(h[10:]) != 6 || h[12] != 'B' || h[13] != 'C' ||
		binary.LittleEndian.Uint16(h[14:]) != 2 {
		return nil, false, fmt.Errorf("%w at offset %d", errBGZFHeader, base)
	}
	size := int(binary.LittleEndian.Uint16(h[16:])) + 1
	if size < bgzfHeaderLen+bgzfFooterLen {
		return nil, false, fmt.Errorf("%w at offset %d", errBGZFHeader, base)
	}
	raw = make([]byte, size)
	copy(raw, h[:])
	if k, _ := io.ReadFull(r, raw[bgzfHeaderLen:]); k != size-bgzfHeaderLen {
		return nil, false, fmt.Errorf("%w at offset %d", errBGZFTruncated, base)
	}
	return raw, false, nil
}

// inflater decodes BGZF blocks; one per goroutine.
type inflater struct {
	z   *Inflater
	fr  io.ReadCloser // klauspost's decoder, for tests that compare with it
	src bytes.Reader
}

func newInflater() *inflater {
	return &inflater{z: new(Inflater)}
}

func newBufReader(r io.Reader) *bufio.Reader { return bufio.NewReaderSize(r, bgzfReadBuffer) }

// inflate is inflate_block / bgzf_uncompress: raw deflate into at most 64
// KiB (inflate.go), then the CRC32 check. ISIZE is not checked.
func (z *inflater) inflate(raw []byte, base int64) ([]byte, error) {
	payload := raw[bgzfHeaderLen : len(raw)-bgzfFooterLen]
	crc := binary.LittleEndian.Uint32(raw[len(raw)-8:])
	out := blockPool.Get().([]byte)
	n, err := z.z.Inflate(out[:bgzfMaxBlock], payload)
	if err != nil {
		blockPool.Put(out)
		return nil, fmt.Errorf("%w at offset %d: %v", errBGZFInflate, base, err)
	}
	if crc32.ChecksumIEEE(out[:n]) != crc {
		blockPool.Put(out)
		return nil, fmt.Errorf("%w at offset %d", errBGZFCRC, base)
	}
	return out[:n], nil
}

// inflateKlauspost is inflate with klauspost's decoder (the reference the tests compare inflate.go with).
func (z *inflater) inflateKlauspost(raw []byte, base int64) ([]byte, error) {
	if z.fr == nil {
		z.fr = flate.NewReader(nil)
	}
	payload := raw[bgzfHeaderLen : len(raw)-bgzfFooterLen]
	crc := binary.LittleEndian.Uint32(raw[len(raw)-8:])
	z.src.Reset(payload)
	z.fr.(flate.Resetter).Reset(&z.src, nil)
	out := blockPool.Get().([]byte)
	n := 0
	for {
		k, err := z.fr.Read(out[n:])
		n += k
		if err == io.EOF {
			break
		}
		if err != nil {
			return nil, fmt.Errorf("%w at offset %d: %v", errBGZFInflate, base, err)
		}
		if n == len(out) {
			var one [1]byte
			if k, err := z.fr.Read(one[:]); k > 0 || (err != nil && err != io.EOF) {
				return nil, fmt.Errorf("%w at offset %d: block too large", errBGZFInflate, base)
			}
			break
		}
	}
	if crc32.ChecksumIEEE(out[:n]) != crc {
		blockPool.Put(out)
		return nil, fmt.Errorf("%w at offset %d", errBGZFCRC, base)
	}
	return out[:n], nil
}

// blockPool recycles 64 KiB block buffers.
var blockPool = sync.Pool{New: func() any { return make([]byte, bgzfMaxBlock) }}

// BGZFReader reads a BGZF stream with htslib's bgzf_read semantics.
type BGZFReader struct {
	src     io.Reader   // sequential source (stdin)
	ra      io.ReaderAt // random access source (files), nil for stdin
	workers int

	cur    *block
	off    int   // read position in cur.data
	next   int64 // file offset of the block after cur (or where reading starts)
	err    error // sticky error
	ateof  bool
	inflat *inflater // workers == 0

	// bgzf_read_block's report of a missing EOF block at the end of the data,
	// for BAM (ReadHeader sets checkEnd): lastEmpty is fp->last_block_eof,
	// noEOFBlock fp->no_eof_block (bgzf_check_EOF found none, or reported).
	checkEnd, lastEmpty, noEOFBlock bool

	// sequential reading state: br reads raw blocks starting at rbase.
	br    *bufio.Reader
	rbase int64

	// read-ahead (workers > 0)
	queue chan *pending
	stop  chan struct{}
	wg    sync.WaitGroup
}

type pending struct {
	done chan struct{}
	b    *block
}

// NewBGZFReader reads BGZF from r (a file when ra is not nil, then reads
// use ra and r is ignored) with workers decompression goroutines.
func NewBGZFReader(r io.Reader, ra io.ReaderAt, workers int) *BGZFReader {
	return &BGZFReader{src: r, ra: ra, workers: max(workers, 0)}
}

func (z *BGZFReader) rawReader(at int64) *bufio.Reader {
	if z.ra != nil {
		return bufio.NewReaderSize(io.NewSectionReader(z.ra, at, 1<<62), bgzfReadBuffer)
	}
	return bufio.NewReaderSize(z.src, bgzfReadBuffer)
}

// startAt positions sequential reading at file offset at.
func (z *BGZFReader) startAt(at int64) {
	z.stopAhead()
	z.br = z.rawReader(at)
	z.rbase = at
	z.next = at
	if z.workers > 0 {
		z.startAhead()
	}
}

// readBlock reads and decodes the next block synchronously.
func (z *BGZFReader) readBlock() *block {
	base := z.rbase
	raw, eof, err := rawBlock(z.br, base)
	if eof {
		return &block{base: base, eof: true}
	}
	if err != nil {
		return &block{base: base, err: err}
	}
	z.rbase += int64(len(raw))
	if z.inflat == nil {
		z.inflat = newInflater()
	}
	data, err := z.inflat.inflate(raw, base)
	return &block{base: base, csize: int64(len(raw)), data: data, err: err}
}

// startAhead starts a fetcher that reads raw blocks in order and hands them
// to z.workers decoders; results are consumed in order from z.queue.
func (z *BGZFReader) startAhead() {
	z.queue = make(chan *pending, 2*z.workers)
	z.stop = make(chan struct{})
	jobs := make(chan func(*inflater), z.workers)
	stop, queue, br, base := z.stop, z.queue, z.br, z.rbase
	z.wg.Add(1 + z.workers)
	for i := 0; i < z.workers; i++ {
		go func() {
			defer z.wg.Done()
			inf := newInflater()
			for j := range jobs {
				j(inf)
			}
		}()
	}
	go func() {
		defer z.wg.Done()
		defer close(jobs)
		defer close(queue)
		for {
			raw, eof, err := rawBlock(br, base)
			p := &pending{done: make(chan struct{})}
			switch {
			case eof:
				p.b = &block{base: base, eof: true}
				close(p.done)
			case err != nil:
				p.b = &block{base: base, err: err}
				close(p.done)
			default:
				b := &block{base: base, csize: int64(len(raw))}
				p.b = b
				select {
				case jobs <- func(inf *inflater) {
					b.data, b.err = inf.inflate(raw, b.base)
					close(p.done)
				}:
				case <-stop:
					return
				}
			}
			select {
			case queue <- p:
			case <-stop:
				return
			}
			if eof || err != nil {
				return
			}
			base += int64(len(raw))
		}
	}()
}

func (z *BGZFReader) stopAhead() {
	if z.stop == nil {
		return
	}
	close(z.stop)
	for range z.queue {
	}
	z.wg.Wait()
	z.stop, z.queue = nil, nil
}

// nextBlock moves to the next non-empty block (bgzf_read_block). It returns
// false at the end of data or on error (z.err set).
func (z *BGZFReader) nextBlock() bool {
	if z.err != nil || z.ateof {
		return false
	}
	if z.br == nil {
		z.startAt(z.next)
	}
	for {
		var b *block
		if z.workers > 0 {
			p, ok := <-z.queue
			if !ok {
				z.ateof = true
				return false
			}
			<-p.done
			b = p.b
		} else {
			b = z.readBlock()
		}
		if b.eof {
			z.ateof = true
			if z.checkEnd && !z.lastEmpty && !z.noEOFBlock {
				z.noEOFBlock = true
				Warn("bgzf_read_block] EOF marker is absent. The input may be truncated")
			}
			return false
		}
		if b.err != nil {
			z.err = b.err
			return false
		}
		z.lastEmpty = len(b.data) == 0
		if len(b.data) == 0 {
			// Empty block: keep going. htslib's block_address only moves to a
			// block with data, so at the end bgzf_tell stays at the end of the
			// last data block (the start of the trailing empty blocks).
			continue
		}
		z.next = b.base + b.csize
		if z.cur != nil && cap(z.cur.data) == bgzfMaxBlock {
			blockPool.Put(z.cur.data[:bgzfMaxBlock])
		}
		z.cur, z.off = b, 0
		return true
	}
}

// Read implements io.Reader: data from successive blocks, io.EOF at the
// end, an error when a block is damaged (after the data before it).
func (z *BGZFReader) Read(p []byte) (int, error) {
	n := 0
	for n < len(p) {
		if z.cur == nil || z.off == len(z.cur.data) {
			if !z.nextBlock() {
				break
			}
		}
		k := copy(p[n:], z.cur.data[z.off:])
		z.off += k
		n += k
	}
	if n > 0 {
		return n, nil
	}
	if z.err != nil {
		return 0, z.err
	}
	return 0, io.EOF
}

// Tell is bgzf_tell: (block << 16 | offset), (next block, 0) at a block end.
func (z *BGZFReader) Tell() uint64 {
	if z.cur == nil || z.off == len(z.cur.data) {
		return uint64(z.next) << 16
	}
	return uint64(z.cur.base)<<16 | uint64(z.off)
}

// BlockLen is the number of bytes left in the current block.
func (z *BGZFReader) BlockLen() int {
	if z.cur == nil {
		return 0
	}
	return len(z.cur.data) - z.off
}

// Seek is bgzf_seek to a virtual offset.
func (z *BGZFReader) Seek(voff uint64) error {
	if z.ra == nil {
		return errBGZFSeek
	}
	base, off := int64(voff>>16), int(voff&0xffff)
	if z.cur != nil && z.cur.base == base {
		if off > len(z.cur.data) {
			return errBGZFSeek
		}
		z.off = off
		return nil
	}
	if z.br != nil && z.err == nil && !z.ateof && base == z.next {
		// The next block: keep the read-ahead.
		if !z.nextBlock() {
			if z.err != nil {
				return z.err
			}
			if off == 0 {
				return nil
			}
			return errBGZFSeek
		}
		if off > len(z.cur.data) {
			return errBGZFSeek
		}
		z.off = off
		return nil
	}
	z.err, z.ateof, z.cur = nil, false, nil
	z.startAt(base)
	if !z.nextBlock() {
		if z.err != nil {
			return z.err
		}
		if off == 0 {
			return nil
		}
		return errBGZFSeek
	}
	if off > len(z.cur.data) {
		return errBGZFSeek
	}
	z.off = off
	return nil
}

// Close stops read-ahead.
func (z *BGZFReader) Close() error {
	z.stopAhead()
	return nil
}

// BGZFWriter writes BGZF blocks of at most 0xff00 uncompressed bytes with
// workers compression goroutines (0: compress in the caller), in order.
type BGZFWriter struct {
	w       io.Writer
	level   int
	workers int
	buf     []byte
	def     *deflater
	err     error

	jobs  chan *outBlock
	order chan *outBlock
	wdone chan struct{}
	mu    sync.Mutex
	inq   sync.WaitGroup
}

type outBlock struct {
	data []byte
	out  []byte
	done chan struct{}
}

type deflater struct {
	fw    *flate.Writer
	level int
	buf   bytes.Buffer
}

func newDeflater(level int) *deflater {
	d := &deflater{level: level}
	if level != 0 {
		d.fw, _ = flate.NewWriter(&d.buf, level)
	}
	return d
}

// block is bgzf_compress: a complete BGZF block for data.
func (d *deflater) block(data []byte) []byte {
	var payload []byte
	if d.level != 0 {
		d.buf.Reset()
		d.fw.Reset(&d.buf)
		d.fw.Write(data)
		d.fw.Close()
		payload = d.buf.Bytes()
	}
	if d.level == 0 || len(payload)+bgzfHeaderLen+bgzfFooterLen > bgzfMaxBlock {
		// A stored block (BFINAL=1, BTYPE=00), as htslib writes for level 0.
		payload = make([]byte, 5+len(data))
		payload[0] = 1
		binary.LittleEndian.PutUint16(payload[1:], uint16(len(data)))
		binary.LittleEndian.PutUint16(payload[3:], ^uint16(len(data)))
		copy(payload[5:], data)
	}
	out := make([]byte, 0, bgzfHeaderLen+len(payload)+bgzfFooterLen)
	out = append(out, 31, 139, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 'B', 'C', 2, 0)
	out = binary.LittleEndian.AppendUint16(out, uint16(bgzfHeaderLen+len(payload)+bgzfFooterLen-1))
	out = append(out, payload...)
	out = binary.LittleEndian.AppendUint32(out, crc32.ChecksumIEEE(data))
	out = binary.LittleEndian.AppendUint32(out, uint32(len(data)))
	return out
}

// NewBGZFWriter writes BGZF to w. level -1 is the default, 0 stores, 1..9
// compress. htslib's default is libdeflate level 7 (its map of zlib level
// 6). The default here is klauspost level 6: on aligner-like BAM data it is
// about 2x faster than libdeflate 7 for output about 2% larger, while
// klauspost 7 (lazy matching) is 3x slower than its level 6 for 0.1% less
// (spec/perf.tsv; PERFORMANCE.md in hts-conformance).
func NewBGZFWriter(w io.Writer, level, workers int) *BGZFWriter {
	if level < 0 || level > 9 {
		level = 6
	}
	z := &BGZFWriter{w: w, level: level, workers: max(workers, 0), buf: make([]byte, 0, bgzfBlockData)}
	if z.workers == 0 {
		z.def = newDeflater(level)
		return z
	}
	z.jobs = make(chan *outBlock, z.workers)
	z.order = make(chan *outBlock, 2*z.workers)
	z.wdone = make(chan struct{})
	for i := 0; i < z.workers; i++ {
		go func() {
			d := newDeflater(level)
			for b := range z.jobs {
				b.out = d.block(b.data)
				close(b.done)
			}
		}()
	}
	go func() {
		defer close(z.wdone)
		for b := range z.order {
			<-b.done
			if z.getErr() == nil {
				if _, err := z.w.Write(b.out); err != nil {
					z.setErr(err)
				}
			}
			z.inq.Done()
		}
	}()
	return z
}

func (z *BGZFWriter) getErr() error {
	z.mu.Lock()
	defer z.mu.Unlock()
	return z.err
}

func (z *BGZFWriter) setErr(err error) {
	z.mu.Lock()
	if z.err == nil {
		z.err = err
	}
	z.mu.Unlock()
}

func (z *BGZFWriter) emit() error {
	if len(z.buf) == 0 {
		return z.getErr()
	}
	data := z.buf
	z.buf = make([]byte, 0, bgzfBlockData)
	if z.workers == 0 {
		if _, err := z.w.Write(z.def.block(data)); err != nil {
			z.setErr(err)
		}
		return z.getErr()
	}
	b := &outBlock{data: data, done: make(chan struct{})}
	z.inq.Add(1)
	z.order <- b
	z.jobs <- b
	return z.getErr()
}

// Write buffers p, emitting full blocks.
func (z *BGZFWriter) Write(p []byte) (int, error) {
	n := 0
	for len(p) > 0 {
		k := min(len(p), bgzfBlockData-len(z.buf))
		z.buf = append(z.buf, p[:k]...)
		p = p[k:]
		n += k
		if len(z.buf) == bgzfBlockData {
			if err := z.emit(); err != nil {
				return n, err
			}
		}
	}
	return n, z.getErr()
}

// FlushTry is bgzf_flush_try: end the current block when size more bytes
// would not fit in it, so records do not straddle blocks.
func (z *BGZFWriter) FlushTry(size int) error {
	if len(z.buf)+size > bgzfBlockData {
		return z.emit()
	}
	return z.getErr()
}

// Flush ends the current block (bgzf_flush); with workers it may still be
// compressing: Wait waits for everything emitted to be written.
func (z *BGZFWriter) Flush() error { return z.emit() }

// Wait waits until every emitted block has been written.
func (z *BGZFWriter) Wait() error {
	z.inq.Wait()
	return z.getErr()
}

// Close flushes, waits, and writes the EOF marker block.
func (z *BGZFWriter) Close() error {
	z.emit()
	if z.workers > 0 {
		z.inq.Wait()
		close(z.jobs)
		close(z.order)
		<-z.wdone
	}
	if err := z.getErr(); err != nil {
		return err
	}
	_, err := z.w.Write(eofMarker)
	return err
}

// Deflater is a BGZF block compressor that several single-threaded writers
// may share (collate keeps 64 temporary files open; one compressor each
// would cost more memory than samtools uses).
type Deflater = deflater

// NewDeflater returns a compressor for level (as NewBGZFWriter's).
func NewDeflater(level int) *Deflater {
	if level < 0 || level > 9 {
		level = 6
	}
	return newDeflater(level)
}

// NewBGZFWriterShared is a single-threaded BGZF writer compressing with d.
func NewBGZFWriterShared(w io.Writer, d *Deflater) *BGZFWriter {
	return &BGZFWriter{w: w, level: d.level, buf: make([]byte, 0, bgzfBlockData), def: d}
}
