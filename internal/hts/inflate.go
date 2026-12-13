package hts

// A raw DEFLATE decoder for whole BGZF blocks: the input is one block's deflate stream and the output (at most 64 KiB)
// fits in memory, so there is no streaming state and no window but the output itself. It follows libdeflate's
// design (deflate_decompress.c): a 64-bit bit buffer refilled eight bytes at a time, a litlen table indexed by 11
// bits whose entries carry the base value, the extra-bit count and the codeword length, so one lookup and one
// shift decode a literal or a length with its extra bits, subtables for longer codewords, and matches copied a word
// at a time. Huffman codes are checked as zlib checks them (inflate_table): over-subscribed codes are errors, and an
// incomplete code is accepted only when it is a single codeword of length 1 (or, for distances, empty).

import (
	"encoding/binary"
	"errors"
	"math/bits"
	"unsafe"
)

var (
	errInflateData      = errors.New("invalid deflate data")
	errInflateTruncated = errors.New("truncated deflate data")
	errInflateTooLarge  = errors.New("block too large")
)

const (
	litlenTableBits = 12
	distTableBits   = 8
	precodeBits     = 7
	maxCodeLen      = 15

	// Entry layout: bits 0-7 the number of bits the entry consumes (codeword + extra bits; for a subtable pointer
	// the main table's bits), bits 8-11 the codeword length within this table, then flags, bits 16-31 the value
	// (literal byte, length or distance base, or subtable start).
	entLiteral  = 1 << 15
	entLit2     = 1 << 6 // a litlen main-table entry that holds two literals (bits 16-23, 24-31)
	entSubtable = 1 << 14
	entEnd      = 1 << 13
	entInvalid  = 1 << 12
)

var lengthBase = [29]uint16{3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115,
	131, 163, 195, 227, 258}
var lengthExtra = [29]uint8{0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0}
var distBase = [30]uint16{1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537,
	2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577}
var distExtra = [30]uint8{0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13,
	13}
var precodeOrder = [19]uint8{16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15}

// Table sizes: the main table plus, at most, one subtable of 2^(15-bits) entries per long codeword prefix.
const (
	litlenTableSize  = 1<<litlenTableBits + 288<<(maxCodeLen-litlenTableBits)
	distTableSize    = 1<<distTableBits + 32<<(maxCodeLen-distTableBits)
	precodeTableSize = 1 << precodeBits
)

// Inflater holds the decode tables; one per goroutine.
type Inflater struct {
	litlen  [litlenTableSize]uint32
	dist    [distTableSize]uint32
	precode [precodeTableSize]uint32
	lens    [288 + 32]uint8
	scratch [1 << litlenTableBits]uint32 // the single-symbol main table while two-literal entries are added
}

var fixedLitlen, fixedDist = func() (*[litlenTableSize]uint32, *[distTableSize]uint32) {
	var lens [288 + 32]uint8
	for i := 0; i < 144; i++ {
		lens[i] = 8
	}
	for i := 144; i < 256; i++ {
		lens[i] = 9
	}
	for i := 256; i < 280; i++ {
		lens[i] = 7
	}
	for i := 280; i < 288; i++ {
		lens[i] = 8
	}
	for i := 288; i < 288+32; i++ {
		lens[i] = 5
	}
	z := new(Inflater)
	if !buildTable(z.litlen[:], lens[:288], litlenTableBits, kindLitlen, z.scratch[:]) || !buildTable(z.dist[:], lens[288:], distTableBits, kindDist, nil) {
		panic("inflate: fixed tables")
	}
	return &z.litlen, &z.dist
}()

const (
	kindLitlen = iota
	kindDist
	kindPrecode
)

// reverseCode is the n-bit codeword in the order the bit stream delivers it (least significant bit first).
func reverseCode(code uint32, n uint) uint32 {
	return uint32(bits.Reverse16(uint16(code))) >> (16 - n)
}

// entryFor is the decode entry of symbol sym, whose codeword is n bits long within its table.
func entryFor(sym int, n uint, kind int) uint32 {
	switch kind {
	case kindLitlen:
		switch {
		case sym < 256:
			return uint32(sym)<<16 | entLiteral | uint32(n)<<8 | uint32(n)
		case sym == 256:
			return entEnd | uint32(n)<<8 | uint32(n)
		case sym < 286:
			i := sym - 257
			return uint32(lengthBase[i])<<16 | uint32(n)<<8 | (uint32(n) + uint32(lengthExtra[i]))
		}
		return entInvalid | uint32(n)<<8 | uint32(n)
	case kindDist:
		if sym < 30 {
			return uint32(distBase[sym])<<16 | uint32(n)<<8 | (uint32(n) + uint32(distExtra[sym]))
		}
		return entInvalid | uint32(n)<<8 | uint32(n)
	}
	return uint32(sym)<<16 | uint32(n)<<8 | uint32(n)
}

// buildTable fills table for the code with these codeword lengths (canonical Huffman, RFC 1951 3.2.2). It returns
// false for an over-subscribed code, or an incomplete one zlib would reject.
func buildTable(table []uint32, lens []uint8, bits uint, kind int, scratch []uint32) bool {
	var count [maxCodeLen + 1]int
	for _, l := range lens {
		count[l]++
	}
	maxLen := uint(0)
	for l := maxCodeLen; l > 0; l-- {
		if count[l] != 0 {
			maxLen = uint(l)
			break
		}
	}
	mainSize := 1 << bits
	if maxLen == 0 {
		// No codewords: only legal for distances (a block of literals). Any lookup is an error.
		for i := 0; i < mainSize; i++ {
			table[i] = entInvalid | uint32(bits)
		}
		return kind == kindDist
	}
	left := 1
	for l := 1; l <= maxCodeLen; l++ {
		left <<= 1
		left -= count[l]
		if left < 0 {
			return false
		}
	}
	if left > 0 && !(maxLen == 1 && kind != kindPrecode) {
		return false
	}
	if left > 0 {
		// A single codeword of length 1: the other half of the table is invalid.
		for i := 0; i < mainSize; i++ {
			table[i] = entInvalid | 1<<8 | 1
		}
	}
	var offs [maxCodeLen + 2]int
	for l := 1; l <= maxCodeLen; l++ {
		offs[l+1] = offs[l] + count[l]
	}
	var sorted [320]uint16
	for sym, l := range lens {
		if l != 0 {
			sorted[offs[l]] = uint16(sym)
			offs[l]++
		}
	}
	// Codewords up to `bits` long go into the main table the way libdeflate fills it: the table grows by doubling
	// (copying itself), which replicates every entry already placed for the next codeword length.
	code := uint32(0)
	i := 0
	tableEnd := 1
	l := uint(1)
	for ; l <= maxLen && l <= bits; l++ {
		copy(table[tableEnd:2*tableEnd], table[:tableEnd])
		tableEnd *= 2
		for k := 0; k < count[l]; k++ {
			table[reverseCode(code, l)] = entryFor(int(sorted[i]), l, kind)
			i++
			code++
		}
		code <<= 1
	}
	for tableEnd < mainSize {
		copy(table[tableEnd:2*tableEnd], table[:tableEnd])
		tableEnd *= 2
	}
	// Longer codewords: a subtable of 2^(maxLen-bits) entries per main-table prefix.
	subBits := uint(0)
	if maxLen > bits {
		subBits = maxLen - bits
	}
	next := mainSize
	curPrefix := uint32(1 << 31)
	subStart := 0
	for ; l <= maxLen; l++ {
		for k := 0; k < count[l]; k++ {
			sym := int(sorted[i])
			i++
			rev := reverseCode(code, l)
			prefix := rev & (1<<bits - 1)
			if prefix != curPrefix {
				curPrefix = prefix
				subStart = next
				next += 1 << subBits
				if next > len(table) {
					return false
				}
				for j := subStart; j < next; j++ {
					table[j] = entInvalid | uint32(subBits)<<8 | uint32(subBits)
				}
				table[prefix] = uint32(subStart)<<16 | entSubtable | uint32(subBits)<<8 | uint32(bits)
			}
			e := entryFor(sym, l-bits, kind)
			for j := int(rev >> bits); j < 1<<subBits; j += 1 << (l - bits) {
				table[subStart+j] = e
			}
			code++
		}
		code <<= 1
	}
	if kind == kindLitlen {
		addDoubles(table[:mainSize], lens, bits, scratch)
	}
	return true
}

// addDoubles turns the main-table entries that start with a literal into two-literal entries where the codeword
// after it is a literal too and both fit in the index bits. For each literal codeword (reversed r1, length l1) the
// entries it owns are r1 + j<<l1, and the symbol after it is the single-symbol entry at j; the inner loop selects
// without branches.
func addDoubles(table []uint32, lens []uint8, bits uint, single []uint32) {
	single = single[:len(table)]
	copy(single, table)
	var count [maxCodeLen + 2]uint32
	for _, l := range lens {
		count[l]++
	}
	// Canonical codes again, for the literals only.
	var next [maxCodeLen + 2]uint32
	code := uint32(0)
	for l := 1; l <= maxCodeLen; l++ {
		code = (code + count[l-1]) << 1
		if l == 1 {
			code = 0
		}
		next[l] = code
	}
	for sym := 0; sym < 256 && sym < len(lens); sym++ {
		l1 := uint(lens[sym])
		if l1 == 0 {
			continue
		}
		c := next[l1]
		next[l1]++
		if l1 >= bits {
			continue
		}
		r1 := reverseCode(c, l1)
		e1 := single[r1]
		rem := uint32(bits - l1)
		base := e1&0x00ff0000 | entLiteral | entLit2 | uint32(l1)<<8
		n := 1 << (bits - l1)
		sub := single[:n]
		for j, e2 := range sub {
			l2 := e2 & 63
			v := e1
			if e2&entLiteral != 0 && e2&entLit2 == 0 && l2 <= rem {
				v = base | (e2>>16&0xff)<<24 | (uint32(l1) + l2)
			}
			table[int(r1)+j<<l1] = v
		}
	}
}

// Inflate decodes the raw deflate stream in into out and returns the number of bytes written. out's length is the
// limit (a block that would exceed it is an error).
func (z *Inflater) Inflate(out, in []byte) (int, error) {
	var bitbuf uint64
	var nbits uint
	ip, op := 0, 0
	overrun := 0
	limit := len(out)

	refill := func() {
		if ip+8 <= len(in) {
			bitbuf |= binary.LittleEndian.Uint64(in[ip:]) << nbits
			ip += int((63 - nbits) >> 3)
			nbits |= 56
			return
		}
		for nbits <= 56 {
			if ip < len(in) {
				bitbuf |= uint64(in[ip]) << nbits
				ip++
			} else {
				overrun++
			}
			nbits += 8
		}
	}

	for {
		refill()
		final := bitbuf & 1
		btype := (bitbuf >> 1) & 3
		bitbuf >>= 3
		nbits -= 3
		var litlen *[litlenTableSize]uint32
		var dist *[distTableSize]uint32
		switch btype {
		case 0:
			// Stored: drop to a byte boundary; the bytes still in the bit buffer go back to the input.
			drop := nbits & 7
			bitbuf >>= drop
			nbits -= drop
			ip -= int(nbits >> 3)
			if overrun > 0 {
				ip += overrun
				if ip > len(in) {
					return op, errInflateTruncated
				}
			}
			bitbuf, nbits, overrun = 0, 0, 0
			if ip+4 > len(in) {
				return op, errInflateTruncated
			}
			n := int(binary.LittleEndian.Uint16(in[ip:]))
			if uint16(n) != ^binary.LittleEndian.Uint16(in[ip+2:]) {
				return op, errInflateData
			}
			ip += 4
			if ip+n > len(in) {
				return op, errInflateTruncated
			}
			if op+n > limit {
				return op, errInflateTooLarge
			}
			copy(out[op:], in[ip:ip+n])
			ip += n
			op += n
			if final != 0 {
				return op, nil
			}
			continue
		case 1:
			litlen, dist = fixedLitlen, fixedDist
		case 2:
			if err := z.readDynamic(&bitbuf, &nbits, refill); err != nil {
				return op, err
			}
			litlen, dist = &z.litlen, &z.dist
		default:
			return op, errInflateData
		}
		if overrun > 8 {
			return op, errInflateTruncated
		}

		var err error
		op, ip, err = z.fastLoop(litlen, dist, out, in, op, ip, &bitbuf, &nbits)
		if err != nil {
			return op, err
		}
		const litMask = 1<<litlenTableBits - 1
		const distMask = 1<<distTableBits - 1
		blockDone := op < 0 // the fast loop reached the end of the block
		if blockDone {
			op = -op - 1
		}
		for !blockDone {
			if nbits < 48 {
				refill()
				if overrun > 8 {
					return op, errInflateTruncated
				}
			}
			e := litlen[bitbuf&litMask]
			if e&entSubtable != 0 {
				bitbuf >>= litlenTableBits
				nbits -= litlenTableBits
				e = litlen[e>>16+uint32(bitbuf&(1<<((e>>8)&0xf)-1))]
			}
			if e&entLiteral != 0 {
				n := e & 63
				bitbuf >>= n
				nbits -= uint(n)
				if op >= limit {
					return op, errInflateTooLarge
				}
				out[op] = byte(e >> 16)
				op++
				if e&entLit2 != 0 {
					if op >= limit {
						return op, errInflateTooLarge
					}
					out[op] = byte(e >> 24)
					op++
				}
				continue
			}
			if e&(entEnd|entInvalid) != 0 {
				n := e & 0xff
				bitbuf >>= n
				nbits -= uint(n)
				if e&entInvalid != 0 {
					return op, errInflateData
				}
				break
			}
			total := e & 0xff
			length := int(e>>16) + int((bitbuf&(1<<total-1))>>((e>>8)&0xf))
			bitbuf >>= total
			nbits -= uint(total)

			e = dist[bitbuf&distMask]
			if e&entSubtable != 0 {
				bitbuf >>= distTableBits
				nbits -= distTableBits
				e = dist[e>>16+uint32(bitbuf&(1<<((e>>8)&0xf)-1))]
			}
			if e&entInvalid != 0 {
				return op, errInflateData
			}
			total = e & 0xff
			offset := int(e>>16) + int((bitbuf&(1<<total-1))>>((e>>8)&0xf))
			bitbuf >>= total
			nbits -= uint(total)
			if offset > op {
				return op, errInflateData
			}
			if op+length > limit {
				return op, errInflateTooLarge
			}
			src := op - offset
			for k := 0; k < length; k++ {
				out[op+k] = out[src+k]
			}
			op += length
		}
		if overrun > 8 {
			return op, errInflateTruncated
		}
		if final != 0 {
			// Bits beyond the last block are not input the stream consumed; nothing else to check.
			// The deflate stream may not run past the input: more than the padding bytes is truncation.
			used := ip + overrun - int(nbits>>3)
			if used > len(in) {
				return op, errInflateTruncated
			}
			return op, nil
		}
	}
}

// readDynamic reads a dynamic block's header (RFC 1951 3.2.7) and builds the litlen and distance tables.
func (z *Inflater) readDynamic(bitbuf *uint64, nbits *uint, refill func()) error {
	if *nbits < 14 {
		refill()
	}
	b := *bitbuf
	nlit := int(b&31) + 257
	ndist := int(b>>5&31) + 1
	nclen := int(b>>10&15) + 4
	*bitbuf >>= 14
	*nbits -= 14
	if nlit > 286 || ndist > 30 {
		return errInflateData
	}
	var plens [19]uint8
	for i := 0; i < nclen; i++ {
		if *nbits < 3 {
			refill()
		}
		plens[precodeOrder[i]] = uint8(*bitbuf & 7)
		*bitbuf >>= 3
		*nbits -= 3
	}
	if !buildTable(z.precode[:], plens[:], precodeBits, kindPrecode, nil) {
		return errInflateData
	}
	lens := z.lens[:nlit+ndist]
	for i := 0; i < len(lens); {
		if *nbits < 16 {
			refill()
		}
		e := z.precode[*bitbuf&(1<<precodeBits-1)]
		n := e & 0xff
		if e&entInvalid != 0 {
			return errInflateData
		}
		*bitbuf >>= n
		*nbits -= uint(n)
		sym := e >> 16
		switch {
		case sym < 16:
			lens[i] = uint8(sym)
			i++
		case sym == 16:
			if i == 0 {
				return errInflateData
			}
			rep := 3 + int(*bitbuf&3)
			*bitbuf >>= 2
			*nbits -= 2
			if i+rep > len(lens) {
				return errInflateData
			}
			prev := lens[i-1]
			for ; rep > 0; rep-- {
				lens[i] = prev
				i++
			}
		default:
			var rep int
			if sym == 17 {
				rep = 3 + int(*bitbuf&7)
				*bitbuf >>= 3
				*nbits -= 3
			} else {
				rep = 11 + int(*bitbuf&127)
				*bitbuf >>= 7
				*nbits -= 7
			}
			if i+rep > len(lens) {
				return errInflateData
			}
			for ; rep > 0; rep-- {
				lens[i] = 0
				i++
			}
		}
	}
	if lens[256] == 0 {
		return errInflateData
	}
	if !buildTable(z.litlen[:], lens[:nlit], litlenTableBits, kindLitlen, z.scratch[:]) {
		return errInflateData
	}
	if !buildTable(z.dist[:], lens[nlit:], distTableBits, kindDist, nil) {
		return errInflateData
	}
	return nil
}

// fastLoop decodes symbols while the input has 16 bytes left and the output room for three literals, a longest
// match and an 8-byte overrun, so that it needs no bounds checks: refills read 8 bytes without looking, literals and
// match words are written through unsafe pointers. It returns the new op (or -op-1 when it reached the end of the
// block) and ip; the caller's loop finishes whatever is left near the ends of the buffers.
func (z *Inflater) fastLoop(litlen *[litlenTableSize]uint32, dist *[distTableSize]uint32, out, in []byte, op, ip int,
	pbitbuf *uint64, pnbits *uint) (int, int, error) {
	const litMask = 1<<litlenTableBits - 1
	const distMask = 1<<distTableBits - 1
	bitbuf, nbits := *pbitbuf, *pnbits
	inEnd := len(in) - 16
	outEnd := len(out) - (6 + 258 + 16)
	if len(out) == 0 || len(in) == 0 {
		return op, ip, nil
	}
	ob := unsafe.Pointer(unsafe.SliceData(out))
	ib := unsafe.Pointer(unsafe.SliceData(in))
	for ip <= inEnd && op <= outEnd {
		bitbuf |= *(*uint64)(unsafe.Add(ib, ip)) << (nbits & 63)
		ip += int((63 - nbits) >> 3)
		nbits |= 56
		e := litlen[bitbuf&litMask]
		if e&entLiteral != 0 {
			// Up to three entries of one or two literals each (at most 3 x 12 bits of the 56).
			bitbuf >>= e & 63
			nbits -= uint(e & 63)
			*(*uint16)(unsafe.Add(ob, op)) = uint16(e >> 16)
			op += 1 + int(e>>6&1)
			e = litlen[bitbuf&litMask]
			if e&entLiteral != 0 {
				bitbuf >>= e & 63
				nbits -= uint(e & 63)
				*(*uint16)(unsafe.Add(ob, op)) = uint16(e >> 16)
				op += 1 + int(e>>6&1)
				e = litlen[bitbuf&litMask]
				if e&entLiteral != 0 {
					bitbuf >>= e & 63
					nbits -= uint(e & 63)
					*(*uint16)(unsafe.Add(ob, op)) = uint16(e >> 16)
					op += 1 + int(e>>6&1)
					continue
				}
			}
			// Not a literal: top the bit buffer up for a length and a distance (e stays valid: refills only add
			// bits above the ones it was looked up with).
			bitbuf |= *(*uint64)(unsafe.Add(ib, ip)) << (nbits & 63)
			ip += int((63 - nbits) >> 3)
			nbits |= 56
		}
		if e&entSubtable != 0 {
			bitbuf >>= litlenTableBits
			nbits -= litlenTableBits
			e = litlen[e>>16+uint32(bitbuf&(1<<((e>>8)&0xf)-1))]
			if e&entLiteral != 0 {
				bitbuf >>= e & 63
				nbits -= uint(e & 63)
				*(*byte)(unsafe.Add(ob, op)) = byte(e >> 16)
				op++
				continue
			}
		}
		if e&(entEnd|entInvalid) != 0 {
			bitbuf >>= e & 63
			nbits -= uint(e & 63)
			*pbitbuf, *pnbits = bitbuf, nbits
			if e&entInvalid != 0 {
				return op, ip, errInflateData
			}
			return -op - 1, ip, nil
		}
		total := e & 63
		length := int(e>>16) + int((bitbuf&(1<<total-1))>>((e>>8)&0xf))
		bitbuf >>= total
		nbits -= uint(total)
		e = dist[bitbuf&distMask]
		if e&entSubtable != 0 {
			bitbuf >>= distTableBits
			nbits -= distTableBits
			e = dist[e>>16+uint32(bitbuf&(1<<((e>>8)&0xf)-1))]
		}
		if e&entInvalid != 0 {
			*pbitbuf, *pnbits = bitbuf, nbits
			return op, ip, errInflateData
		}
		total = e & 63
		offset := int(e>>16) + int((bitbuf&(1<<total-1))>>((e>>8)&0xf))
		bitbuf >>= total
		nbits -= uint(total)
		if offset > op {
			*pbitbuf, *pnbits = bitbuf, nbits
			return op, ip, errInflateData
		}
		dst := unsafe.Add(ob, op)
		src := unsafe.Add(ob, op-offset)
		switch {
		case offset >= 16:
			// Both words of a step are read before either is written: they lie at least 16 bytes back.
			for k := 0; k < length; k += 16 {
				w0 := *(*uint64)(unsafe.Add(src, k))
				w1 := *(*uint64)(unsafe.Add(src, k+8))
				*(*uint64)(unsafe.Add(dst, k)) = w0
				*(*uint64)(unsafe.Add(dst, k+8)) = w1
			}
		case offset >= 8:
			for k := 0; k < length; k += 8 {
				*(*uint64)(unsafe.Add(dst, k)) = *(*uint64)(unsafe.Add(src, k))
			}
		case offset == 1:
			v := uint64(*(*byte)(src)) * 0x0101010101010101
			for k := 0; k < length; k += 8 {
				*(*uint64)(unsafe.Add(dst, k)) = v
			}
		default:
			for k := 0; k < length; k++ {
				*(*byte)(unsafe.Add(dst, k)) = *(*byte)(unsafe.Add(src, k))
			}
		}
		op += length
	}
	*pbitbuf, *pnbits = bitbuf, nbits
	return op, ip, nil
}
