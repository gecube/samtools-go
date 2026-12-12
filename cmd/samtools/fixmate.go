package main

import (
	"fmt"
	"os"
	"strconv"
	"strings"

	"github.com/gecube/samtools-go/internal/hts"
)

// samtools fixmate (bam_mate.c): mate fields, TLEN, MC/MQ/ms/ct tags and
// the record sanitizer.

const (
	fixPos    = 2
	fixMqual  = 4
	fixUnmap  = 8
	fixCigar  = 16
	fixAux    = 32
	fixCigdup = 64
	fixCigarx = 128
	fixAll    = 127
)

// globalLongs are SAM_OPT_GLOBAL_OPTIONS as long options.
func globalLongs(threads, outFmt int) []longOpt {
	return []longOpt{
		{"input-fmt", reqArg, 2001}, {"input-fmt-option", reqArg, 2002},
		{"output-fmt", reqArg, outFmt}, {"output-fmt-option", reqArg, 2004},
		{"reference", reqArg, 2005}, {"threads", reqArg, threads},
		{"write-index", noArg, 2007}, {"verbosity", reqArg, 2008},
	}
}

// outFmtArg is -O / --output-fmt: "b" BAM, "" SAM, false for others.
func outFmtArg(a string) (string, bool) {
	name, _, _ := strings.Cut(a, ",")
	switch strings.ToLower(name) {
	case "bam":
		return "b", true
	case "sam":
		return "", true
	}
	return "", false
}

func putCigar(b *hts.Record, out []byte) []byte {
	for i := 0; i < int(b.NCigar); i++ {
		c := b.Cigar(i)
		out = strconv.AppendUint(out, uint64(c>>4), 10)
		op := c & 0xf
		if op < 10 {
			out = append(out, "MIDNSHP=XB"[op])
		} else {
			out = append(out, '?')
		}
	}
	return out
}

func templateCigar(set []hts.Record, i1, i2 int) {
	b1, b2 := &set[i1], &set[i2]
	if b1.Tid != b2.Tid || b1.Tid < 0 || b1.Pos < 0 || b2.Pos < 0 || b1.Flag&hts.FUnmap != 0 || b2.Flag&hts.FUnmap != 0 {
		return
	}
	if b1.Pos > b2.Pos {
		i1, i2 = i2, i1
		b1, b2 = b2, b1
	}
	var s []byte
	rf := func(b *hts.Record) {
		if b.Flag&hts.FRead1 != 0 {
			s = append(s, '1')
		} else {
			s = append(s, '2')
		}
		if b.Flag&hts.FReverse != 0 {
			s = append(s, 'R')
		} else {
			s = append(s, 'F')
		}
	}
	rf(b1)
	s = putCigar(b1, s)
	s = strconv.AppendInt(s, int64(int32(b2.Pos-b1.EndPos())), 10)
	s = append(s, 'T')
	rf(b2)
	s = putCigar(b2, s)
	s = append(s, 0)
	for _, b := range []*hts.Record{b1, b2} {
		if t := b.AuxFind("ct"); t >= 0 {
			b.AuxDel(t)
		}
	}
	set[i1].AuxAppend("ct", 'Z', s)
}

func syncUnmappedPosInner(src, dest *hts.Record) {
	if dest.Flag&hts.FUnmap != 0 && src.Flag&hts.FUnmap == 0 {
		dest.Tid = src.Tid
		dest.Pos = src.Pos
	}
}

func syncMateInner(src, dest *hts.Record) {
	dest.Mtid = src.Tid
	dest.Mpos = src.Pos
	if src.Flag&hts.FReverse != 0 {
		dest.Flag |= hts.FMReverse
	} else {
		dest.Flag &^= hts.FMReverse
	}
	if src.Flag&hts.FUnmap != 0 {
		dest.Flag |= hts.FMUnmap
	}
}

func plausiblyProperlyPaired(a, b *hts.Record) bool {
	if a.Flag&hts.FUnmap != 0 || b.Flag&hts.FUnmap != 0 || a.Tid != b.Tid {
		return false
	}
	ap, bp := a.Pos, b.Pos
	if a.Flag&hts.FReverse != 0 {
		ap = a.EndPos()
	}
	if b.Flag&hts.FReverse != 0 {
		bp = b.EndPos()
	}
	first, second := a, b
	if ap > bp {
		first, second = b, a
	}
	return first.Flag&hts.FReverse == 0 && second.Flag&hts.FReverse != 0
}

func syncMqMc(src, dest *hts.Record) {
	if src.Flag&hts.FUnmap == 0 {
		mq := uint32(src.Qual)
		if t := dest.AuxFind("MQ"); t >= 0 {
			dest.AuxDel(t)
		}
		dest.AuxAppend("MQ", 'i', []byte{byte(mq), byte(mq >> 8), byte(mq >> 16), byte(mq >> 24)})
	}
	if src.Flag&hts.FUnmap == 0 || dest.Flag&hts.FUnmap == 0 {
		if t := dest.AuxFind("MC"); t >= 0 {
			dest.AuxDel(t)
		}
		var mc []byte
		if src.NCigar == 0 {
			mc = append(mc, '*')
		} else {
			mc = putCigar(src, mc)
		}
		dest.AuxAppend("MC", 'Z', append(mc, 0))
	}
}

func calcMateScore(b *hts.Record) uint32 {
	qo := b.QualOff()
	var s uint32
	for i := 0; i < int(b.LQseq); i++ {
		if q := b.Data[qo+i]; q >= 15 {
			s += uint32(q)
		}
	}
	return s
}

func addMateScore(src, dest *hts.Record) {
	ms := calcMateScore(src)
	if t := dest.AuxFind("ms"); t >= 0 {
		dest.AuxDel(t)
	}
	dest.AuxAppend("ms", 'i', []byte{byte(ms), byte(ms >> 8), byte(ms >> 16), byte(ms >> 24)})
}

func setCigar(b *hts.Record, i int, v uint32) {
	o := b.CigarOff() + 4*i
	b.Data[o], b.Data[o+1], b.Data[o+2], b.Data[o+3] = byte(v), byte(v>>8), byte(v>>16), byte(v>>24)
}

func replaceCigar(b *hts.Record, n int, cig []uint32) {
	co := b.CigarOff()
	rest := append([]byte{}, b.Data[co+4*n:]...)
	d := b.Data[:co]
	for _, c := range cig {
		d = append(d, byte(c), byte(c>>8), byte(c>>16), byte(c>>24))
	}
	b.Data = append(d, rest...)
	b.NCigar = uint32(len(cig))
}

func cigType(op uint32) uint32 { return (0x3C1A7 >> (op << 1)) & 3 }

// bamTrim trims the CIGAR to end at reference position end, the rest
// becoming soft clips.
func bamTrim(b *hts.Record, end int64) {
	pos := b.Pos
	n := int(b.NCigar)
	i := 0
	var op uint32
	var oplen int64
	for i < n {
		c := b.Cigar(i)
		op = c & 0xf
		oplen = int64(c >> 4)
		if cigType(op)&2 == 0 {
			i++
			continue
		}
		pos += oplen
		if pos > end {
			break
		}
		i++
	}
	if i == n {
		return
	}
	oldI := i
	var newc []uint32
	if pos-oplen < end {
		setCigar(b, oldI, uint32(end-(pos-oplen))<<4|op)
		oldI++
		newc = append(newc, uint32(pos-end)<<4|4)
	} else if pos > end {
		b.Flag |= hts.FUnmap
		b.Flag &^= hts.FProperPair
	} else {
		newc = append(newc, uint32(oplen)<<4|4)
	}
	for i++; i < n; i++ {
		c := b.Cigar(i)
		if c&0xf == 5 {
			newc = append(newc, c)
		} else if len(newc) > 0 {
			l := &newc[len(newc)-1]
			*l = ((*l>>4)+(c>>4))<<4 | 4
		}
	}
	cig := make([]uint32, 0, oldI+len(newc))
	for k := 0; k < oldI; k++ {
		cig = append(cig, b.Cigar(k))
	}
	cig = append(cig, newc...)
	replaceCigar(b, n, cig)
}

func sanitizeOptions(s string) (int, bool) {
	opt := 0
	p := 0
	for p < len(s) {
		for p < len(s) && s[p] == ',' {
			p++
		}
		st := p
		for p < len(s) && s[p] != ',' {
			p++
		}
		if st == len(s) {
			break
		}
		w := s[st:]
		has := func(k string) bool { return strings.HasPrefix(w, k) }
		switch {
		case has("all") || w[0] == '*':
			opt = fixAll
		case has("none") || has("off"):
			opt = 0
		case has("on"):
			opt = fixMqual | fixUnmap | fixCigar | fixAux
		case has("pos"):
			opt |= fixPos
		case has("mqual"):
			opt |= fixMqual
		case has("unmap"):
			opt |= fixUnmap
		case has("cigdup"):
			opt |= fixCigdup
		case has("cigarx"):
			opt |= fixCigarx | fixCigdup
		case has("cigar"):
			opt |= fixCigar
		case has("aux"):
			opt |= fixAux
		default:
			printError("sanitize", "Unrecognised keyword %s", s[st:p])
			return 0, false
		}
	}
	return opt, true
}

// sanitize is bam_sanitize; false on a corrupt aux block.
func sanitize(h *hts.Header, b *hts.Record, flags int) bool {
	if flags&fixPos != 0 && b.Tid < 0 {
		b.Pos = -1
		if flags&fixUnmap != 0 {
			b.Flag |= hts.FUnmap
		}
	}
	if flags&fixCigar != 0 && b.Flag&hts.FUnmap == 0 {
		if b.Pos < 0 && flags&fixUnmap != 0 {
			b.Flag |= hts.FUnmap
		} else {
			var rlen int64
			if b.Tid >= 0 && int(b.Tid) < len(h.TargetLen) {
				rlen = int64(h.TargetLen[b.Tid])
			}
			if b.Pos >= rlen && flags&fixUnmap != 0 {
				b.Flag |= hts.FUnmap
				if flags&fixPos != 0 {
					b.Tid, b.Pos = -1, -1
				}
			} else if b.EndPos() > rlen {
				bamTrim(b, rlen)
			}
		}
	}
	if b.Flag&hts.FUnmap != 0 {
		if flags&fixCigar != 0 && b.NCigar > 0 {
			replaceCigar(b, int(b.NCigar), nil)
		}
		if flags&fixMqual != 0 {
			b.Qual = 0
		}
		if flags&fixAux != 0 {
			end := len(b.Data)
			s0 := b.AuxOff()
			if end-s0 > 2 {
				from := s0 + 2
				var out []byte
				for {
					n := hts.SkipAux(b.Data, from, end)
					if n < 0 {
						return false
					}
					next := -1
					if end-n > 2 {
						next = n + 2
					}
					key := string(b.Data[from-2 : from])
					if key != "NM" && key != "MD" && key != "CG" && key != "SM" {
						e := end
						if next >= 0 {
							e = next - 2
						}
						out = append(out, b.Data[from-2:e]...)
					}
					if next < 0 {
						break
					}
					from = next
				}
				b.Data = append(b.Data[:s0], out...)
			}
		}
	}
	if flags&fixCigarx != 0 && b.Flag&hts.FUnmap == 0 {
		for i := 0; i < int(b.NCigar); i++ {
			c := b.Cigar(i)
			if op := c & 0xf; op == 7 || op == 8 {
				setCigar(b, i, c&^0xf)
			}
		}
	}
	if flags&fixCigdup != 0 && b.Flag&hts.FUnmap == 0 {
		nc := int(b.NCigar)
		var out []uint32
		lastOp, lastLen := uint32(0xffffffff), uint32(0)
		for i := 0; i < nc; i++ {
			c := b.Cigar(i)
			op := c & 0xf
			ln := c >> 4
			if op == lastOp {
				if lastLen+ln >= 1<<28 {
					out[len(out)-1] = ((1<<28)-1)<<4 | op
					ln -= (1 << 28) - 1
					out = append(out, ln<<4|op)
				} else {
					ln += lastLen
					out[len(out)-1] = ln<<4 | op
				}
			} else if ln > 0 {
				out = append(out, c)
			}
			if ln > 0 {
				lastOp, lastLen = op, ln
			}
		}
		if len(out) != nc {
			replaceCigar(b, nc, out)
		}
	}
	return true
}

func fixmateUsage() {
	fmt.Fprint(os.Stderr, "Usage: samtools fixmate <in.nameSrt.bam> <out.nameSrt.bam>\nOptions:\n  -r           Remove unmapped reads and secondary alignments\n  -p           Disable FR proper pair check\n  -c           Add template cigar ct tag\n  -m           Add mate score tag\n  -u           Uncompressed output\n  -z, --sanitize FLAG[,FLAG]\n               Sanitize alignment fields [defaults to all types]\n  -M           Fix base modification tags (MM/ML/MN)\n  --no-PG      do not add a PG line\n")
}

// alnOutMode picks the output format like samtools: def ("b") unless the
// file name's extension says otherwise; ok=false for formats not written.
func extFormat(fn string) (string, bool) {
	f := outFormat(fn, "?")
	if f == "?" {
		return "", false
	}
	return f, true
}

func mainFixmate(args []string) int {
	if len(args) == 0 {
		fixmateUsage()
		return 0
	}
	long := append(globalLongs('@', 'O'), longOpt{"no-PG", noArg, 1})
	opts, ops := getopt(args, "rpcmMO:@:uz:", long)
	remove, ppcheck, addCt, mateScore, noPG, uncompressed := false, true, false, false, false, false
	sflags := fixAll
	outFmt, haveFmt := "", false
	threads := 0
	for _, o := range opts {
		switch o.code {
		case 'r':
			remove = true
		case 'p':
			ppcheck = false
		case 'c':
			addCt = true
		case 'm':
			mateScore = true
		case 'u':
			uncompressed = true
		case 1:
			noPG = true
		case 'z':
			f, ok := sanitizeOptions(o.arg)
			if !ok {
				return 1
			}
			sflags = f
		case '@':
			n, ok := threadsArg(o.arg)
			if !ok {
				fixmateUsage()
				return 1
			}
			threads = n
		case 'O':
			f, ok := outFmtArg(o.arg)
			if !ok {
				printError("fixmate", "output format not supported by this port")
				return 1
			}
			outFmt, haveFmt = f, true
		case 'M':
			printError("fixmate", "-M is not supported by this port")
			return 1
		case 2001, 2002, 2004, 2005, 2007, 2008:
		default:
			fixmateUsage()
			return 1
		}
	}
	if len(ops) < 2 {
		fixmateUsage()
		return 1
	}
	in, err := hts.OpenAln(ops[0], readThreads(threads))
	if err != nil {
		printError("fixmate", "cannot open input file: No such file or directory")
		return 1
	}
	defer in.Close()
	ext, known := extFormat(ops[1])
	format := "b"
	level := -1
	if known && ext == "" {
		format = ""
	}
	if !known && uncompressed {
		level = 0
	}
	if haveFmt {
		format = outFmt
	}
	out, err := openAlignOut(ops[1], format, level, threads)
	if err != nil {
		printError("fixmate", "cannot open output file: %v", err)
		return 1
	}
	res := matingCore(in, out, remove, ppcheck, addCt, mateScore, noPG, sflags, args)
	if out.close() != nil {
		fmt.Fprintln(os.Stderr, "[bam_mating] error while closing output file")
		return 1
	}
	return res
}

func matingCore(in *hts.AlnIn, out recordWriter, remove, ppcheck, addCt, mateScore, noPG bool, sflags int, args []string) int {
	h, err := in.ReadHeader()
	if err != nil {
		fmt.Fprintln(os.Stderr, "[bam_mating_core] ERROR: Couldn't read header")
		return 1
	}
	if so, r := h.FindTagPos("HD", 0, "SO"); r == 0 && so == "coordinate" {
		fmt.Fprintln(os.Stderr, "[bam_mating_core] ERROR: Coordinate sorted, require grouped/sorted by queryname.")
		return 1
	}
	if !noPG && h.AddPG("1.25", pgCL("fixmate", args)) != nil {
		return 1
	}
	if out.writeHeader(h) != nil {
		printError("fixmate", "Couldn't write to output file")
		return 1
	}
	readFail := func() int {
		printError("fixmate", "Couldn't read from input file")
		return 1
	}
	var set []hts.Record
	var next *hts.Record
	eof := false
	for !eof {
		set = set[:0]
		if next != nil {
			set = append(set, *next)
			next = nil
		} else {
			var b hts.Record
			r := in.Read(h, &b)
			if r == -1 {
				break
			}
			if r < -1 || !sanitize(h, &b, sflags) {
				return readFail()
			}
			set = append(set, b)
		}
		for {
			var b hts.Record
			r := in.Read(h, &b)
			if r == -1 {
				eof = true
				break
			}
			if r < -1 || !sanitize(h, &b, sflags) {
				return readFail()
			}
			if string(b.Qname()) != string(set[0].Qname()) {
				next = &b
				break
			}
			set = append(set, b)
		}
		processTemplate(set, ppcheck, addCt, mateScore, remove)
		for i := range set {
			b := &set[i]
			if remove && b.Flag&(hts.FSecondary|hts.FUnmap) != 0 {
				continue
			}
			if out.write(h, b) != nil {
				printError("fixmate", "Couldn't write to output file")
				return 1
			}
		}
	}
	return 0
}

func processTemplate(set []hts.Record, ppcheck, addCt, mateScore, remove bool) {
	pre, cur := -1, -1
	rnum := [2]int{-1, -1}
	var preEnd int64
	r2 := func(b *hts.Record) int {
		if b.Flag&hts.FRead2 != 0 {
			return 1
		}
		return 0
	}
	for n := range set {
		b := &set[n]
		if b.Flag&(hts.FSecondary|hts.FSupplementary) != 0 {
			continue
		}
		if pre < 0 {
			pre = n
			rnum[r2(b)] = n
			if b.Flag&hts.FUnmap == 0 {
				preEnd = b.EndPos()
			}
			continue
		}
		cur = n
		rnum[r2(b)] = n
		var curEnd int64
		if b.Flag&hts.FUnmap == 0 {
			curEnd = b.EndPos()
		}
		p, c := &set[pre], b
		p.Flag |= hts.FPaired
		c.Flag |= hts.FPaired
		syncUnmappedPosInner(p, c)
		syncUnmappedPosInner(c, p)
		syncMateInner(p, c)
		syncMateInner(c, p)
		syncMqMc(p, c)
		syncMqMc(c, p)
		if p.Tid == c.Tid && c.Flag&(hts.FUnmap|hts.FMUnmap) == 0 && p.Flag&(hts.FUnmap|hts.FMUnmap) == 0 {
			cur5, pre5 := c.Pos, p.Pos
			if c.Flag&hts.FReverse != 0 {
				cur5 = curEnd
			}
			if p.Flag&hts.FReverse != 0 {
				pre5 = preEnd
			}
			c.Isize = pre5 - cur5
			p.Isize = cur5 - pre5
		} else {
			c.Isize, p.Isize = 0, 0
		}
		if addCt {
			templateCigar(set, pre, n)
		}
		if ppcheck && !plausiblyProperlyPaired(p, c) {
			p.Flag &^= hts.FProperPair
			c.Flag &^= hts.FProperPair
		}
		if mateScore {
			addMateScore(p, c)
			addMateScore(c, p)
		}
		if remove {
			if p.Flag&hts.FUnmap != 0 {
				c.Flag &^= hts.FMReverse | hts.FProperPair
			}
			if c.Flag&hts.FUnmap != 0 {
				p.Flag &^= hts.FMReverse | hts.FProperPair
			}
		}
	}
	if cur < 0 && pre >= 0 {
		b := &set[pre]
		b.Mtid, b.Mpos, b.Isize = -1, -1, 0
		b.Flag &^= hts.FMReverse | hts.FProperPair
	}
	for n := range set {
		b := &set[n]
		if b.Flag&(hts.FSecondary|hts.FSupplementary) == 0 {
			continue
		}
		if b.Flag&hts.FSupplementary != 0 && b.Flag&hts.FPaired != 0 {
			if m := rnum[1-r2(b)]; m >= 0 {
				syncMateInner(&set[m], b)
				syncMqMc(&set[m], b)
			}
		}
	}
}
