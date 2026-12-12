package main

import (
	"fmt"
	"os"
	"strconv"
	"strings"

	"github.com/gecube/samtools-go/internal/hts"
)

// samtools fastq / fasta (bam_fastq.c) with htslib's FASTQ writer.

type fqOpts struct {
	fnse                                          string
	fnr                                           [3]string
	has12, has12always, useOQ, copyTags, illumina bool
	noSC, sc2aux                                  bool
	flagOn, flagOff, flagAlloff, flagAnyon        int32
	fasta                                         bool
	defQual                                       int
	barcodeTag, qualityTag                        string
	indexFile                                     [2]string
	indexFormat                                   string
	haveIndexFormat                               bool
	extraTags                                     string
	haveExtra                                     bool
	level                                         int
	filterTag                                     string
	filterVals                                    map[string]bool
	scAuxTag                                      string
	umi                                           bool
	umiTag                                        string
	threads                                       int
	input                                         string
}

func fqUsage(cmd string) {
	fmt.Fprintf(os.Stderr, "Usage: samtools %s [options...] <in.bam>\n", cmd)
}

func parseLongValue(a string, base int) (int64, bool) {
	v, n := hts.CStrtol([]byte(a), base)
	if n == 0 || n != len(a) {
		return 0, false
	}
	return v, true
}

func parseFqOpts(cmd string, args []string) (*fqOpts, int) {
	o := &fqOpts{has12: true, defQual: 1, barcodeTag: "BC", qualityTag: "QT", level: 1,
		flagOff: hts.FSecondary | hts.FSupplementary, sc2aux: true, umiTag: "OX,RX",
		fasta: strings.EqualFold(cmd, "fasta"), input: "-"}
	long := append(globalLongs('@', 2003),
		longOpt{"require-flags", reqArg, 'f'}, longOpt{"excl-flags", reqArg, 'F'},
		longOpt{"exclude-flags", reqArg, 'F'}, longOpt{"rf", reqArg, 'g' + 128},
		longOpt{"incl-flags", reqArg, 'g' + 128}, longOpt{"include-flags", reqArg, 'g' + 128},
		longOpt{"i1", reqArg, 1}, longOpt{"I1", reqArg, 1}, longOpt{"i2", reqArg, 2}, longOpt{"I2", reqArg, 2},
		longOpt{"if", reqArg, 3}, longOpt{"IF", reqArg, 3}, longOpt{"index-format", reqArg, 3},
		longOpt{"barcode-tag", reqArg, 'b'}, longOpt{"quality-tag", reqArg, 'q'},
		longOpt{"tag", reqArg, 'd'}, longOpt{"tag-file", reqArg, 'D'},
		longOpt{"no-sc", noArg, 4}, longOpt{"no-sc-bkp", noArg, 5}, longOpt{"sc-aux", reqArg, 6},
		longOpt{"UMI", noArg, 'U'}, longOpt{"UMI-tag", reqArg, 'U' + 128})
	opts, ops := getopt(args, "0:1:2:o:f:F:G:niNOs:c:tT:v:@:d:D:U", long)
	for _, op := range opts {
		a := op.arg
		switch op.code {
		case 'b':
			o.barcodeTag = a
		case 'q':
			o.qualityTag = a
		case 1:
			o.indexFile[0] = a
		case 2:
			o.indexFile[1] = a
		case 3:
			o.indexFormat, o.haveIndexFormat = a, true
		case '0':
			o.fnr[0] = a
		case '1':
			o.fnr[1] = a
		case '2':
			o.fnr[2] = a
		case 'o':
			o.fnr[1], o.fnr[2] = a, a
		case 'f', 'F', 'G', 'g' + 128:
			v, ok := parseLongValue(a, 0)
			if !ok {
				c := 'f'
				if op.code == 'F' {
					c = 'F'
				}
				printError("fastq", "invalid -%c value \"%s\"", c, a)
				return nil, 1
			}
			x := int32(v)
			switch op.code {
			case 'f':
				o.flagOn |= x
			case 'F':
				o.flagOff = x
			case 'G':
				o.flagAlloff |= x
			default:
				o.flagAnyon |= x
			}
		case 'n':
			o.has12 = false
		case 'N':
			o.has12always = true
		case 'O':
			o.useOQ = true
		case 's':
			o.fnse = a
		case 't':
			o.copyTags = true
		case 'i':
			o.illumina = true
		case 'U':
			o.umi = true
		case 'U' + 128:
			o.umiTag = a
		case 'c':
			v, _ := hts.CStrtol([]byte(a), 10)
			l := int(int32(v))
			if l < 0 {
				l = 0
			}
			if l > 9 {
				l = 9
			}
			o.level = l
		case 'T':
			o.extraTags, o.haveExtra = a, true
		case 'v':
			v, ok := parseLongValue(a, 10)
			if !ok || v < -2147483648 || v > 2147483647 {
				printError("fastq", "Invalid -v value: \"%s\"", a)
				return nil, 1
			}
			o.defQual = int(v)
		case 'd', 'D':
			var bad bool
			if op.code == 'd' {
				bad = len(a) < 2 || (len(a) > 2 && a[2] != ':')
			} else {
				bad = len(a) < 4 || (a[2] != ':' && a[2] != ';')
			}
			if bad {
				if op.code == 'd' {
					printError("fastq", "Invalid \"tag:value\" option: \"%s\"", a)
				} else {
					printError("view", "Invalid \"tag:file\" option: \"%s\"", a)
				}
				return nil, 1
			}
			if o.filterTag != "" && o.filterTag != a[:2] {
				printError("fastq", "Different tag type specified to before")
				return nil, 1
			}
			if len(a) >= 3 {
				if o.filterVals == nil {
					o.filterVals = map[string]bool{}
				}
				if op.code == 'd' {
					o.filterVals[a[3:]] = true
				} else {
					data, err := os.ReadFile(a[3:])
					if err != nil {
						printError("fastq", "failed to open \"%s\" for reading", a[3:])
						return nil, 1
					}
					for _, l := range strings.Split(strings.TrimSuffix(string(data), "\n"), "\n") {
						o.filterVals[strings.TrimSuffix(l, "\r")] = true
					}
				}
			}
			o.filterTag = a[:2]
		case 4:
			o.noSC = true
		case 5:
			o.sc2aux = false
		case 6:
			if len(a) != 2 {
				p := "fastq"
				if o.fasta {
					p = "fasta"
				}
				printError(p, "Invalid backup tag")
				return nil, 1
			}
			o.scAuxTag = a
		case '@':
			n, ok := threadsArg(a)
			if !ok {
				fqUsage(cmd)
				return nil, 1
			}
			o.threads = n
		case 2001, 2002, 2003, 2004, 2005, 2007, 2008:
		default:
			fqUsage(cmd)
			return nil, 1
		}
	}
	if o.fnr[1] != "" || o.fnr[2] != "" {
		o.has12 = false
	}
	if o.has12always {
		o.has12 = true
	}
	nIndex := strings.Count(o.indexFormat, "i")
	if nIndex > 2 {
		fmt.Fprintln(os.Stderr, "Invalid index format: more than 2 indexes")
		fqUsage(cmd)
		return nil, 1
	}
	if o.indexFile[1] != "" && o.indexFile[0] == "" {
		fmt.Fprintln(os.Stderr, "Index one specified, but index two not given")
		fqUsage(cmd)
		return nil, 1
	}
	if o.illumina && nIndex == 0 {
		fmt.Fprintln(os.Stderr, "You must specify an index format (--index-format) with the Illumina Casava (-i) option")
		fqUsage(cmd)
		return nil, 1
	}
	if nIndex == 0 && o.indexFile[0] != "" {
		fmt.Fprintln(os.Stderr, "index_format not specified, but index file given")
		fqUsage(cmd)
		return nil, 1
	}
	if o.defQual < 0 || o.defQual > 93 {
		fmt.Fprintf(os.Stderr, "Invalid -v default quality %d, allowed range 0 to 93\n", o.defQual)
		fqUsage(cmd)
		return nil, 1
	}
	if len(ops) > 1 {
		fmt.Fprintln(os.Stderr, "Too many arguments.")
		fqUsage(cmd)
		return nil, 1
	}
	if len(ops) == 0 {
		if fi, err := os.Stdin.Stat(); err == nil && fi.Mode()&os.ModeCharDevice != 0 {
			fqUsage(cmd)
			return nil, 0
		}
	}
	if len(ops) == 1 {
		o.input = ops[0]
	}
	return o, -1
}

func tag2(s string) string {
	b := []byte{0, 0}
	copy(b, s)
	return string(b)
}

func (o *fqOpts) openZ(path string) (*hts.FqOut, error) {
	z := (len(path) > 3 && strings.HasSuffix(path, ".gz")) || (len(path) > 4 && strings.HasSuffix(path, ".bgz")) || (len(path) > 5 && strings.HasSuffix(path, ".bgzf"))
	np := byte('@')
	if o.fasta {
		np = '>'
	}
	f, err := hts.OpenFqOut(path, np, o.level, z, writeThreads(o.threads))
	if err != nil {
		return nil, err
	}
	if o.has12 {
		f.RNum = true
	}
	if o.illumina {
		f.Casava = true
	}
	bt := tag2(o.barcodeTag)
	f.BC = [2]byte{bt[0], bt[1]}
	if o.umi {
		f.UMI = hts.ParseUMITags([]byte(o.umiTag))
	}
	if o.haveExtra && (o.extraTags == "" || o.extraTags[0] == '*') {
		f.SetAux(nil)
	} else {
		var list string
		if o.copyTags {
			list = "RG,BC,QT"
		}
		if o.haveExtra {
			if list != "" {
				list += ","
			}
			list += o.extraTags
		}
		if list != "" {
			f.SetAux([]byte(list))
		}
	}
	return f, nil
}

type fqState struct {
	o    *fqOpts
	outs []*hts.FqOut
	fpse int
	fpr  [3]int
	fpi  [2]int
}

func mainFastq(cmd string, args []string) int {
	o, code := parseFqOpts(cmd, args)
	if o == nil {
		return code
	}
	prg := "fastq"
	if o.fasta {
		prg = "fasta"
	}
	in, err := hts.OpenAln(o.input, readThreads(o.threads))
	if err != nil {
		printError("bam2fq", "Cannot read file \"%s\": No such file or directory", o.input)
		return 1
	}
	defer in.Close()
	st := &fqState{o: o, fpse: -1, fpi: [2]int{-1, -1}}
	add := func(f *hts.FqOut) int {
		st.outs = append(st.outs, f)
		return len(st.outs) - 1
	}
	if o.fnse != "" {
		f, err := o.openZ(o.fnse)
		if err != nil {
			printError("bam2fq", "Cannot open singleton file \"%s\"", o.fnse)
			return 1
		}
		st.fpse = add(f)
	}
	hstdout := -1
	for i := 0; i < 3; i++ {
		if o.fnr[i] != "" {
			j := 0
			for ; j < i; j++ {
				if o.fnr[j] == o.fnr[i] {
					break
				}
			}
			if j < i {
				st.fpr[i] = st.fpr[j]
				continue
			}
			f, err := o.openZ(o.fnr[i])
			if err != nil {
				printError("bam2fq", "Cannot open r%d file \"%s\"", i, o.fnr[i])
				return 1
			}
			st.fpr[i] = add(f)
		} else {
			if hstdout < 0 {
				f, err := o.openZ("-")
				if err != nil {
					printError("bam2fq", "Cannot open STDOUT")
					return 1
				}
				hstdout = add(f)
			}
			st.fpr[i] = hstdout
		}
	}
	for i := 0; i < 2; i++ {
		f := o.indexFile[i]
		if f == "" {
			continue
		}
		found := false
		for j := 0; j < 3; j++ {
			if o.fnr[j] == f {
				st.fpi[i] = st.fpr[j]
				found = true
				break
			}
		}
		if found {
			continue
		}
		for j := 0; j < i; j++ {
			if o.indexFile[j] == f {
				st.fpi[i] = st.fpi[j]
				found = true
				break
			}
		}
		if found {
			continue
		}
		x, err := o.openZ(f)
		if err != nil {
			printError("bam2fq", "Cannot open i%d file \"%s\"", i+1, f)
			return 1
		}
		st.fpi[i] = add(x)
	}
	h, err := in.ReadHeader()
	if err != nil {
		fmt.Fprintf(os.Stderr, "Failed to read header for \"%s\"\n", o.input)
		return 1
	}
	if so, r := h.FindTagPos("HD", 0, "SO"); r == 0 && so == "coordinate" {
		printError(prg, "Coordinate sorted file.  Read pairs may be out of order")
	}
	valid := st.mainloop(in, h)
	for _, f := range st.outs {
		if f.Close() != nil {
			valid = false
		}
	}
	if valid {
		return 0
	}
	return 1
}

func zstr(d []byte, s int) []byte {
	for i := s + 1; i < len(d); i++ {
		if d[i] == 0 {
			return d[s+1 : i]
		}
	}
	return d[s+1:]
}

func (st *fqState) filterOut(b *hts.Record) bool {
	o := st.o
	if o.filterTag != "" {
		s := b.AuxFind(o.filterTag)
		if s < 0 {
			return true
		}
		if o.filterVals != nil {
			d := b.Data
			var val string
			switch d[s] {
			case 'i', 'I', 's', 'S', 'c', 'C':
				val = strconv.FormatInt(hts.Aux2i(d, s), 10)
			case 'f':
				val = fmt.Sprintf("%f", hts.Float32At(d, s+1))
			case 'A':
				val = string(d[s+1 : s+2])
			case 'Z', 'H':
				val = string(zstr(d, s))
			default:
				return true
			}
			if !o.filterVals[val] {
				return true
			}
		}
	}
	f := int32(b.Flag)
	return f&o.flagOn != o.flagOn || f&o.flagOff != 0 || (f&o.flagAnyon == 0 && o.flagAnyon != 0) ||
		(f&o.flagAlloff != 0 && f&o.flagAlloff == o.flagAlloff)
}

func (st *fqState) writeIndexRec(out *hts.FqOut, b *hts.Record, seq, qual []byte, haveQual bool) error {
	if len(seq) == 0 {
		return nil
	}
	r := hts.Record{Tid: -1, Pos: -1, Mtid: -1, Mpos: -1}
	r.Flag = (b.Flag | hts.FUnmap) &^ hts.FReverse
	lq := int(b.LQname) - int(b.LExtranul)
	r.Data = append(r.Data, b.Data[:lq]...)
	ex := (4 - (lq & 3)) & 3
	for i := 0; i < ex; i++ {
		r.Data = append(r.Data, 0)
	}
	r.LQname = uint16(lq + ex)
	r.LExtranul = uint8(ex)
	r.LQseq = int32(len(seq))
	i := 0
	for ; i+1 < len(seq); i += 2 {
		r.Data = append(r.Data, hts.NT16(seq[i])<<4|hts.NT16(seq[i+1]))
	}
	if i < len(seq) {
		r.Data = append(r.Data, hts.NT16(seq[i])<<4)
	}
	for k := range seq {
		if haveQual {
			var c byte
			if k < len(qual) {
				c = qual[k]
			}
			r.Data = append(r.Data, c-'!')
		} else {
			r.Data = append(r.Data, byte(st.o.defQual))
		}
	}
	r.Data = append(r.Data, b.Data[b.AuxOff():]...)
	return out.Write(&r)
}

func (st *fqState) outputIndex(b1, b2 *hts.Record) error {
	o := st.o
	b := b1
	if b == nil {
		b = b2
	}
	ifmt := "i*i*"
	if o.haveIndexFormat {
		ifmt = o.indexFormat
	}
	btag, qtag := tag2(o.barcodeTag), tag2(o.qualityTag)
	var br *hts.Record
	bs := -1
	if b1 != nil {
		if bs = b1.AuxFind(btag); bs >= 0 {
			br = b1
		}
	}
	if br == nil && b2 != nil {
		if bs = b2.AuxFind(btag); bs >= 0 {
			br = b2
		}
	}
	if br == nil || br.Data[bs] != 'Z' {
		return nil
	}
	// Pointers into the records: past a value's NUL the next tags follow; past the record, zeros.
	bc := br.Data[bs+1:]
	bcLen := len(zstr(br.Data, bs))
	var qr *hts.Record
	qs := -1
	if b1 != nil {
		if qs = b1.AuxFind(qtag); qs >= 0 {
			qr = b1
		}
	}
	if qr == nil && b2 != nil {
		if qs = b2.AuxFind(qtag); qs >= 0 {
			qr = b2
		}
	}
	var qt []byte
	haveQT := false
	if qr != nil && qr.Data[qs] == 'Z' && len(zstr(qr.Data, qs)) == bcLen {
		qt, haveQT = qr.Data[qs+1:], true
	}
	at := func(v []byte, i int) byte {
		if i < len(v) {
			return v[i]
		}
		return 0
	}
	bp, qp, f, inum := 0, 0, 0, 0
	for inum < 2 {
		if f >= len(ifmt) {
			break
		}
		fc := ifmt[f]
		f++
		var ln, rem int64
		if f < len(ifmt) && ifmt[f] >= '0' && ifmt[f] <= '9' {
			v, n := hts.CStrtol([]byte(ifmt[f:]), 10)
			f += n
			ln, rem = v, v
		} else {
			f++
		}
		be, qe := bp, qp
		for {
			var ok bool
			if ln != 0 {
				ok = at(bc, be) != 0 && rem > 0
				rem--
			} else {
				c := at(bc, be)
				ok = (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z')
			}
			if !ok {
				break
			}
			be++
			qe++
		}
		adv := 0
		if ln == 0 {
			adv = 1
		}
		switch fc {
		case 'n':
			bp, qp = be+adv, qe+adv
		case 'i':
			if k := st.fpi[inum]; k >= 0 {
				seq := make([]byte, 0, be-bp)
				for i := bp; i < be; i++ {
					seq = append(seq, at(bc, i))
				}
				var qual []byte
				if haveQT {
					for i := qp; i < qe; i++ {
						qual = append(qual, at(qt, i))
					}
				}
				if err := st.writeIndexRec(st.outs[k], b, seq, qual, haveQT); err != nil {
					return err
				}
			}
			bp, qp = be+adv, qe+adv
			inum++
		default:
			fmt.Fprintln(os.Stderr, "Unknown index-format code")
			return errFail
		}
	}
	return nil
}

func (st *fqState) flushRec(b []hts.Record, score, best [3]int, nSingle *int64) error {
	o := st.o
	if score[1] > 0 && score[2] > 0 {
		b1, b2 := &b[best[1]], &b[best[2]]
		if o.illumina {
			for _, tag := range []string{tag2(o.barcodeTag), tag2(o.qualityTag)} {
				if s := b1.AuxFind(tag); s >= 0 {
					e := len(b1.Data)
					for i := s; i < len(b1.Data); i++ {
						if b1.Data[i] == 0 {
							e = i
							break
						}
					}
					if e < s+1 {
						e = s + 1
					}
					val := append([]byte{}, b1.Data[s+1:e]...)
					if !b2.AuxUpdateStr(tag, val) {
						return errFail
					}
				}
			}
		}
		if st.outs[st.fpr[1]].Write(b1) != nil || st.outs[st.fpr[2]].Write(b2) != nil {
			return errFail
		}
		if err := st.outputIndex(b1, b2); err != nil {
			return err
		}
	} else if score[1] > 0 || score[2] > 0 {
		k := best[2]
		if score[1] > 0 {
			k = best[1]
		}
		if st.fpse >= 0 {
			if st.outs[st.fpse].Write(&b[k]) != nil {
				return errFail
			}
			*nSingle++
		} else {
			f := st.fpr[2]
			if score[1] > 0 {
				f = st.fpr[1]
			}
			if st.outs[f].Write(&b[k]) != nil {
				return errFail
			}
		}
		var err error
		if score[1] > 0 {
			err = st.outputIndex(&b[k], nil)
		} else {
			err = st.outputIndex(nil, &b[k])
		}
		if err != nil {
			return err
		}
	}
	if score[0] > 0 {
		if st.outs[st.fpr[0]].Write(&b[best[0]]) != nil {
			return errFail
		}
		return st.outputIndex(&b[best[0]], nil)
	}
	return nil
}

func grownCap(c, need int) (int, bool) {
	if need <= c {
		return c, false
	}
	m := uint32(need) - 1
	m |= m >> 1
	m |= m >> 2
	m |= m >> 4
	m |= m >> 8
	m |= m >> 16
	m++
	return int(m) + 32, true
}

func (st *fqState) mainloop(in *hts.AlnIn, h *hts.Header) bool {
	o := st.o
	prg := "fastq"
	if o.fasta {
		prg = "fasta"
	}
	b := make([]hts.Record, 4)
	var caps [4]int
	n := 0
	var curName []byte
	haveCur := false
	curSlot := -1
	var score [3]int
	best := [3]int{-1, -1, -1}
	var nReads, nSingle int64
	valid := false
	for {
		r := in.Read(h, &b[n])
		if r < -1 {
			printError("bam2fq", "Failed to read bam record")
			break
		}
		atEOF := r < 0
		if !atEOF {
			// The slot gets its own buffer (Read may reuse another slot's).
			b[n].Data = append([]byte(nil), b[n].Data...)
			c, moved := grownCap(caps[n], len(b[n].Data))
			caps[n] = c
			if curSlot == n {
				if moved {
					curSlot = -1
				} else {
					curName = append(curName[:0], b[n].Qname()...)
				}
			}
		}
		if !atEOF && st.filterOut(&b[n]) {
			continue
		}
		if !atEOF {
			if o.useOQ {
				if s := b[n].AuxFind("OQ"); s >= 0 && b[n].Data[s] == 'Z' {
					oq := zstr(b[n].Data, s)
					qo := b[n].QualOff()
					for i := 0; i < len(oq) && i < int(b[n].LQseq); i++ {
						b[n].Data[qo+i] = oq[i] - '!'
					}
				}
			}
			if o.noSC {
				removeSoftClips(&b[n], o.sc2aux, o.scAuxTag)
				if b[n].LQseq == 0 {
					continue
				}
			}
			nReads++
		}
		differs := !haveCur || atEOF || string(curName) != string(b[n].Qname())
		if atEOF || differs {
			if haveCur && st.flushRec(b, score, best, &nSingle) != nil {
				break
			}
			if !atEOF {
				curName = append(curName[:0], b[n].Qname()...)
				haveCur = true
				curSlot = n
			}
			score = [3]int{}
			if atEOF {
				valid = true
				break
			}
		}
		q0 := byte(0)
		if qo := b[n].QualOff(); qo < len(b[n].Data) {
			q0 = b[n].Data[qo]
		}
		bScore := 1
		if q0 != 0xff {
			bScore = 2
		}
		f := b[n].Flag
		rp := 0
		if f&hts.FRead1 != 0 && f&hts.FRead2 == 0 {
			rp = 1
		} else if f&hts.FRead2 != 0 && f&hts.FRead1 == 0 {
			rp = 2
		}
		if score[rp] < bScore {
			score[rp] = bScore
			best[rp] = n
			var used [4]bool
			for _, x := range best {
				if x >= 0 {
					used[x] = true
				}
			}
			i := 0
			for i < 4 && used[i] {
				i++
			}
			n = i
		}
	}
	_ = prg
	if !valid {
		printError("bam2fq", "Error writing to FASTx files.: Undefined error: 0")
	}
	fmt.Fprintf(os.Stderr, "[M::bam2fq_mainloop] discarded %d singletons\n", nSingle)
	fmt.Fprintf(os.Stderr, "[M::bam2fq_mainloop] processed %d reads\n", nReads)
	return valid
}

// removeSoftClips is bam_fastq.c's removesoftclips.
func removeSoftClips(b *hts.Record, bkp bool, tag string) {
	nc := int(b.NCigar)
	if nc == 0 {
		return
	}
	cig := make([]uint32, nc)
	nsc := 0
	for i := range cig {
		cig[i] = b.Cigar(i)
		if cig[i]&0xf == 4 {
			nsc++
		}
	}
	if nsc == 0 {
		return
	}
	if tag == "" {
		tag = "s0"
	}
	rev := b.Flag&hts.FReverse != 0
	so, qo := b.SeqOff(), b.QualOff()
	base := func(i int) byte { return (b.Data[so+(i>>1)] >> ((^i & 1) << 2)) & 0xf }
	var tagval []byte
	if bkp {
		if t := b.AuxFind(tag); t >= 0 {
			b.AuxDel(t)
			so, qo = b.SeqOff(), b.QualOff()
		}
		var s []byte
		for k := 0; k < nc; k++ {
			j := k
			if rev {
				j = nc - 1 - k
			}
			s = strconv.AppendUint(s, uint64(cig[j]>>4), 10)
			s = append(s, "MIDNSHP=XB"[cig[j]&0xf])
		}
		s = append(s, ':')
		var cb, cq []byte
		slen := 0
		for _, c := range cig {
			op := c & 0xf
			if (0x3C1A7>>(op<<1))&1 == 0 {
				continue
			}
			l := int(c >> 4)
			if op == 4 {
				for j := 0; j < l; j++ {
					x := base(slen + j)
					if rev {
						cb = append(cb, "!TGKCYSBAWRDMHVN"[x])
					} else {
						cb = append(cb, "=ACMGRSVTWYHKDBN"[x])
					}
					cq = append(cq, 33+b.Data[qo+slen+j])
				}
			}
			slen += l
		}
		if rev {
			for i, j := 0, len(cb)-1; i < j; i, j = i+1, j-1 {
				cb[i], cb[j] = cb[j], cb[i]
				cq[i], cq[j] = cq[j], cq[i]
			}
		}
		s = append(s, cb...)
		s = append(s, ':')
		s = append(s, cq...)
		s = append(s, 0)
		tagval = s
	}
	var nseq, nqual []byte
	slen := 0
	for _, c := range cig {
		op := c & 0xf
		if (0x3C1A7>>(op<<1))&1 == 0 {
			continue
		}
		l := int(c >> 4)
		if op != 4 {
			for j := 0; j < l; j++ {
				nseq = append(nseq, base(slen+j))
				nqual = append(nqual, b.Data[qo+slen+j])
			}
		}
		slen += l
	}
	var ncig []uint32
	prev := uint32(0xff)
	for _, c := range cig {
		op := c & 0xf
		if op == 4 {
			continue
		}
		if op != prev && prev != 0xff {
			ncig = append(ncig, c)
		} else if len(ncig) > 0 {
			l := &ncig[len(ncig)-1]
			*l = ((*l>>4)+(c>>4))<<4 | op
		} else {
			ncig = append(ncig, c)
		}
		prev = op
	}
	aux := append([]byte{}, b.Data[b.AuxOff():]...)
	d := b.Data[:b.LQname]
	for _, c := range ncig {
		d = append(d, byte(c), byte(c>>8), byte(c>>16), byte(c>>24))
	}
	i := 0
	for ; i+1 < len(nseq); i += 2 {
		d = append(d, nseq[i]<<4|nseq[i+1])
	}
	if i < len(nseq) {
		d = append(d, nseq[i]<<4)
	}
	d = append(d, nqual...)
	d = append(d, aux...)
	b.Data = d
	b.NCigar = uint32(len(ncig))
	b.LQseq = int32(len(nseq))
	if tagval != nil {
		b.AuxAppend(tag, 'Z', tagval)
	}
}
