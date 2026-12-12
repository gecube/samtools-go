package main

import (
	"fmt"
	"os"
	"strings"

	"github.com/gecube/samtools-go/internal/hts"
)

// samtools import (bam_import.c) with htslib's FASTQ reader.

const (
	fqI1 = iota
	fqI2
	fqR0
	fqR1
	fqR2
	fqSingle
	fqEnd
)

func importUsage(code int) int {
	t := "Usage: samtools import [options] [file.fastq ...]\n"
	if code == 0 {
		fmt.Print(t)
	} else {
		fmt.Fprint(os.Stderr, t)
	}
	return code
}

func mainImport(args []string) int {
	long := append(globalLongs('@', 'O'),
		longOpt{"no-PG", noArg, 9}, longOpt{"i1", reqArg, 1}, longOpt{"i2", reqArg, 2},
		longOpt{"r1", reqArg, '1'}, longOpt{"r2", reqArg, '2'}, longOpt{"rg", reqArg, 'R'},
		longOpt{"rg-line", reqArg, 'r'}, longOpt{"order", reqArg, 3}, longOpt{"barcode-tag", reqArg, 4},
		longOpt{"quality-tag", reqArg, 5}, longOpt{"UMI-tag", reqArg, 6}, longOpt{"name2", noArg, 'N'},
		longOpt{"umi", noArg, 'U'}, longOpt{"allow-empty", noArg, 'E'})
	opts, ops := getopt(args, "1:2:s:0:bhiT:r:R:o:O:u@:NUE", long)
	var fns [fqEnd]string
	fnOut := "-"
	var idxBoth, casava, umi, name2, allowEmpty, noPG bool
	barcodeSeq, barcodeQual, umiTag := "BC", "QT", "RX"
	aux, haveAux := "", false
	rg, haveRG := "", false
	rgAcc, rgLine, haveRGLine := "", "", false
	order, haveOrder := "", false
	orderStr := 0
	level := -1
	outFmt, haveFmt := "", false
	threads := 0
	for _, o := range opts {
		a := o.arg
		switch o.code {
		case 'b':
			idxBoth = true
		case '0':
			fns[fqR0] = a
		case '1':
			fns[fqR1] = a
		case '2':
			fns[fqR2] = a
		case 1:
			fns[fqI1] = a
		case 2:
			fns[fqI2] = a
		case 's':
			fns[fqSingle] = a
		case 'o':
			fnOut = a
		case 'i':
			casava = true
		case 'U':
			umi = true
		case 4:
			barcodeSeq = a
		case 5:
			barcodeQual = a
		case 6:
			umiTag = a
		case 'T':
			aux, haveAux = a, true
		case 'u':
			level = 0
		case 'R':
			rg, haveRG = a, true
		case 'r':
			if !strings.HasPrefix(a, "@") && rgAcc == "" {
				rgAcc = "@RG"
			}
			if rgAcc != "" {
				rgAcc += "\t"
			}
			rgAcc += a
			rgLine, haveRGLine = rgAcc, true
		case 'N':
			name2 = true
		case 'E':
			allowEmpty = true
		case 9:
			noPG = true
		case 3:
			order, haveOrder = a, true
			if len(a) > 3 && a[2] == ':' {
				orderStr = atoi(a[3:])
			}
		case 'h':
			return importUsage(0)
		case '@':
			n, ok := threadsArg(a)
			if !ok {
				return importUsage(1)
			}
			threads = n
		case 'O':
			f, ok := outFmtArg(a)
			if !ok {
				printError("import", "output format not supported by this port")
				return 1
			}
			outFmt, haveFmt = f, true
		case 2001, 2002, 2004, 2005, 2007, 2008:
		default:
			return importUsage(1)
		}
	}
	if len(ops) == 1 {
		fns[fqSingle] = ops[0]
	} else {
		for i := 0; i < 2 && i < len(ops); i++ {
			fns[fqR1+i] = ops[i]
		}
	}
	type input struct {
		id int
		fq *hts.FastqIn
	}
	var ins []input
	var readStr, indexStr string
	for i, f := range fns {
		if f == "" {
			continue
		}
		fq, err := hts.OpenFastqIn(f)
		if err != nil {
			fmt.Fprintf(os.Stderr, "%s: %v\n", f, err)
			return 1
		}
		defer fq.Close()
		fq.SRANames = name2
		fq.Casava = casava
		if umi {
			fq.UMI = hts.ParseUMITags([]byte(umiTag))
		}
		bt := tag2(barcodeSeq)
		fq.BC = [2]byte{bt[0], bt[1]}
		if haveAux {
			if aux == "" || aux[0] == '*' {
				setFqAux(fq, nil)
			} else {
				setFqAux(fq, []byte(aux))
			}
		}
		switch i {
		case fqI1:
			readStr += " --i1 I1.fastq"
			indexStr += "i*"
		case fqI2:
			readStr += " --i2 I2.fastq"
			indexStr += "i*"
		case fqR0:
			readStr += " -0 unpaired.fastq"
		case fqR1:
			readStr += " -1 R1.fastq"
		case fqR2:
			readStr += " -2 R2.fastq"
		default:
			readStr += " -n -o paired.fastq"
		}
		ins = append(ins, input{i, fq})
	}
	if len(ins) == 0 {
		return importUsage(0)
	}
	if casava {
		readStr += " -i"
		if indexStr == "" {
			readStr += " --index-format 'i*i*'"
		}
	}
	if umi {
		readStr += " -U --UMI-tag " + umiTag
	}
	format := ""
	if f, ok := extFormat(fnOut); ok && f == "b" {
		format = "b"
	}
	if haveFmt {
		format = outFmt
	}
	out, err := openAlignOut(fnOut, format, level, threads)
	if err != nil {
		fmt.Fprintf(os.Stderr, "%s: %v\n", fnOut, err)
		return 1
	}
	var text string
	if readStr != "" {
		text = "@CO\tReverse with: samtools fastq" + readStr
		if indexStr != "" {
			text += " --index-format=\"" + indexStr + "\""
		}
		text += "\n"
	}
	h, err := hts.HeaderFromSAMText([]byte(text))
	if err != nil {
		return 1
	}
	if h.AddLine("HD", "VN", "1.6", "SO", "unsorted", "GO", "query") < 0 {
		fmt.Fprintln(os.Stderr, "Could not set SO and GO in the header.")
		return 1
	}
	if !noPG && h.AddPG("1.25", pgCL("import", args)) != nil {
		fmt.Fprint(os.Stderr, "Failed to add PG line to the header")
		return 1
	}
	var rgFull string
	if haveRGLine {
		if !strings.HasPrefix(rgLine, "@") {
			rgFull = "@RG\t"
		}
		rgFull += rgLine
	} else if haveRG {
		rgFull = "@RG\tID:" + rg
	}
	rgID, haveID := rg, haveRG
	if rgFull != "" {
		// Failures here leave ret at 0 in the C code: nothing written, exit status 0.
		if h.AddLines(rgFull+"\n") != nil {
			out.close()
			return 0
		}
		p := strings.Index(rgFull, "\tID:")
		if p < 0 {
			fmt.Fprintln(os.Stderr, "\"-r RG-LINE\" option contained no ID field")
			out.close()
			return 0
		}
		v := rgFull[p+4:]
		if e := strings.IndexByte(v, '\t'); e >= 0 {
			v = v[:e]
		}
		rgID, haveID = v, true
	}
	if out.writeHeader(h) != nil {
		out.close()
		return 1
	}
	n := len(ins)
	var readNum uint64
	var b hts.Record
	res := 0
	ret := 0
	eof := 0
	bs, bq := tag2(barcodeSeq), tag2(barcodeQual)
	for {
		var idxSeq, idxQual []byte
		res = 0
		for i := 0; i < n; i++ {
			id := ins[i].id
			r := ins[i].fq.Read(&b)
			if r != hts.FqOK {
				code := -2
				if r == hts.FqEOF {
					code = -1
				}
				if ins[i].fq.Kind == hts.KindEmpty {
					if allowEmpty {
						code = -1
					} else {
						code = -2
					}
				}
				res = code
				if code == -1 {
					eof++
					continue
				}
				break
			}
			if id == fqI1 || id == fqI2 {
				idxSeq, idxQual = appendIndex(idxSeq, idxQual, &b)
				continue
			}
			if len(idxSeq) > 0 && (idxBoth || id == fqSingle || id == fqR0 || id == fqR1) {
				b.AuxAppend(bs, 'Z', idxSeq)
				b.AuxAppend(bq, 'Z', idxQual)
			}
			switch id {
			case fqR1:
				if b.Flag&(hts.FRead1|hts.FRead2) == 0 {
					b.Flag |= hts.FRead1
				}
				b.Flag |= hts.FPaired
				if i+1 < n && ins[i+1].id == fqR2 {
					b.Flag |= hts.FMUnmap
				}
			case fqR2:
				b.Flag |= hts.FPaired | hts.FRead2
				if i > 0 && ins[i-1].id == fqR1 {
					b.Flag |= hts.FMUnmap
				}
			}
			if haveID {
				b.AuxAppend("RG", 'Z', append([]byte(rgID), 0))
			}
			if haveOrder {
				tag := tag2(order)
				if orderStr > 0 {
					v := fmt.Sprintf("%0*d", orderStr, readNum)
					readNum++
					if !b.AuxUpdateStr(tag, []byte(v)) {
						ret = -1
						break
					}
				} else {
					v := readNum
					readNum++
					if !b.AuxUpdateInt(tag, int64(v)) {
						ret = -1
						break
					}
					if readNum == 0xffffffff {
						fmt.Fprintln(os.Stderr, "Warning: --order tag has overflowed.  Consider using TAG:LENGTH instead")
					}
				}
			}
			if out.write(h, &b) != nil {
				res = -1
			} else {
				res = 0
			}
		}
		if res < 0 || ret != 0 {
			break
		}
	}
	if ret == 0 {
		if res != -1 {
			printError("import", "truncated file. Aborting")
			ret = res
		} else if eof != n {
			printError("import", "input files with differing number of records")
			ret = -1
		}
	}
	if out.close() != nil {
		ret = -1
	}
	if ret != 0 {
		return 1
	}
	return 0
}

func setFqAux(fq *hts.FastqIn, list []byte) {
	fq.Aux = true
	if list != nil && string(list) != "1" {
		if fq.Tags == nil {
			fq.Tags = map[uint16]bool{}
		}
		c := func(k int) byte {
			if k < len(list) {
				return list[k]
			}
			return 0
		}
		for i := 0; i+3 <= len(list)+1; i += 3 {
			if c(i) == ',' || c(i+1) == ',' || !(c(i+2) == ',' || c(i+2) == 0) {
				e := i + 3
				if e > len(list) {
					e = len(list)
				}
				hts.Warn("fastq_state_set] Bad tag format '%s'; skipping option", list[i:e])
				break
			}
			fq.Tags[uint16(c(i))*256+uint16(c(i+1))] = true
		}
	}
}

func appendIndex(s, q []byte, b *hts.Record) ([]byte, []byte) {
	if len(s) > 0 {
		s[len(s)-1] = '-'
	}
	if len(q) > 0 {
		q[len(q)-1] = ' '
	}
	so, qo := b.SeqOff(), b.QualOff()
	for i := 0; i < int(b.LQseq); i++ {
		c := (b.Data[so+(i>>1)] >> ((^i & 1) << 2)) & 0xf
		s = append(s, "=ACMGRSVTWYHKDBN"[c])
		q = append(q, b.Data[qo+i]+'!')
	}
	return append(s, 0), append(q, 0)
}
