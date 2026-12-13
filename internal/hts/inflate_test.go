package hts

import (
	"bytes"
	"compress/flate"
	"io"
	"math/rand"
	"os"
	"path/filepath"
	"testing"

	kflate "github.com/klauspost/compress/flate"
)

// samples returns inputs of the shapes BGZF blocks have and some that stress the decoder: random bytes, text, long
// runs, short repeats (offsets 1-7), BAM-like records.
func samples(rng *rand.Rand) [][]byte {
	var out [][]byte
	sizes := []int{0, 1, 2, 7, 8, 9, 100, 257, 1000, 4096, 30000, 65280, 65536}
	for _, n := range sizes {
		b := make([]byte, n)
		rng.Read(b)
		out = append(out, b)
		t := make([]byte, n)
		for i := range t {
			t[i] = "ACGTN\t\n0123456789"[rng.Intn(17)]
		}
		out = append(out, t)
		r := bytes.Repeat([]byte{byte(rng.Intn(256))}, n)
		out = append(out, r)
		for period := 2; period <= 9; period++ {
			p := make([]byte, period)
			rng.Read(p)
			out = append(out, bytes.Repeat(p, n/period+1)[:n])
		}
		m := make([]byte, 0, n)
		for len(m) < n {
			if len(m) > 10 && rng.Intn(3) == 0 {
				off := 1 + rng.Intn(min(len(m), 40000))
				l := 3 + rng.Intn(300)
				for k := 0; k < l && len(m) < n; k++ {
					m = append(m, m[len(m)-off])
				}
			} else {
				m = append(m, byte(rng.Intn(256)))
			}
		}
		out = append(out, m)
	}
	return out
}

func compressAll(t *testing.T, data []byte) [][]byte {
	var outs [][]byte
	for _, level := range []int{flate.NoCompression, flate.BestSpeed, 2, 4, flate.DefaultCompression, flate.BestCompression, flate.HuffmanOnly} {
		var b bytes.Buffer
		w, _ := flate.NewWriter(&b, level)
		w.Write(data)
		w.Close()
		outs = append(outs, b.Bytes())
	}
	for _, level := range []int{1, 5, 6, 9, kflate.HuffmanOnly, kflate.ConstantCompression} {
		var b bytes.Buffer
		w, _ := kflate.NewWriter(&b, level)
		w.Write(data)
		w.Close()
		outs = append(outs, b.Bytes())
	}
	return outs
}

func TestInflateRoundTrip(t *testing.T) {
	rng := rand.New(rand.NewSource(1))
	z := new(Inflater)
	out := make([]byte, bgzfMaxBlock)
	for _, data := range samples(rng) {
		for ci, c := range compressAll(t, data) {
			n, err := z.Inflate(out, c)
			if err != nil {
				t.Fatalf("len %d, compressor %d: %v", len(data), ci, err)
			}
			if !bytes.Equal(out[:n], data) {
				t.Fatalf("len %d, compressor %d: output differs", len(data), ci)
			}
		}
	}
}

// stdInflate decodes with compress/flate, limited to 64 KiB like a BGZF block.
func stdInflate(c []byte) ([]byte, error) {
	r := flate.NewReader(bytes.NewReader(c))
	b, err := io.ReadAll(io.LimitReader(r, bgzfMaxBlock+1))
	if err == nil && len(b) > bgzfMaxBlock {
		err = errInflateTooLarge
	}
	return b, err
}

// TestInflateDamaged flips bits and truncates streams: the decoder must fail where compress/flate fails, and give the
// same bytes where it does not.
func TestInflateDamaged(t *testing.T) {
	rng := rand.New(rand.NewSource(2))
	z := new(Inflater)
	out := make([]byte, bgzfMaxBlock)
	disagree := 0
	for _, data := range samples(rng) {
		for _, c := range compressAll(t, data) {
			for trial := 0; trial < 8; trial++ {
				d := append([]byte(nil), c...)
				switch {
				case len(d) == 0:
					continue
				case trial == 0:
					d = d[:rng.Intn(len(d))]
				default:
					for k := 0; k < 1+rng.Intn(3); k++ {
						d[rng.Intn(len(d))] ^= 1 << rng.Intn(8)
					}
				}
				want, werr := stdInflate(d)
				n, err := z.Inflate(out, d)
				if (err == nil) != (werr == nil) {
					disagree++
					if disagree < 5 {
						t.Logf("len %d trial %d: ours %v, compress/flate %v", len(data), trial, err, werr)
					}
					continue
				}
				if err == nil && !bytes.Equal(out[:n], want) {
					t.Fatalf("len %d trial %d: output differs from compress/flate", len(data), trial)
				}
			}
		}
	}
	if disagree > 0 {
		t.Errorf("%d damaged streams where success differs from compress/flate", disagree)
	}
}

// TestInflateCorpusBlocks decodes every block of the conformance corpus's BAMs (when present) and compares with
// klauspost's decoder.
func TestInflateCorpusBlocks(t *testing.T) {
	root := os.Getenv("HTS_CORPUS")
	if root == "" {
		t.Skip("HTS_CORPUS not set")
	}
	files, _ := filepath.Glob(filepath.Join(root, "*", "*.bam"))
	z := new(Inflater)
	ref := newInflater()
	out := make([]byte, bgzfMaxBlock)
	blocks := 0
	for _, f := range files {
		fh, err := os.Open(f)
		if err != nil {
			t.Fatal(err)
		}
		br := newBufReader(fh)
		var base int64
		for {
			raw, eof, err := rawBlock(br, base)
			if eof || err != nil {
				break
			}
			base += int64(len(raw))
			payload := raw[bgzfHeaderLen : len(raw)-bgzfFooterLen]
			want, werr := ref.inflateKlauspost(raw, 0)
			n, err := z.Inflate(out, payload)
			if (err == nil) != (werr == nil) {
				t.Errorf("%s block at %d: ours %v, klauspost %v", f, base, err, werr)
				continue
			}
			if err == nil && !bytes.Equal(out[:n], want) {
				t.Errorf("%s block at %d: output differs", f, base)
			}
			blocks++
		}
		fh.Close()
	}
	t.Logf("%d blocks from %d files", blocks, len(files))
}

func BenchmarkInflate(b *testing.B) {
	path := os.Getenv("HTS_BENCH_BAM")
	if path == "" {
		b.Skip("HTS_BENCH_BAM not set")
	}
	fh, err := os.Open(path)
	if err != nil {
		b.Fatal(err)
	}
	br := newBufReader(fh)
	var raws [][]byte
	var base int64
	total := 0
	for len(raws) < 2000 {
		raw, eof, err := rawBlock(br, base)
		if eof || err != nil {
			break
		}
		base += int64(len(raw))
		raws = append(raws, raw)
	}
	z := new(Inflater)
	ref := newInflater()
	out := make([]byte, bgzfMaxBlock)
	for _, r := range raws {
		d, _ := ref.inflateKlauspost(r, 0)
		total += len(d)
	}
	b.Run("ours", func(b *testing.B) {
		b.SetBytes(int64(total))
		for i := 0; i < b.N; i++ {
			for _, r := range raws {
				if _, err := z.Inflate(out, r[bgzfHeaderLen:len(r)-bgzfFooterLen]); err != nil {
					b.Fatal(err)
				}
			}
		}
	})
	b.Run("klauspost", func(b *testing.B) {
		b.SetBytes(int64(total))
		for i := 0; i < b.N; i++ {
			for _, r := range raws {
				d, err := ref.inflateKlauspost(r, 0)
				if err != nil {
					b.Fatal(err)
				}
				blockPool.Put(d[:cap(d)])
			}
		}
	})
}
