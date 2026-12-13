# samtools-go

An experimental port of [samtools](https://github.com/samtools/samtools) 1.25 to Go. It keeps samtools' command-line
interface, and on the commands it covers its output is byte for byte samtools' output.

It is an experiment, not a replacement for samtools, and not for clinical or diagnostic use.

## Status

| Slice | Commands | Conformance (hts-conformance) |
|---|---|---|
| 1 | `view`, `index`, `idxstats`, `flagstat`, `quickcheck` | 19,577 / 19,577 |
| 2 | `sort`, `merge`, `cat`, `reheader`, `faidx`; `view -N`, `-e`, `@PG` | 25,453 / 25,453 |
| 3 | `collate`, `fixmate`, `markdup`, `fastq`/`fasta`, `import` | 25,770 / 25,779 (9 known: samtools#2447) |
| 4 | bcftools `view`, `query`, `index`, `sort`, `concat`, `filter` | 33,929 / 33,935 (6 known: bcftools#2629, #2630) |

The build gives two binaries, `samtools` and `bcftools`.

Next: slice 5, `mpileup`/`call`, then CRAM and minibwa.

Limits for now:

- Input is BAM, SAM text or FASTQ/FASTA (no CRAM), and indexes are BAI only (no CSI).
- Reading is 2.5–3.9x slower than samtools, because pure-Go inflate is slower than libdeflate. Sort and merge take
  1.04–1.3x samtools' time (`STATUS.md` in hts-conformance).
- Floats are printed the way the platform's libc prints `%g` (`internal/hts/cfmt.go`): macOS libc on macOS, glibc
  elsewhere. They differ on exact ties and on negative NaN, and so does samtools between the two.
- `=~` in `-e` reads patterns the way the platform's `regcomp` does (`internal/expr/ere.go`): macOS libc's dialect on
  macOS, glibc's elsewhere (GNU escapes such as `\w` and `\b`, backreferences, empty alternatives).

## Build

```sh
go build -o bin/samtools ./cmd/samtools    # Go 1.27
go build -o bin/bcftools ./cmd/bcftools
```

The only dependency is [klauspost/compress](https://github.com/klauspost/compress). The port started on
[bíogo/hts](https://github.com/biogo/hts). Its BGZF reader became the bottleneck, and most of what it formatted differed
from htslib, so BGZF, records, headers and indexes are now ported from htslib directly. `=~` in `-e` uses an engine
written for the port that follows the platform's `regcomp` (`internal/expr/ere.go`).

## CI

`.github/workflows/ci.yml`: build, vet and test on Linux and macOS (the tests compare `%g` and `regcomp` with the
platform's own libc through cgo), then the conformance harness against samtools 1.25 built on macOS and on Linux.
Pushes leave out the 1M-read BAM; the weekly run and a manual run (`full`) include it.

## Conformance

The tests live in [hts-conformance](https://github.com/gecube/hts-conformance), which compares the port with samtools
1.25 command by command:

```sh
git clone https://github.com/gecube/hts-conformance ../hts-conformance
cd ../hts-conformance
oracle/build.sh && corpus/gen.sh
python3 -I harness/diff.py --impl go
```

`CONFORMANCE` names the hts-conformance commit that this port last passed. Paths like `findings/…` in comments and notes are in hts-conformance.

`NOTES.md` lists which C functions each file ports and the design decisions. The bíogo/hts bugs found while porting
are filed under [biogo/hts#171](https://github.com/biogo/hts/issues/171).

## How this was made

Most of the work (the port, the harness and the analysis) was done by Claude Opus 5.5 on my Mac; I directed it and
checked the results myself.

## License

MIT (`LICENSE`). Most of the logic is ported from htslib and samtools. Those parts keep their original notices
(`THIRD_PARTY_NOTICES.md`).
