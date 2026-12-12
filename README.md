# samtools-go

An experimental port of [samtools](https://github.com/samtools/samtools) 1.25 to Go. It keeps samtools' command-line
interface, and on the commands it covers its output is byte for byte samtools' output.

It is an experiment, not a replacement for samtools, and not for clinical or diagnostic use.

## Status

| Slice | Commands | Conformance (hts-conformance) |
|---|---|---|
| 1 | `view`, `index`, `idxstats`, `flagstat`, `quickcheck` | 19,016 / 19,016 |
| 2 | `sort`, `merge`, `cat`, `reheader`, `faidx`; `view -N`, `-e`, `@PG` | 24,720 / 24,720 |

Next: slice 3 (`collate`, `fixmate`, `markdup`, `fastq`, `import`), then VCF/BCF and bcftools, `mpileup`/`call`, CRAM,
minibwa.

Limits for now:

- Input is BAM only (no SAM or CRAM input), and indexes are BAI only (no CSI).
- Reading is 2.5–3.9x slower than samtools, because pure-Go inflate is slower than libdeflate. Sort and merge take
  1.04–1.3x samtools' time (`STATUS.md` in hts-conformance).
- Floats are printed the way the platform's libc prints `%g` (`internal/hts/cfmt.go`): macOS libc on macOS, glibc
  elsewhere. They differ on exact ties and on negative NaN, and so does samtools between the two.
- `=~` in `-e` reads patterns the way macOS `regcomp` does on every platform (`internal/expr/ere.go`). On Linux,
  samtools uses glibc's `regcomp`, which reads some patterns differently (GNU escapes such as `\w`, empty
  alternatives); `go test -run TestEREAgainstLibc -v ./internal/expr` lists the differences on the platform it runs on.

## Build

```sh
go build -o bin/samtools ./cmd/samtools    # Go 1.27
```

The only dependency is [klauspost/compress](https://github.com/klauspost/compress). The port started on
[bíogo/hts](https://github.com/biogo/hts). Its BGZF reader became the bottleneck, and most of what it formatted differed
from htslib, so BGZF, records, headers and indexes are now ported from htslib directly. `=~` in `-e` uses an engine
written for the port that follows macOS `regcomp` (`internal/expr/ere.go`).

## CI

`.github/workflows/ci.yml`: build, vet and test on Linux and macOS (the tests compare `%g` and `regcomp` with the
platform's own libc through cgo), then the conformance harness against samtools 1.25 on macOS (required) and Linux
(reported, allowed to fail). Pushes leave out the 1M-read BAM; the weekly run and a manual run (`full`) include it.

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
