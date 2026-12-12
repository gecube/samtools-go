# Go port notes

Build: `go build -o bin/samtools ./cmd/samtools` (Go 1.27, klauspost/compress v1.20.5).

## What comes from where

| Port | C source ported |
|---|---|
| `internal/hts/input.go` | `hts_detect_format2` (BGZF/BAM/empty/text), `bgzf_tell` normalisation, `hts_check_EOF` / `bgzf_check_EOF`, `bgzf_close` failing after a read error. BGZF itself is internal/hts/bgzf.go. |
| `internal/hts/header.go` | `bam_hdr_read`, `sam_hdr_sanitise`, `sam_hdr_write` (SAM text + `@SQ` stubs when the text has none), `bam_hdr_write`. |
| `internal/hts/hrecs.go` | header.c: `sam_hdr_fill_hrecs`, `sam_hrecs_parse_lines` / `_single_line`, `sam_hrecs_update_hashes` (SQ/RG/PG, AN alt names, LN fix-up, `refs_changed`), `add_stub_ref_sq_lines`, `sam_hdr_update_target_arrays`, `sam_hdr_name2tid`, `sam_hdr_link_pg`, `sam_hdr_pg_id`, `sam_hdr_add_pg`, `sam_hrecs_rebuild_text`. |
| `internal/hts/record.go` | `bam_read1` (incl. qname NUL fix-up, `bam_tag2cigar`, bin recompute, CIGAR/SEQ check), `sam_read1_bam`'s tid range check, `bam_endpos`, `hts_reg2bin`, `skip_aux`, `bam_aux_get`, `bam_write1` (incl. CG for >65535 ops), sam_view.c `adjust_tags`. |
| `internal/hts/format.go` | `sam_format1_append`, `sam_format_aux1`. |
| `internal/hts/cfmt.go` | C `%g` as the platform libc prints it (macOS libc with its tie rule on darwin, glibc elsewhere: `libc_darwin.go`, `libc_other.go`) and kstring.c `kputd`; checked against libhts on 300k values, and against the host libc in `cfmt_libc_test.go`. |
| `internal/hts/khash.go`, `index.go` | klib khash (int keys), `hts_idx_init/push/finish`, `insert_to_b/l`, `update_loff`, `compress_binning`, `idx_save_core`, `idx_read_core`, `hts_idx_get_stat`, index file lookup. |
| `internal/hts/iter.go` | `hts_itr_query`, `hts_itr_off`, `hts_itr_next`, `hts_parse_region` (braces, thousands separators), `hts_parse_decimal`. |
| `cmd/samtools/view.go` | `main_samview`, `process_aln` (flag/MAPQ filters), `stream_view`, `multi_region_view`, PG line (`samtools_add_pg_line`). |
| `cmd/samtools/index.go` | `bam_index`, `sam_index_build3`, `sam_index`, `bam_idxstats`, `slow_idxstats`. |
| `cmd/samtools/stats.go` | `bam_flagstat` (default/json/tsv), `main_quickcheck`. |
| `cmd/samtools/getopt.go`, `main.go` | getopt_long with permutation, `bam_str2flag`, `parse_int_value`. |
| `cmd/samtools/sort.go` | bam_sort.c: `bam_sort` / `bam_sort_core_ext` (in memory), `strnum_cmp`, `bam1_cmp_core` / `heap_lt` order, `set_sort_order`; `bam_merge` / `bam_merge_core2` with `trans_tbl_init`, `trans_tbl_add_sq`, `trans_rg_pg`, `finish_rg_pg`, `finish_merged_header`, `bam_translate`, `gen_unique_id` (POSIX `srand48`/`lrand48`). |
| `cmd/samtools/cat.go` | bam_cat.c `main_cat`, `cat_check_merge_hdr`, `bam_cat` (raw block copy, EOF block handling); bam_reheader.c `main_reheader`, `bam_reheader`. |
| `internal/hts/hrecs.go`, `samheader.go` | header.c line lookups and edits (`sam_hdr_find_*`, `count_lines`, `add_lines`, `add_line`, `update_line`, `remove_tag_id`, `line_index`, `line_name`), `sam_hdr_build_from_sam_file` for SAM header files. |
| `cmd/samtools/viewexpr.go`, `internal/expr/`, `internal/hts/exprsupport.go` | htslib hts_expr.c (parsed while each record is evaluated, as in htslib: a syntax error or a B-array tag fails on the first record, exit 1, earlier records already written; both sides of `&&`/`\|\|` evaluated), sam.c `bam_sym_lookup` / `sam_passes_filter`; C `strtod`; `=~`/`!~` through a byte-level engine reproducing the platform's regcomp(REG_EXTENDED\|REG_NOSUB), not Go `regexp`: macOS libc on darwin (matches the oracle on 560k random pattern/subject pairs; one macOS quirk with `[[:<:]]`-only branches not reproduced, see ere.go), glibc's dialect elsewhere (GNU escapes, backreferences by backtracking, empty branches, consecutive repetitions; `regex_darwin.go`, `regex_other.go`). `ere_libc_test.go` compares it with the host libc. |
| `cmd/samtools/faidx.go`, `internal/faidx/` | samtools faidx.c and htslib faidx.c (`fai_build_core`, `fai_save`, fetch/clamping, region parsing) and the BGZF `.gzi` index (bgzf.c). |

## Decisions

- Records are decoded and formatted from raw BAM bytes, not through biogo's `bam.Reader`/`sam.Record`: biogo's
  SAM text differs (floats, `H` tags, header rewrites; see [findings/biogo-*.md](https://github.com/gecube/hts-conformance/tree/main/findings)) and the header text must be kept
  byte for byte.
- The BAI is built by a port of htslib's indexer, not biogo's `bam.Index` (panics on reads crossing a 16 kb tile;
  different bin order and chunking): [findings/biogo-index-tile-boundary-panic.md](https://github.com/gecube/hts-conformance/blob/main/findings/biogo-index-tile-boundary-panic.md), [findings/biogo-bai-layout.md](https://github.com/gecube/hts-conformance/blob/main/findings/biogo-bai-layout.md).
- Virtual offsets follow `bgzf_tell` (at a block end: next block, offset 0); biogo's reader did not
  ([findings/biogo-bgzf-virtual-offset-block-end.md](https://github.com/gecube/hts-conformance/blob/main/findings/biogo-bgzf-virtual-offset-block-end.md), [findings/biogo-bgzf-seek-stale-header.md](https://github.com/gecube/hts-conformance/blob/main/findings/biogo-bgzf-seek-stale-header.md)).
- The header is parsed only when htslib parses it (adding @PG, region names), so failures and target-array changes
  happen in the same cases.
- BGZF is the port's own codec (internal/hts/bgzf.go) over klauspost/compress/flate, with htslib's semantics
  (empty blocks skipped, CRC32 checked, ISIZE not, normalised virtual offsets, records kept within a block as
  `bgzf_flush_try` does; default level 7, the closest to htslib's default size). biogo's `bgzf` is tied to
  compress/gzip and was 1.5x slower per core ([findings/biogo-bgzf-compress-gzip-throughput.md](https://github.com/gecube/hts-conformance/blob/main/findings/biogo-bgzf-compress-gzip-throughput.md)); biogo/hts is no
  longer a dependency.
- `-@ N` gives N decompression workers for input and N compression workers for output (htslib shares one pool of
  N); without `-@`, (de)compression runs in the calling goroutine. With workers, reading adds one fetcher goroutine
  for raw block I/O and writing one ordered-writer goroutine, like htslib's reader/writer threads. sort cuts each
  block in max(1, N) chunks sorted on their own goroutines, as sort_blocks does. Go's runtime still runs extra
  threads: GC mark workers (about GOMAXPROCS/4 in the background, plus assists), sysmon, and threads parked in
  syscalls; GOMAXPROCS is left at NumCPU. cat, reheader and faidx use no workers, as in samtools.
- sort follows bam_sort_core_ext: records are buffered up to `-m` × threads bytes, counted as samtools counts them
  (sizeof(bam1_t) + l_data, 8-aligned), each full block is sorted (stable, in `-@` chunks merged with ties to the
  earlier chunk) and written to `<-T prefix>.NNNN.bam` at level 1 (exclusive create, `-NNN` retries; prefix
  defaults to `<out>.tmp`, or `./samtools.<pid>.<n>.tmp` for stdout), with samtools' consolidation of temp files
  (32 newest / all 64), then the files and the last block are merged by `heap_lt` (key, then source) and the temp
  files deleted. The keys: coordinate = tid as unsigned (-1 last), pos+1, strand; queryname = `strnum_cmp`, then
  READ1/READ2/supplementary/secondary. Go's collector gets a soft memory limit of 1.5 × the block + 64 MiB.
- merge picks the least head by `heap_lt`'s total order. cat and reheader copy the compressed blocks after the header
  verbatim, as samtools does.
- Not ported: SAM/CRAM input (except SAM header files for reheader/cat -h), CSI indexes, sort -t/-M/--template-coordinate,
  merge -h/-R/-L/-t/-X/-b, cat CRAM options, reheader -c/-i (BAM -i fails as in samtools), view filters other than
  -f/-F/-G/--rf/-q/-N/-e/--keep-tag/-x and flag edits.
- A BGZF block with a wrong ISIZE is read like htslib does (CRC checked, ISIZE ignored); biogo rejected it
  ([findings/biogo-bgzf-isize-mismatch.md](https://github.com/gecube/hts-conformance/blob/main/findings/biogo-bgzf-isize-mismatch.md)).
