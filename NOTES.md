# Go port notes

Build: `go build -o bin/samtools ./cmd/samtools` (Go 1.27, biogo/hts v1.4.5).

## What comes from where

| Port | C source ported |
|---|---|
| `internal/hts/input.go` | `hts_detect_format2` (BGZF/BAM/empty/text), `bgzf_tell` normalisation, `hts_check_EOF` / `bgzf_check_EOF`, `bgzf_close` failing after a read error. BGZF reading, seeking and decompression are biogo's `bgzf.Reader`. |
| `internal/hts/header.go` | `bam_hdr_read`, `sam_hdr_sanitise`, `sam_hdr_write` (SAM text + `@SQ` stubs when the text has none), `bam_hdr_write`. |
| `internal/hts/hrecs.go` | header.c: `sam_hdr_fill_hrecs`, `sam_hrecs_parse_lines` / `_single_line`, `sam_hrecs_update_hashes` (SQ/RG/PG, AN alt names, LN fix-up, `refs_changed`), `add_stub_ref_sq_lines`, `sam_hdr_update_target_arrays`, `sam_hdr_name2tid`, `sam_hdr_link_pg`, `sam_hdr_pg_id`, `sam_hdr_add_pg`, `sam_hrecs_rebuild_text`. |
| `internal/hts/record.go` | `bam_read1` (incl. qname NUL fix-up, `bam_tag2cigar`, bin recompute, CIGAR/SEQ check), `sam_read1_bam`'s tid range check, `bam_endpos`, `hts_reg2bin`, `skip_aux`, `bam_aux_get`, `bam_write1` (incl. CG for >65535 ops), sam_view.c `adjust_tags`. |
| `internal/hts/format.go` | `sam_format1_append`, `sam_format_aux1`. |
| `internal/hts/cfmt.go` | C `%g` (macOS libc, incl. its tie rule) and kstring.c `kputd`; checked against libhts on 300k values. |
| `internal/hts/khash.go`, `index.go` | klib khash (int keys), `hts_idx_init/push/finish`, `insert_to_b/l`, `update_loff`, `compress_binning`, `idx_save_core`, `idx_read_core`, `hts_idx_get_stat`, index file lookup. |
| `internal/hts/iter.go` | `hts_itr_query`, `hts_itr_off`, `hts_itr_next`, `hts_parse_region` (braces, thousands separators), `hts_parse_decimal`. |
| `cmd/samtools/view.go` | `main_samview`, `process_aln` (flag/MAPQ filters), `stream_view`, `multi_region_view`, PG line (`samtools_add_pg_line`). |
| `cmd/samtools/index.go` | `bam_index`, `sam_index_build3`, `sam_index`, `bam_idxstats`, `slow_idxstats`. |
| `cmd/samtools/stats.go` | `bam_flagstat` (default/json/tsv), `main_quickcheck`. |
| `cmd/samtools/getopt.go`, `main.go` | getopt_long with permutation, `bam_str2flag`, `parse_int_value`. |

## Decisions

- Records are decoded and formatted from raw BAM bytes, not through biogo's `bam.Reader`/`sam.Record`: biogo's
  SAM text differs (floats, `H` tags, header rewrites; see findings/biogo-*.md) and the header text must be kept
  byte for byte.
- The BAI is built by a port of htslib's indexer, not biogo's `bam.Index` (panics on reads crossing a 16 kb tile;
  different bin order and chunking): findings/biogo-index-tile-boundary-panic.md, findings/biogo-bai-layout.md.
- Virtual offsets: biogo's `LastChunk().End`, normalised to htslib's `(next block, 0)` at block ends using the BSIZE
  read from the file: findings/biogo-bgzf-virtual-offset-block-end.md, findings/biogo-bgzf-seek-stale-header.md.
- The header is parsed only when htslib parses it (adding @PG, region names), so failures and target-array changes
  happen in the same cases.
- Concurrency: biogo decompresses on `max(min(8, NumCPU/2), 2, @+1)` goroutines and compresses on `max(4, @)`;
  output never depends on it. Go's inflate is ~4x slower per core than libdeflate; that is the bottleneck.
- Not ported: SAM/CRAM input, CSI indexes, view filters other than -f/-F/-G/--rf/-q/--keep-tag/-x and flag edits.
- Known divergence: a BGZF block with a wrong ISIZE stops the port (biogo checks it, htslib does not):
  findings/biogo-bgzf-isize-mismatch.md.
