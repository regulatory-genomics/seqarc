# Behavior and constraints

These notes describe SeqArc 0.2.0. Run `seqarc <command> --help` to confirm the installed version; README text can describe library capabilities that the CLI does not expose.

## Indexes and archives

- An index holds the reference and alignment backend. Compression requires it. Archives embed the needed reference bases, so decoding needs neither the original reference nor the index.
- Reuse an index across compressions against the same reference. Produce a new index for another reference or backend. Indexing can be the expensive step, so do not rebuild it for each input file.
- Compression groups records into independently decompressible chunks (250,000 records by default). This enables metadata inspection and range decoding without making each record independently random-accessible.
- Inputs may be plain, gzip, or zstd. Decompressed outputs are plain or gzip only. A `.gz` suffix selects gzip; `--gzip` and `--plain` override suffix-based selection. `--gzip-level` accepts 0–9.

## Validation levels

- Compression runs a preliminary post-validation of the first 1,000,000 decoded records by default. It never replaces the required full validation. Set `--post-validate-records 0` only when disabling that preliminary check is intended.
- `info` decodes no records.
- `verify` checks framing and checksums without decoding records. It can detect damage but says nothing about whether a valid archive contains the intended reads.
- `validate ARCHIVE` fully decodes and validates the archive. With original FASTQ arguments it compares reconstructed content, stopping on a mismatch or missing record. After every compression, run it without `--records` and require success before reporting completion or removing originals.
- Standalone `validate` can adjust identifier comparisons for `--id-prefix-chars` and `--id-field`. It does not take quality-mode or omission options, so comparison against originals is not valid for `--no-ids`, `--no-quality`, or lossy quality archives. For those archives, a successful full-decode validation without originals is still required, but it does not establish exact match with the inputs.

## Reduction options

Only apply these when the user has agreed to the information loss or field removal, and encode to a new archive:

- `--no-ids` removes identifiers. `--id-prefix-chars N` keeps at most the first `N` characters after `@`; `--id-field N` keeps only the zero-based Nth whitespace-delimited identifier field. The two selection flags conflict with `--no-ids`.
- `--no-quality` omits quality strings.
- `--quality-mode illumina` applies Illumina-style quality binning.
- `--quality-mode binary` requires `--binary-threshold`, `--binary-high`, and `--binary-low`.
- `--quality-mode qvz` requires a positive `--qvz-ratio` target in bits per quality symbol and supports reads of at most 1022 bases. Gains depend on the input's quality entropy.

These modes affect encoding only. Ordinary decompression still restores valid FASTQ; for lossy modes the qualities are the quantized values, not the originals. Lossy gains are data-dependent, so do not promise a size reduction without measuring it.

## Failure and recovery

Archive checksums localize damage at the header and chunk level. The README describes skipping damaged chunks with `--best-effort`, but SeqArc 0.2.0 exposes no such option on `decompress` or `validate`. Do not assume skipped-chunk recovery is available, and do not pass an option merely because the README mentions it. A failed CLI decode is not a recovery operation.

On failure, retain the archive and original inputs, capture the exact command and error, and verify the archive independently with `verify`. A failed full validation means the compression has not been validated successfully. Only use a copy when experimenting; do not overwrite the sole archive, delete inputs, or claim record counts for unrecovered data.
