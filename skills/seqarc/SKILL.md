---
name: seqarc
description: "Archive, restore, inspect, and validate sequencing reads with the SeqArc CLI. Use when a user asks to compress FASTQ files into .seqarc archives, build or reuse a SeqArc genome index, decompress an archive, extract selected reads or streams, verify archive integrity, or reduce stored identifiers and quality scores."
---

# SeqArc

SeqArc stores fastq reads as compact alignments against a reference and compresses the result. Archives embed the reference bases they need: compression requires a genome index, but decompression is self-contained.
SeqArc is optimized for high compression ratio and fast decompression speed.

## Setup

Run `seqarc --version`, if it is not available or the version is below 0.2.0, continue to read this section. Otherwise, skip this section.

Download a prebuilt binary from the [SeqArc GitHub releases page](https://github.com/regulatory-genomics/seqarc/releases). The release provides a Linux x86_64 archive. Set `VERSION` to the desired release without the leading `v`, then install it in a user-local directory:

```bash
VERSION=0.2.0
ASSET="seqarc-${VERSION}-linux-x86_64.tar.gz"
curl -fLO "https://github.com/regulatory-genomics/seqarc/releases/download/v${VERSION}/${ASSET}"
curl -fLO "https://github.com/regulatory-genomics/seqarc/releases/download/v${VERSION}/SHA256SUMS"
sha256sum --check --ignore-missing SHA256SUMS
tar -xzf "$ASSET"
mkdir -p "$HOME/.local/bin"
install -m 0755 "seqarc-${VERSION}-linux-x86_64/seqarc" "$HOME/.local/bin/seqarc"
```

Ensure `$HOME/.local/bin` is on `PATH`. If no release asset matches the platform, build from source instead.

## Workflow

### Build genome index

Build an index once per species, then reuse it for every compression against that reference.

Default `minibwa` indexes are suitable for ordinary read alignment and can be built using:

```bash
seqarc index genome.fa -o genome.minibwa.seqarc-index
```

For RNA-seq reads, use a STAR-style spliced index, pass the aligner at index time and gtf annotations:

```bash
seqarc index genome.fa -o genome.star.seqarc-index --aligner star --gtf genes.gtf --threads 16
```

### Compression

Seqarc accepts up to four fastq files: read1, read2 and two index reads. A minimum of one file must be provided.
A single `-1` makes a single-end archive.

Compress with explicit mates and a new archive path:

```bash
seqarc compress --index genome.star.seqarc-index -1 sample_R1.fastq.zst -2 sample_R2.fastq.zst -o sample.seqarc
```

Index reads are separate I1/I2 FASTQ streams. `--index-range` instead extracts bases from a biological mate into an embedded index. Its form is `R1:START:END` or `R2:START:END` (use these letter labels, not a mate number); coordinates are one-based and inclusive, and the option may be repeated:

```bash
seqarc compress --index idx \
    -1 R1.fq.gz -2 R2.fq.gz \
    --index-range R1:1:12 \
    --index-read-1 I1.fq.gz --index-read-2 I2.fq.gz \
    -o tenx.seqarc
```

### Validation

After every compression, perform a full validation before treating the archive as complete, reporting success, or deleting the original inputs.

For a lossless archive, verify checksums and compare the entire archive against every original input:

```bash
seqarc verify reads.seqarc
seqarc validate reads.seqarc \
    -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz
```

Include all stored streams: for each compressed index read, add its original with `--index-read-1` or `--index-read-2`. Do not pass `--records`; omitting it validates the whole archive. For an archive with reduced identifiers, pass `--id-prefix-chars` or `--id-field` exactly as used during compression.

When `--no-ids`, `--no-quality`, or a lossy quality mode means the archive intentionally differs from the originals, standalone `validate` cannot compare against them. Still perform a full decode without `--records` and report that input comparison was not applicable:

```bash
seqarc validate reads.seqarc
```

If full validation fails, do not report the compression as successful or present the archive as validated. Retain the inputs and archive for diagnosis.

### Decompress

```bash
seqarc decompress reads.seqarc -1 restored_R1.fastq.gz -2 restored_R2.fastq.gz
```

A `.gz` output suffix selects gzip. `.zst` does **not**: zstd is an accepted input format, but decompression only writes plain or gzip. Use `--gzip` or `--plain` to override suffix detection.

## Protect the data

- Do not pass `--force` or reuse an output path unless the user intends to replace that file. Never overwrite originals or the only copy of an archive.
- Keep compression lossless unless the user explicitly accepts data reduction. `--no-ids`, `--no-quality`, identifier selection, and `illumina`/`binary`/`qvz` quality modes change what decodes. Follow [references/semantics.md](references/semantics.md) before using them, and use a new archive name.
- `verify` proves framing and checksums, not that decoded records match the inputs. It and the automatic post-compression check never replace the required full validation.

## Task guides

- references/semantics.md: index and archive reuse, output/input formats, validation levels, lossy options, and failure behavior.
