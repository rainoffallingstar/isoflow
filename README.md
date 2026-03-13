# isoflow

This repository wraps a mouse RNA-seq transcript/isoform workflow built around **StringTie** (assembly/quantification) and **IsoformSwitchAnalyzeR** (isoform switch detection + predicted consequences). The primary interface is a Go CLI (`isoflow`) that prepares IsoformSwitchAnalyzeR-ready inputs from BAMs and emits files you can feed into your own Part1/Part2 R scripts.

## Repo Layout
- `cmd/isoflow/`: Go CLI source.
- `isoform_analysis.R`: legacy/example analysis script (parameterized; see below).
- `testdata/`: large local datasets and analysis artifacts (ignored by git; see `.gitignore`).
  - Structure and notes: `testdata/README.md`

## Quickstart (Go CLI)
Build:

```bash
go build -o isoflow ./cmd/isoflow
```

End-to-end from BAMs:
1) Create `samples.tsv` (TSV; header supported) with either:
   - `bam<TAB>condition` (sampleID derived from BAM filename), or
   - `sampleID<TAB>bam<TAB>condition`, or
   - `bam` (condition omitted; tool fills `NA` and warns)
2) Run:

```bash
./isoflow run \
  --samples samples.tsv \
  --outdir out \
  --ref-gtf gencode.gtf \
  --genome mm39.fa \
  --readlen 150 \
  --threads 20
```

Outputs for your own Part1/Part2 R scripts:
- `out/quant/` (use as `parentDir` for `importIsoformExpression()`)
- `out/merged_compared.annotated.gtf` (use as `isoformExonAnnoation`)
- `out/transcripts.fasta` (use as `isoformNtFasta`)
- `out/design.tsv` (design matrix)
- `out/part1_inputs.tsv` (small manifest of the above)

## Validate Existing Data (local `testdata/`)
This repo’s example data lives under `testdata/` (ignored by git). To sanity-check consistency:

```bash
./isoflow inspect \
  --merged testdata/intermediate/CopyOfmerged_clean.gtf \
  --compared testdata/intermediate/merged_compared.annotated.gtf \
  --parents testdata/quant/pct_20,testdata/quant/pct_2
```

## R Script (legacy/example)
`isoform_analysis.R` is kept as an example workflow and supports external parameters as `key=value` (or `--key=value`, or `--key value`). For example:

```bash
Rscript isoform_analysis.R data_dir=testdata design=design.tsv readlen=150
```

## Requirements
- Build from source: Go `1.22+`
- External tools for `isoflow run` (must be in `PATH`):
  - `stringtie` (assembly/merge/quant; this repo was validated with StringTie 3.x)
  - `gffcompare` (for annotating the merged transcriptome)
  - `gffread` (to extract transcript FASTA from GTF + genome FASTA)
- R workflow (optional): `Rscript` + required R packages (`IsoformSwitchAnalyzeR` + dependencies)

## Releases
GitHub Actions builds cross-platform binaries and publishes a release on every push to `main` and on manual trigger. Releases use a **UTC date tag** (e.g. `2026-03-13`), and multiple builds on the same day reuse the same tag/release.

## Upstream provenance (not tracked here)
This directory does **not** record the exact commands/versions used to generate:
- alignments (BAMs) and reference FASTA,
- per-sample StringTie runs,
- transcriptome merge (`stringtie --merge`) and reference comparison (`gffcompare`),
- transcript FASTA extraction (often via `gffread`),
- external prediction runs (PfamScan/HMMER, CPC2, IUPred2A, SignalP, DeepTMHMM).

If you want this to be fully reproducible, add a small “provenance” log (commands + versions + reference files/URLs) alongside the data.
