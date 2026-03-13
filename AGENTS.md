# Repository Guidelines

## Overview
This repository is a working directory for mouse RNA-seq isoform/alternative splicing analysis. The main workflow imports StringTie quantification outputs and runs `IsoformSwitchAnalyzeR` to detect isoform switches and summarize predicted functional consequences (ORFs, Pfam domains, disorder, signal peptide, transmembrane regions).

## Project Structure & Data Organization
- `isoform_analysis.R`: primary analysis script/pipeline.
- `testdata/`: all large inputs/outputs for this analysis.
  - `testdata/quant/`: per-sample StringTie quant outputs.
    - `testdata/quant/pct_20/`, `testdata/quant/pct_2/` (e.g., `testdata/quant/pct_20/SRR8397559_mouse/` containing `t_data.ctab`, `e_data.ctab`, `*_st.gtf`).
  - `testdata/intermediate/`: merged/annotated transcriptome inputs for IsoformSwitchAnalyzeR.
    - `testdata/intermediate/merged_compared.annotated.gtf`
    - `testdata/intermediate/transcripts.fasta`
  - `testdata/results/`: IsoformSwitchAnalyzeR outputs and plots/reports.
    - `testdata/results/pct_20_result/`, `testdata/results/pct_2_result/`
    - `testdata/results/X2pct_control_vs_X2pct_mct4ko/`
  - `testdata/resources/`: large external references/databases.
    - `testdata/resources/annotation/` (GENCODE, knownGene)
    - `testdata/resources/pfam/` (Pfam/HMMER inputs; uses symlinks when originals are root-owned)

## Run Commands (Local)
- `Rscript isoform_analysis.R`: runs the full workflow; set `ISOFLOW_DATA_DIR=testdata` (default) to control where inputs/outputs live (also accepts `STTABS_DATA_DIR` for backward compatibility).
- Recommended sanity checks:
  - `ls testdata/results/pct_20_result/ testdata/results/pct_2_result/` (expect FASTA outputs and `pfam_result.txt`, `iupred2a.result`, etc.)
  - `file testdata/results/火山图.png` (verifies generated/exported plots are valid images)

## Coding Style & Naming Conventions
- R style: 2-space indentation, `<-` assignment, `snake_case` object names.
- Keep generated outputs in `*_result/` directories; avoid scattering derived files at repo root.
- Prefer descriptive directory names for comparisons (e.g., `X2pct_control_vs_X2pct_mct4ko/`).

## Testing Guidelines
No automated tests are included. Validate changes by re-running `isoform_analysis.R` and confirming key outputs are regenerated and readable (PDF/PNG open correctly; result tables parse without errors).

## Version Control (If You Put This Under Git)
- This repo contains large binaries (e.g., `.gtf`, `.fasta`, `.RData`, Pfam databases). Add a `.gitignore` to avoid committing raw references and bulky intermediates.
- Commit messages: use concise, scoped summaries (e.g., `analysis: adjust IsoformSwitchAnalyzeR filters`, `data: update merged_compared.annotated.gtf`).
