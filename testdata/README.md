# Test Data Layout

This folder stores all large inputs/outputs for the StringTie → IsoformSwitchAnalyzeR workflow.

## Folders
- `quant/`: per-sample StringTie quantification outputs (Ballgown-style `*.ctab` plus `*_st.gtf`).
  - Example: `quant/pct_20/SRR8397559_mouse/t_data.ctab`
- `intermediate/`: merged/annotated transcriptome artifacts consumed by IsoformSwitchAnalyzeR.
  - `intermediate/CopyOfmerged_clean.gtf`
  - `intermediate/merged_compared.annotated.gtf`
  - `intermediate/transcripts.fasta`
- `results/`: downstream analysis outputs (IsoformSwitchAnalyzeR outputs, plots, PDFs, exported figures).
  - Example: `results/pct_20_result/pfam_result.txt`
- `resources/`: external reference files/databases (GENCODE/knownGene, Pfam/HMMER inputs).

## Notes on permissions/symlinks
Some large vendor/tool assets in this workspace are owned by `root` (e.g., `pfam/`, `pfam.zip`, `pfamdata/`, `testdata/.RData`) and cannot be moved reliably on this filesystem.
To keep a consistent layout, `resources/pfam/` contains symlinks pointing back to those originals.

