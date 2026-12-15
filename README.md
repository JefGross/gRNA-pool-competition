# gRNA pool competition analysis

This repository contains the counting, statistical analysis and volcano plot code for the T0 and second serial propagation (P2) comparison in *S. cerevisiae*. It is organized for rerunning the final analysis and includes the 35-guide library, sample-to-barcode map, reference sequence and per-sample count tables for reproducing the downstream analysis.

## Files

| File | Purpose |
| --- | --- |
| `count_samples.py` | Combines the two barcode directories for each sample and calls the spacer counting code. |
| `count_grnas_hybrid.py` | Searches FASTQ reads for library spacers and records assignments and QC. |
| `calculate_log2fc_fdr.py` | Produces count/CPM summaries and calculates P2 log2FC, p-values and BH-adjusted FDR. |
| `statistics_bh.py` | Implements the two-sided one-sample t-test and Benjamini–Hochberg adjustment. |
| `export_volcano_corel.py` | Exports the four P2 volcano panels as editable SVGs and a PDF. |
| `grna_library.tsv` | The 35 retained gRNAs, including four non-targeting controls. |
| `sample_metadata.tsv` | Sample names and paired barcode directories for T0 and P2. |
| `SNR52_N20_gRNA_scaffold.fasta` | Reference used to assess flanking sequence support. |
| `example_counts/` | Final per-sample count tables for T0 and P2. |

## Environment

Use Python 3.10 or later. Counting and statistics use the Python standard library. Plot export requires ReportLab.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

On Windows PowerShell, activate with `.venv\Scripts\Activate.ps1`.

## Reproduce the downstream tables and plots

Run from the repository root. Use new output directories to keep existing results intact.

```bash
python calculate_log2fc_fdr.py --counts-dir example_counts --output-dir results/tables
python export_volcano_corel.py --data-dir results/tables --output-dir results/volcano
```

The tables are TSV files. Volcano output includes individual SVG panels, a ZIP of those panels and a PDF.

## Count from FASTQ

Place demultiplexed `*.fastq.gz` files in directories named `barcode01`, `barcode02`, etc. The sample map specifies which two directories are combined for each sample. Run the following commands with the actual path to the FASTQ directory.

```bash
python count_samples.py --reads-dir /path/to/fastq_pass --output-dir results/counting
python calculate_log2fc_fdr.py --counts-dir results/counting/counts --output-dir results/tables
python export_volcano_corel.py --data-dir results/tables --output-dir results/volcano
```

The counting output includes per-read assignment files, per-sample counts and QC. FASTQ data are not included in this repository.

## Analysis rules

- RET1 and HO::GFP are excluded from the supplied library. The four neutral controls are SS9 and GFP-2, GFP-3 and GFP-4.
- Spacer matching searches both orientations. Exact matches have priority, followed by edit distances 1 and 2, allowing substitutions, insertions and deletions. A read is counted once when its best-distance hits identify a single guide. Ties between guides are excluded.
- SNR52 and scaffold flanks are recorded for QC. They are not required for assignment. The reference is not used as a minimap2 alignment target in this workflow.
- CPM is the count divided by the sum of assigned reads for the retained guides in that sample, multiplied by 1,000,000. The three T0 PCRs are technical measurements of the same pool. Their per-guide mean CPM is the common baseline.
- Each P2 replicate log2FC is `log2((P2_CPM + 1) / (mean_T0_CPM + 1))`. The condition effect is the arithmetic mean of the three replicate log2FCs.
- A two-sided one-sample t-test compares the three log2FCs with zero. BH adjustment is performed separately per condition across the retained guides. Zero-variance tests have missing p-values and FDR, with p=1 used internally in the BH family. With three replicates and a shared estimated T0 baseline, these tests are exploratory and do not propagate T0 uncertainty.
- Volcano plots use mean log2FC on X and `-log10(FDR_BH)` on Y. Red and green indicate FDR ≤ 0.05 and log2FC > 1 or < -1, respectively. Other points are gray. Non-estimable tests are displayed in a separate strip. Values outside the displayed ranges are marked with triangles.

The supplied count tables are the retained-guide results from the final reanalysis. The P2-only drivers and portable plot export were organized for this release. Recounting from FASTQ with the retained library may differ from filtering counts produced with a larger library when assignments compete.
