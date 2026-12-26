# Single-cell immune landscape in anti-PD-1 response (melanoma, GSE120575)

**Question:** Do CD8 T-cell states and macrophage-to-T-cell signalling differ between responders and non-responders to anti-PD-1 therapy when comparisons are made at the patient level?

![Baseline CD8 T-cell state proportions by response (one dot = one patient)](figures/FIG_key_cd8_states.png)

*Baseline (pre-treatment) CD8 T-cell state proportions. Responders (n = 4) show more TCF7+ memory-like and effector memory-like cells and fewer CXCL13+ exhausted cells than non-responders (n = 8). No difference is significant after multiple-testing correction (see Results).*

This is a **reanalysis of public data** (a reproduction and methods exercise), not a new clinical finding. All results are exploratory.

## Data

| Item | Source |
|---|---|
| scRNA-seq (Smart-seq2, TPM) | GEO [GSE120575](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120575), Sade-Feldman et al., Cell 2018 |
| Independent bulk RNA-seq validation | GEO [GSE78220](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78220), Hugo et al., Cell 2016 |

No data are stored in this repository. See `data/README.md` for the exact files to download.

After filtering to anti-PD-1 monotherapy: 11,653 cells, 41 samples, 26 patients. Metadata recorded per cell: sample, patient, timepoint (Pre/Post), response, therapy. Patient was used as the batch variable for Harmony.

## Methods (one line per step)

| Step | Script | What was done |
|---|---|---|
| Load | `01_load_data.R` | Read the TPM matrix in chunks into a sparse matrix; parse metadata |
| Filter | `02_filter.R` | Keep anti-PD-1 only (removes combination and anti-CTLA-4 cells) |
| QC | `03_qc.R`, `04_apply_qc.R` | Genes per cell 1,000 to 7,000; mitochondrial fraction up to 30%; 300 of 11,653 cells removed (2.6%) |
| Clustering | `05_cluster.R` | 2,000 variable genes, PCA, Harmony by patient, UMAP, Leiden at resolutions 0.4 (13 clusters) and 1.0 (16 clusters) |
| Annotation | `06_annotate.R`, `07_labels.R` | Canonical markers, checked with SingleR (Monaco immune reference) |
| CD8 states | `08_cd8.R`, `09_states.R` | Re-clustered 4,156 CD8 T cells (11 subclusters); gene-set scores for exhaustion, cytotoxicity, memory, interferon; marker genes per subcluster |
| Composition | `10_compare.R` | One proportion per sample; Wilcoxon test per state, Pre and Post separately; Benjamini-Hochberg correction |
| CellChat | `11_cellchat.R`, `12_cellchat_diff.R`, `13_cellchat_bubble.R` | Baseline samples only; responders and non-responders run separately and compared |
| Robustness | `15_robustness.R` | One baseline sample per patient; exact permutation tests on sample-level scores |
| Checks | `14_check_macrophages.R` | Patient contribution to the responder macrophage group |
| Figures | `16_umap_lineage.R`, `17_final_figures.R` | Report figures |
| Validation | `18_inspect_validation.R`, `19_validation_hugo.R` | CD8-state signatures scored in an independent bulk cohort |

## Results

**Baseline CD8 composition (patient level, 4 responders vs 8 non-responders).** Responders had higher effector memory-like cells (median 0.20 vs 0.11, raw p = 0.048) and non-responders had more CXCL13+ exhausted cells (0.16 vs 0.06, raw p = 0.11). No state was significant after correction (adjusted p about 0.4). Treat these as trends.

**Robustness (one sample per patient, exact permutation tests).** Baseline samples already came from one biopsy per patient. The same directions held: TCF7+ memory-like higher in responders (uncorrected p = 0.048), CXCL13+ exhausted lower (0.087). Cytotoxicity-gene scores were higher in non-responders (uncorrected p = 0.004), which may reflect activated or dysfunctional effector cells and not better tumour control.

**Post-treatment samples.** Cytotoxic and interferon-responsive states were higher in non-responders (adjusted p 0.013 to 0.019), but Post samples include repeated patients, differing timings, and zeros in responders, so no causal reading is made.

**Cell-cell communication (CellChat, baseline).** Overall networks were similar (869 vs 948 inferred interactions; summed strength 35.99 vs 34.67). Macrophage-to-CD8 MHC-I signalling appeared higher in responders, **but 14 of the 17 responder macrophages came from one patient (P29)**, so this is hypothesis-generating only.

**Independent validation (GSE78220, 14 responders vs 12 non-responders at baseline).** Signatures derived from the single-cell CD8 states pointed the same way (exhausted AUC 0.34, p = 0.17; memory AUC 0.66, p = 0.19). A memory-minus-exhausted score was nominally higher in responders (AUC 0.74, uncorrected p = 0.042). T-cell content did not differ between groups. Nothing survived multiple-testing correction, so validation is directional, not confirmatory.

## Limitations

- Only 4 baseline responder samples; the study is underpowered and every result is exploratory.
- Cell states and ligand-receptor interactions are **inferred from mRNA**. Protein levels, spatial proximity and function were not measured.
- Data are Smart-seq2 TPM (log-transformed), not raw counts. CellChat was designed for counts.
- Doublets were not removed with a dedicated tool (scDblFinder); this is expected to matter less for plate-based data.
- The responder macrophage network is dominated by one patient (P29).
- Cluster 5 (heat-shock genes) is probably a tissue-handling artefact; cluster 8 and 11 markers include pseudogenes and stromal genes, so those labels are weak.
- Cluster 10 of the major lineages is left as "Unresolved T".
- Some Post samples come from the same patients, and multiple tests were run, so nominal p-values are not corrected for all analyses.
- In the validation cohort, some patients had prior MAPK-inhibitor therapy, and bulk data mix all cell types.
- Signature genes in the validation memory score include ribosomal genes; a sensitivity analysis without them was not run.

## Reproducibility

```bash
git clone https://github.com/noman-ashraf-dev/pd1-melanoma-scrna-immune-landscape.git
cd pd1-melanoma-scrna-immune-landscape
```

1. Download the data listed in `data/README.md` into `data/`.
2. Open R (4.6 or later) in the repository root and install the packages listed in `environment/environment.txt`.
3. Run the scripts in `src/` in numeric order from the repository root. Intermediate `.rds` files and tables are written to the root and are not tracked; copies of final tables are in `results/`. Figures are written to `figures/`.
4. Script `01_load_data.R` needs the two GSE120575 files; edit the file names at the top if yours differ.

Runtime on an 8 GB laptop: about 1 to 2 hours in total (CellChat is the slowest step).

## Repository layout

```
src/          analysis scripts (numbered)
figures/      figures used in the report
results/      final tables (CSV)
report/       4-page report
environment/  R session information
data/         download instructions only
```

## Citation and licence

Sade-Feldman M et al. Defining T cell states associated with response to checkpoint immunotherapy in melanoma. Cell 2018. Hugo W et al. Genomic and transcriptomic features of response to anti-PD-1 therapy in metastatic melanoma. Cell 2016. Code is released under the MIT licence.