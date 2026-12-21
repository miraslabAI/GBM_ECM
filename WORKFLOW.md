# Analysis workflow and dependencies

The numbered scripts retain the order and names of the executed analysis. Run them from a working clone with the required data staged. The shipped aggregate tables are available independently of execution.

| Analysis | Main scripts and dependencies |
|---|---|
| Array reconciliation and normalization | 01–09 and 50–51. Stage annotated CEL files and reconcile archived sample names before building RMA and limma objects. |
| Array probes and enrichment | 55, 66, 85–87. Uses the array outputs, sequence files, archived pathway definitions and the GENCODE v50 transcript FASTA. |
| Nuclear cellular analysis | 49, 52–53, 56, 67, 76–77 and 80. The stratified matrices from 49 are the input to several downstream sensitivity analyses. |
| External cellular analysis | 61, 75, 78, 94–95 and 98. Uses the locally staged GSE182109 counts and author metadata. Run both modes of 94 for separate cohort figures. |
| Spatial and benchmark comparisons | 38, 41–46, 54, 63, 68, 79, 81–84, 96 and 99. The current common-donor benchmark uses the completed 96 outputs and should be regenerated after them. |
| Bulk reference and deconvolution | 14, 24–25, 57, 64, 69, 88–89, both run-97 files and 100. Prepare the BayesPrism mixtures with the Python run-97 script before invoking the R counterpart. |
| Survival and external discrimination | 18–19, 58–60, 62, 65 and 90–93. Run 58 on the output of the bulk matrix and clinical merge before building the later focused tables. |
| Supplementary context | 28 reproduces the unadjusted PRISM screen. Run 70 for the network sensitivity. Script 72 builds main figures from a fully staged workspace. |

Run 74 summarizes several completed analyses and expects their intermediate outputs to exist. The frozen membership table is shipped and should be retained when rerunning sensitivities.

## R setup

R 4.5.1 was used in the analysis. Install the CRAN packages `data.table`, `ggplot2`, `glmnet`, `igraph`, `lme4`, `survival`, `snowfall` and `NMF` as required by the selected scripts. Install `affy`, `Biobase`, `AnnotationDbi`, `hgu133plus2.db`, `hgu133plus2cdf`, `edgeR`, `fgsea`, `limma`, `scran` and `BiocParallel` through Bioconductor for the corresponding R release.

Install [BayesPrism 2.2.3 at commit 19052052a6f30833b27e2148294459b0ba2f923e](https://github.com/Danko-Lab/BayesPrism/tree/19052052a6f30833b27e2148294459b0ba2f923e/BayesPrism) using the upstream package instructions. The focused run used its initial posterior, 480 feature-disjoint markers, 1,000 Gibbs iterations and a fixed 100,000-unit working library per sample. The single-core route was the production configuration.

```bash
python analysis/scripts/97_focused_bayesprism_inputs.py
Rscript analysis/scripts/97_focused_bayesprism.R --cores=1
Rscript analysis/scripts/100_focused_bayesprism_reference_sensitivity.R
```

By default, the R scripts use the current working directory for `GBM_ECM_ROOT`. Python scripts resolve the checkout root relative to their file. Separately prepared Xena, GENCODE and STRING inputs can be staged via `GBM_ECM_EXTERNAL_ROOT`. For path and filename conventions, see [Data sources and staging](DATA_SOURCES.md).
