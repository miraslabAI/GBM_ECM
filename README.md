# ECM-12 in glioblastoma

This repository accompanies *Pericyte enrichment of an extracellular matrix-associated transcriptional panel in glioblastoma: a multicohort cellular and spatial analysis* by Mahdieh Momayes, Amirali Hariri, Ilnaz Rahimmanesh, Hajar Sirous and Mina Mirian.

The study tests a fixed 12-gene panel in same-site vascular–malignant comparisons, an external single-cell cohort, spatial expression data, bulk composition models and survival benchmarks. The strongest reproducible result concerns pericyte enrichment in the paired cellular comparisons. Spatial results vary across datasets and the external survival benchmarks did not establish incremental discrimination.

## What is included

- `analysis/scripts/` contains the analysis and figure-generation code used across the current revision, with local workstation paths adapted for a repository checkout.
- `results/major_revision/` contains aggregate results organized by analysis layer. These tables can be inspected with standard TSV readers. The complete manuscript and reviewer-facing supplement are supplied separately with the journal submission.
- `results/reanalysis/phase0_definition_lock/` records the fixed gene panel. The relevant comparator gene-set files are included with their analysis paths.
- [Data sources and staging](DATA_SOURCES.md) identifies source accessions, required files and local layout.
- [Workflow](WORKFLOW.md) indexes the scripts and explains how to replay the analysis.

Raw expression counts, cell or patient-level tables, local study exports and fitted checkpoints are excluded. Scripts that depend on those inputs require a separately staged analysis workspace. The public checkout supports immediate inspection and validation of the bundled summary results.

## Quick check

From the repository root, run:

```bash
python verify_release.py
```

This checks the frozen gene order, the final BayesPrism sample counts, the comparator roster, the external gene-based matched tests and the survivor-performance table structure using the included aggregate outputs. It requires Python only. It does not rerun the analysis.

## Analysis environment

Python 3.10 and R 4.5.1 were used for the focused analysis. Python package versions are listed in `requirements.txt`. R requirements and the BayesPrism revision are documented in [Workflow](WORKFLOW.md). Run R scripts from the checkout root or set `GBM_ECM_ROOT` to the analysis workspace. Set `GBM_ECM_EXTERNAL_ROOT` to the directory holding separately prepared inputs if they are staged outside the workspace.

## Citation and licensing

Use [CITATION.cff](CITATION.cff) for the software citation. Project code follows the included MIT license. Data resources and gene sets remain subject to their source terms.
