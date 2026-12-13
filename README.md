# CCS surface microbiome analysis

## Repository overview

This code-only repository reproduces the numerical analyses for the revised study of surface microbial communities in the Cosmonaut and Cooperation Seas (CCS) and Southern Ocean reference regions.

## Software requirements

Use R 4.3.1 with the package versions in [R_packages.txt](R_packages.txt), which distinguishes original session records from local verification versions. Use Python 3.10.10 for functional clustering and KEGG module analysis, and Python 3.11.18 for the climate projections. Install [requirements.txt](requirements.txt) in each Python environment. iCAMP uses eight local R workers and a memory setting of 16 GB.

## Input data

[Input files and provenance](data/README.md) documents the counts, sample metadata, CoverM abundances, phylogeny, annotations and station-level climate inputs. Prepare the original input files at the documented relative paths before running the scripts. The input guide identifies the upstream study materials and the required table formats.

## Analysis scripts

| Module | Script | Calculation |
| --- | --- | --- |
| 01 Alpha diversity | `01_alpha_diversity.R` | Coverage-standardized Hill numbers, fixed-depth rarefaction sensitivity, regional tests and effect sizes. |
| 02 NMDS and composition | `02_nmds_permanova.R` | Bray–Curtis NMDS, global and pairwise regional tests, study-of-origin comparisons and Aitchison sensitivity. |
| 03 Niche analysis | `03_niche_analysis.R` | Levins’ niche breadth, fixed-margin null models, balanced resampling, regional tests and environmental associations. |
| 04 Indicator MAGs | `04_indicator_MAGs.R` | Indicator values, permutation tests, abundance and coverage sensitivities, and balanced selection stability. |
| 05 Functional analysis | `05_functional_markers.R` and `05_functional_profiles.py` | DRAM marker matching and abundance weighting, KO-based functional clustering, and KEGG module completeness and complete-carrier potential. |
| 06 Climate projections | `06_climate_projections.py` | Observed-baseline-anchored SSP5-8.5 scenarios, validation, environmental domain checks, functional projections and uncertainty. |
| 07 iCAMP | `07_iCAMP.R` | Phylogenetic binning and null models for 99% ANI bacterial MAGs across seven CCS samples, with separate bMNTD and bMPD profiles and within-CCS distance tests. |

## Analysis definitions

The composition analysis uses the five-region global PERMANOVA and pairwise regional comparisons reported in Supplementary Table S1, including CCS versus each of the four reference regions.

For niche breadth, observed and fixed-margin randomized count matrices are normalized within each feature across samples before calculating Levins’ B. Features present in at least two samples are classified as generalists above the 97.5th null percentile and specialists below the 2.5th percentile. The script computes BH-adjusted empirical P values and balanced-resampling stability for downstream selection.

## Execution order and commands

Run from the repository root. `python3.10` and `python3.11` refer to the interpreters in the two prepared Python environments. The modules can run independently once their inputs are in place.

```sh
Rscript --vanilla scripts/01_alpha_diversity.R
Rscript --vanilla scripts/02_nmds_permanova.R
Rscript --vanilla scripts/03_niche_analysis.R
Rscript --vanilla scripts/04_indicator_MAGs.R
Rscript --vanilla scripts/05_functional_markers.R
python3.10 scripts/05_functional_profiles.py
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3.11 scripts/06_climate_projections.py
Rscript --vanilla scripts/07_iCAMP.R
```

## Outputs generated at runtime

Scripts create their output directories under `results/`.

| Module | Location | Primary outputs |
| --- | --- | --- |
| 01 | `results/alpha_diversity/` | Per-sample indices, regional summaries, Kruskal–Wallis and Dunn statistics, and effect sizes. |
| 02 | `results/nmds_permanova/` | Bray–Curtis distances, NMDS coordinates and stress, PERMANOVA, PERMDISP and Aitchison sensitivity. |
| 03 | `results/niche_analysis/` | Niche classifications, stability, regional abundance comparisons and environmental models. |
| 04 | `results/indicator_MAGs/` | Candidate-level indicator and sensitivity results and the 102 retained indicator MAGs. |
| 05 | `results/functional/` | Marker matrices, occurrence and weighting, clustering and bootstrap summaries, and KEGG module calls and complete-carrier potentials. |
| 06 | `results/climate/` | Projected compositions, blocked validation, applicability, community and functional changes, and bootstrap, null and sensitivity summaries. |
| 07 | `results/iCAMP/recomputed/` | Recomputed iCAMP objects, MAG bin assignments, process contributions and QAP statistics. |
