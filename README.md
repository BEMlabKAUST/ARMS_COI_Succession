# ARMS COI Succession

Code to reproduce the ecological analyses and figures in:

Rosado, J.G.D., Cúrdia, J., Daraghmeh, N., Justo, M.S., Gil Ramos, G., Aylagas, E., Cadiz, R., Langner, U., Cardoso, P.M., Teixeira, M.A.L., Syomin, V., Kolbasova, G.D., Benzoni, F., Berumen, M. & Carvalho, S. *Ecological succession dominates reef cryptobiome restructuring while habitat context adds local structure in the Red Sea*. Molecular Ecology (in revision, MS 1765743).

Autonomous Reef Monitoring Structures (ARMS) were deployed across three reef habitats (TURF, RUBBLE and CORAL) on a central Red Sea reef and retrieved after 7 months (pioneer stage) and 24 months (late-successional stage). Communities were characterised by COI metabarcoding in three ARMS fractions (106-500 µm, 500-2000 µm and sessile).

The analyses start from the final phyloseq object (MOTU table, taxonomy and sample metadata for the 71 ARMS fraction samples). The upstream bioinformatic processing is described in the Methods of the paper.

## Contents

| File | Description |
|---|---|
| `output/ps_arms_final_noTCLD.rds` | Final phyloseq object: 14,616 MOTUs, taxonomy and metadata for the 71 samples (one low-depth sessile sample is excluded in Script 3) |
| `data/benthic_composition/` | CPCe benthic cover files for the three habitats (Script 2) |
| `img/` | Habitat and taxon icons used in the figures |

## Scripts and run order

Run all scripts from the repository root. Scripts 00 and 01 are sourced by the others.

| Script | What it does |
|---|---|
| `00_setup_paths_packages_FINAL.R` | Packages and output folders |
| `01_Common_ARMS_Ecology_FINAL.R` | Shared labels, colours and plot theme |
| `2_Benthic_Composition_FINAL.R` | Benthic cover, nMDS, PERMANOVA and dispersion among habitats (Tables S1 and S2, Figure S1) |
| `3_Rarefaction_FINAL.R` | Rarefaction curves and rarefied objects per fraction (Figure S2) |
| `4_Biodiversity_Ecological_Succession_FINAL.R` | PCoA, PERMANOVA, multivariate dispersion and MOTU richness tests (Figures 2 and 3, Tables S3, S4 and S7) |
| `5_beta_diversity_JC_20260427_FINAL.R` | Beta-diversity partitioning, LCBD, taxonomic composition, shared and habitat-exclusive MOTUs and indicator species (Figures 4 to 7, Figures S3 and S4) |
| `7_JR_ARMS_7mo24m_null_models.R` | Raup-Crick null models and habitat-centroid comparisons (Tables S5 and S6) |
| `8_format_null_models_table.R` | Formats the null-model and centroid tables |

Run order: `3`, `4`, `5`, `7`, `8`. Script `2` can be run at any time. Run scripts 3 to 8 one after another in the same R session: each script uses the objects created by the previous ones.

## Software

R 4.5.2 with vegan 2.7-3, phyloseq 1.52.0, permute 0.9-10, adespatial 0.3-29, betapart 1.6.1, indicspecies 1.8.0, ade4 1.7-24, eulerr 7.1.0, ggtern 4.0.0, microshades 1.13, ggplot2 4.0.3 and tidyverse 2.0.0. Random seeds are set in the scripts where permutations or simulations are used.

## Contact

Joao Gabriel Duarte Rosado (joaogabriel.duarterosado@kaust.edu.sa)
Biological and Environmental Science and Engineering Division (BESE), King Abdullah University of Science and Technology (KAUST)
