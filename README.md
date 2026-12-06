# Interpretable Replication Analysis (IRA) of lung cancer GWAS

Code to reproduce the simulations and real-data analyses for the IRA manuscript, which applies
`csmGmm` to replication analysis across ILCCO, UK Biobank (UKB), and the Million Veteran Program (MVP)
for overall lung cancer, adenocarcinoma (LUAD), and squamous cell carcinoma (LUSC).

> **Citation:** _TODO: add manuscript citation / DOI._

## Repository layout

```
.
├── config.R          # local paths for UKB individual-level data (PRS, SuSiE)
├── SupportingCode/   # helper functions; every script sources all *.R files here
├── Data/             # GWAS summary statistics (not included; see Data availability)
├── simulation/       # simulation studies
├── real_data/        # real-data analyses, numbered in run order
├── prs/              # polygenic risk score evaluation in UKB
└── finemapping/      # SuSiE-RSS fine-mapping at chr15q25
```

All scripts use [`here`](https://here.r-lib.org/) and must be run **from the repository root**.
Results are written to `output/` and tables to `Fig_Tab/` (both git-ignored).
LSF job scripts (`*.lsf`) are provided for array jobs; submit from the repository root, e.g.
`mkdir -p errDir && bsub < simulation/sim_two_cohort.lsf`.

Naming: `two_cohort` = ILCCO + MVP (or other cohort pairs, indexed by `aID`); `three_cohort` = ILCCO + UKB + MVP.
Subtypes: `overall` = overall lung cancer, `luad` = adenocarcinoma, `lusc` = squamous cell carcinoma.

## Workflow

### Simulations (`simulation/`)
| Script | Purpose |
|---|---|
| `sim_two_cohort.R` (+ `.lsf`) | Two-cohort simulation: threshold methods, IRA, meta-analysis, meta-analysis + BH, repfdr (1,500-job array) |
| `sim_three_cohort.R` (+ `.lsf`) | Three-cohort simulation |

### Real data (`real_data/`)
Input: `Data/lc_{overall,adeno,scc}_three.txt`. Run in numeric order.
| Step | Scripts | Purpose |
|---|---|---|
| 01 | `01_ira_{two,three}_cohort_{overall,luad,lusc}.R` | IRA (csmGmm) replication analysis |
| 02 | `02_kernel_repfdr_{two,three}_cohort_{overall,luad,lusc}.R` | Kernel and repfdr comparator methods |
| 03 | `03_incongruous_*.R` | Incongruous rankings between z-score and lfdr (needs 01, 02) |
| 04 | `04_incongruous_examples_{two,three}_cohort.R` | Tables of extreme incongruous examples (needs 02) |
| 05 | `05_summary_{two,three}_cohort.R` | Summary tables of significant SNPs by method (needs 01) |

### Polygenic risk scores (`prs/`)
Requires UKB individual-level genotypes and [PRSice-2](https://choishingwan.github.io/PRSice/).
Set paths in `config.R`, and export `PGS_DIR` and `PRSICE_DIR` for the shell scripts.
| Script | Purpose |
|---|---|
| `prs_two_cohort.R` → `run_prsice_two_cohort.sh` | Two-cohort PRS (GWAS-significant vs meta-analysis vs IRA SNP sets): build SNP sets and PLINK files, run PRSice per chromosome, then evaluate AUC / decile ORs |
| `prs_three_cohort.R` → `run_prsice_three_cohort.sh` | Three-cohort PRS. Run with `STAGE <- "A"`, then the PRSice script, then `STAGE <- "C"` |

### Fine-mapping (`finemapping/`)
| Script | Purpose |
|---|---|
| `01_susie_chr15q25.R` (+ `.lsf`) | SuSiE-RSS at chr15q25 (CHRNA3/CHRNA5/CHRNB4) on meta-analysis and per-cohort z-scores, UKB LD reference |
| `02_susie_ira_overlap.R` | Compares SuSiE credible sets with the IRA-retained variants (coverage, top-PIP retention, PIP efficiency, missed variants) |

## Requirements
R ≥ 4.4. Packages: `csmGmm`, `repfdr`, `locfdr`, `ks`, `susieR`, `SeqArray`, `pROC`, `manhattan`,
`data.table`, `dplyr`, `tidyr`, `purrr`, `magrittr`, `ggplot2`, `cowplot`, `ggpubr`, `patchwork`,
`gridExtra`, `wesanderson`, `scales`, `forcats`, `stringr`, `broom`, `xtable`,
`mvtnorm`, `bindata`, `MASS`, `here`.

## Data availability
Summary statistics and genotypes are not distributed with this repository.
- **ILCCO**: _TODO: access link / dbGaP accession_
- **MVP**: _TODO: dbGaP accession_
- **UK Biobank**: available to approved researchers via <https://www.ukbiobank.ac.uk/> (Application _TODO_)

## License
_TODO_
