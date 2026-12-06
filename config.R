# ------------------------------------------------------------------
# Local paths for analyses that use individual-level UK Biobank data
# (PRS and SuSiE fine-mapping). Edit these for your system.
# All other scripts only need the repository layout (Data/, output/).
# ------------------------------------------------------------------

# UKB imputed genotypes in GDS format; %s is replaced by the chromosome
UKB_GDS_TEMPLATE      <- "/path/to/UK_Biobank/ukb_imp_chr%s_v3_qc.gds"

# One-column file of white British UKB participant IDs
UKB_WHITE_BRITISH_IDS <- "/path/to/ukb_white_british_ids.txt"

# Working directory for PRS intermediate files (PLINK files, PRSice output, figures)
PGS_DIR               <- here::here("PGS")
