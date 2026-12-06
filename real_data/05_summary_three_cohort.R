# Make Three-way Replication Analysis Results
#
# Three-way studies:
#   ILCCO, UKB, MVP



# ============================================================
# Setup
# ============================================================

here::i_am("real_data/05_summary_three_cohort.R")

library(dplyr)
library(magrittr)
library(data.table)
library(here)
library(purrr)
library(tidyr)

# ============================================================
# Source supporting code
# ============================================================

codePath <- here::here("SupportingCode")
toBeSourced <- list.files(codePath, "\\.R$")
purrr::map(paste0(codePath, "/", toBeSourced), source)

# ============================================================
# Directories
# ============================================================

outputDir <- here::here("output")
outputDir_Tab <- here::here("Fig_Tab")
dataDir <- here::here("Data")

dir.create(outputDir_Tab, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# Helper functions
# ============================================================

calc_neff <- function(n_case, n_ctrl) {
  4 / (1 / n_case + 1 / n_ctrl)
}

make_neff_three <- function(analysis = c("overall", "LUAD", "LUSC")) {
  
  analysis <- match.arg(analysis)
  
  if (analysis == "overall") {
    N_ILCCO <- calc_neff(29266, 56450)
    N_MVP   <- calc_neff(10398, 62708)
    N_UKB   <- calc_neff(2404, 330018)
  }
  
  if (analysis == "LUAD") {
    N_ILCCO <- calc_neff(11273, 56450)
    N_MVP   <- calc_neff(2019, 62708)
    N_UKB   <- calc_neff(862, 330018)
  }
  
  if (analysis == "LUSC") {
    N_ILCCO <- calc_neff(7426, 56450)
    N_MVP   <- calc_neff(1475, 62708)
    N_UKB   <- calc_neff(489, 330018)
  }
  
  list(
    ILCCO = N_ILCCO,
    MVP   = N_MVP,
    UKB   = N_UKB
  )
}

run_meta_three <- function(
    three_Z,
    analysis = c("overall", "LUAD", "LUSC"),
    p_cutoff = 5e-8
) {
  
  analysis <- match.arg(analysis)
  neff <- make_neff_three(analysis)
  
  w_ILCCO <- sqrt(neff$ILCCO)
  w_UKB   <- sqrt(neff$UKB)
  w_MVP   <- sqrt(neff$MVP)
  
  out <- three_Z %>%
    transmute(
      chrpos = chrpos,
      RS = if ("RS" %in% colnames(three_Z)) RS else NA_character_,
      zILCCO = zILCCO,
      zUKB   = zUKB,
      zMVP   = zMVP
    ) %>%
    filter(
      !is.na(zILCCO),
      !is.na(zUKB),
      !is.na(zMVP)
    ) %>%
    mutate(
      Z_meta = (
        zILCCO * w_ILCCO +
          zUKB * w_UKB +
          zMVP * w_MVP
      ) / sqrt(w_ILCCO^2 + w_UKB^2 + w_MVP^2),
      P_meta = 2 * pnorm(abs(Z_meta), lower.tail = FALSE)
    )
  
  out_sig <- out %>%
    filter(P_meta < p_cutoff)
  
  list(
    all = out,
    sig = out_sig
  )
}

make_replication_result <- function(
    three_Z,
    lfdr_file,
    fdrLimitNew = 0.1
) {
  
  tempNew <- fread(
    file.path(outputDir, lfdr_file),
    header = TRUE,
    data.table = FALSE
  )
  
  tempDat <- three_Z %>%
    dplyr::select(chrpos, RS, zILCCO, zUKB, zMVP) %>%
    mutate(origIdx = row_number()) %>%
    mutate(newLfdr = tempNew$x) %>%
    arrange(newLfdr) %>%
    mutate(
      cumNew = cummean(newLfdr),
      rejNew = ifelse(cumNew < fdrLimitNew, 1, 0)
    ) %>%
    arrange(origIdx)
  
  rejectDat <- tempDat %>%
    filter(rejNew == 1)
  
  list(
    tempDat = tempDat,
    rejectDat = rejectDat
  )
}

run_one_threeway_table <- function(
    gwas_file,
    lfdr_file,
    analysis = c("overall", "LUAD", "LUSC"),
    subtype,
    p_cutoff_meta = 5e-8,
    fdrLimitNew = 0.1
) {
  
  analysis <- match.arg(analysis)
  
  three_Z <- fread(file.path(dataDir, gwas_file))
  
  rep_res <- make_replication_result(
    three_Z = three_Z,
    lfdr_file = lfdr_file,
    fdrLimitNew = fdrLimitNew
  )
  
  meta_res <- run_meta_three(
    three_Z = three_Z,
    analysis = analysis,
    p_cutoff = p_cutoff_meta
  )
  
  merged_tab <- rep_res$tempDat %>%
    left_join(
      meta_res$all %>%
        select(chrpos, RS, P_meta),
      by = c("chrpos", "RS")
    ) %>%
    mutate(
      meta = ifelse(!is.na(P_meta) & P_meta < p_cutoff_meta, 1, 0),
      replication = ifelse(rejNew == 1, 1, 0),
      cat = case_when(
        meta == 1 & replication == 1 ~ "Both",
        meta == 1 & replication == 0 ~ "Meta-analysis",
        meta == 0 & replication == 1 ~ "Replication Analysis",
        TRUE ~ "Neither"
      )
    )
  
  sig_tab <- merged_tab %>%
    filter(meta == 1 | replication == 1) %>%
    mutate(
      cancer = "Lung cancer",
      subtype = subtype
    ) %>%
    select(
      cancer,
      subtype,
      chrpos,
      RS,
      cat,
      zILCCO,
      zUKB,
      zMVP,
      P_meta,
      newLfdr,
      cumNew,
      meta,
      replication
    ) %>%
    arrange(subtype, cat, P_meta, newLfdr)
  
  cat("\n==============================\n")
  cat("Cancer: Lung cancer\n")
  cat("Subtype:", subtype, "\n")
  cat("Meta-analysis significant SNPs:", sum(sig_tab$meta == 1, na.rm = TRUE), "\n")
  cat("Replication discoveries:", sum(sig_tab$replication == 1, na.rm = TRUE), "\n")
  cat("Both discoveries:", sum(sig_tab$meta == 1 & sig_tab$replication == 1, na.rm = TRUE), "\n")
  cat("Meta-analysis only:", sum(sig_tab$meta == 1 & sig_tab$replication == 0, na.rm = TRUE), "\n")
  cat("Replication only:", sum(sig_tab$meta == 0 & sig_tab$replication == 1, na.rm = TRUE), "\n")
  cat("==============================\n")
  
  return(sig_tab)
}

# ============================================================
# Run table-only analyses
# ============================================================

fdrLimitNew <- 0.1
p_cutoff_meta <- 5e-8

tab_overall <- run_one_threeway_table(
  gwas_file = "lc_overall_three.txt",
  lfdr_file = "three_rep_data_aID1_newlfdr.txt",
  analysis = "overall",
  subtype = "Overall",
  p_cutoff_meta = p_cutoff_meta,
  fdrLimitNew = fdrLimitNew
)

tab_luad <- run_one_threeway_table(
  gwas_file = "lc_adeno_three.txt",
  lfdr_file = "rep_three_adeno_aID1_newlfdr.txt",
  analysis = "LUAD",
  subtype = "LUAD",
  p_cutoff_meta = p_cutoff_meta,
  fdrLimitNew = fdrLimitNew
)

tab_lusc <- run_one_threeway_table(
  gwas_file = "lc_scc_three.txt",
  lfdr_file = "rep_three_scc_aID1_newlfdr.txt",
  analysis = "LUSC",
  subtype = "LUSC",
  p_cutoff_meta = p_cutoff_meta,
  fdrLimitNew = fdrLimitNew
)

# ============================================================
# Combine all cancer subtype results
# ============================================================

tab_all <- bind_rows(
  tab_overall,
  tab_luad,
  tab_lusc
) %>%
  mutate(
    subtype = factor(subtype, levels = c("Overall", "LUAD", "LUSC")),
    cat = factor(
      cat,
      levels = c("Both", "Meta-analysis", "Replication Analysis")
    )
  ) %>%
  arrange(cancer, subtype, cat, P_meta, newLfdr)


tab_all <- tab_all %>%
  select("subtype","chrpos","RS","zILCCO","zUKB","zMVP","P_meta","newLfdr","cumNew","meta","replication") %>%
  rename("cancer" = "subtype"
  )
# ============================================================
# Save results
# ============================================================

out_file_all <- file.path(
  outputDir_Tab,
  "three_rep_meta_sig.csv"
)

write.csv(
  tab_all,
  file = out_file_all,
  row.names = FALSE
)

