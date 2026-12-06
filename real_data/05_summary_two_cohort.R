# Make Two-way Replication Analysis Results
# Table-only version: no plot
# aID = 2 -> ILCCO_MVP

# ============================================================
# Setup
# ============================================================

here::i_am("real_data/05_summary_two_cohort.R")

library(dplyr)
library(magrittr)
library(data.table)
library(here)
library(purrr)

# ============================================================
# Fixed pair
# ============================================================

aID <- 2

pair_labels <- c("ILCCO_UKB", "ILCCO_MVP", "UKB_MVP")
pair_name <- pair_labels[aID]

cat("Running aID =", aID, " (pair:", pair_name, ")\n")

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

make_para <- function(analysis = c("overall", "LUSC", "LUAD")) {
  
  analysis <- match.arg(analysis)
  
  if (analysis == "overall") {
    N_ILCCO <- calc_neff(29266, 56450)
    N_MVP   <- calc_neff(10398, 62708)
    N_UKB   <- calc_neff(2404, 330018)
  }
  
  if (analysis == "LUSC") {
    N_ILCCO <- calc_neff(7426, 56450)
    N_MVP   <- calc_neff(1475, 62708)
    N_UKB   <- calc_neff(489, 330018)
  }
  
  if (analysis == "LUAD") {
    N_ILCCO <- calc_neff(11273, 56450)
    N_MVP   <- calc_neff(2019, 62708)
    N_UKB   <- calc_neff(862, 330018)
  }
  
  para <- data.frame(
    pair   = c("ILCCO_UKB", "ILCCO_MVP", "UKB_MVP"),
    p_1    = c("pILCCO", "pILCCO", "pUKB"),
    p_2    = c("pUKB",   "pMVP",   "pMVP"),
    Z_1    = c("zILCCO", "zILCCO", "zUKB"),
    Z_2    = c("zUKB",   "zMVP",   "zMVP"),
    Neff_1 = c(N_ILCCO, N_ILCCO, N_UKB),
    Neff_2 = c(N_UKB,   N_MVP,   N_MVP)
  )
  
  return(para)
}

run_meta_pair <- function(three_Z, para, aID, p_cutoff = 5e-8) {
  
  p1_col <- para$p_1[aID]
  p2_col <- para$p_2[aID]
  z1_col <- para$Z_1[aID]
  z2_col <- para$Z_2[aID]
  
  w1 <- sqrt(para$Neff_1[aID])
  w2 <- sqrt(para$Neff_2[aID])
  
  out <- three_Z %>%
    transmute(
      chrpos = chrpos,
      RS = RS,
      P1 = .data[[p1_col]],
      Z1 = .data[[z1_col]],
      P2 = .data[[p2_col]],
      Z2 = .data[[z2_col]]
    ) %>%
    filter(!is.na(Z1), !is.na(Z2)) %>%
    mutate(
      Z_meta = (Z1 * w1 + Z2 * w2) / sqrt(w1^2 + w2^2),
      P_meta = 2 * pnorm(abs(Z_meta), lower.tail = FALSE),
      pair = para$pair[aID]
    )
  
  out_sig <- out %>%
    filter(P_meta < p_cutoff)
  
  return(list(
    all = out,
    sig = out_sig
  ))
}

run_one_analysis_table <- function(
    gwas_file,
    lfdr_file,
    analysis,
    aID,
    fdrLimitNew = 0.1,
    p_cutoff_meta = 5e-8
) {
  
  three_Z <- fread(file.path(dataDir, gwas_file))
  tempNew <- fread(file.path(outputDir, lfdr_file), header = TRUE, data.table = FALSE)
  
  para <- make_para(analysis)
  
  # Replication results based on cumulative lfdr rule
  tempDat <- three_Z %>%
    mutate(origIdx = row_number()) %>%
    mutate(newLfdr = tempNew$x) %>%
    arrange(newLfdr) %>%
    mutate(
      cumNew = cummean(newLfdr),
      rejNew = ifelse(cumNew < fdrLimitNew, 1, 0)
    ) %>%
    arrange(origIdx)
  
  # Meta-analysis results
  meta_res <- run_meta_pair(
    three_Z = three_Z,
    para = para,
    aID = aID,
    p_cutoff = p_cutoff_meta
  )
  
  # Merge meta p-value back to lfdr table
  merged_tab <- tempDat %>%
    left_join(
      meta_res$all %>%
        select(chrpos, RS, P1, Z1, P2, Z2, Z_meta, P_meta, pair),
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
      ),
      analysis = analysis
    )
  
  # Keep only significant rows from either method
  sig_tab <- merged_tab %>%
    filter(meta == 1 | replication == 1) %>%
    select(
      analysis,
      pair,
      chrpos,
      RS,
      cat,
      P1,
      Z1,
      P2,
      Z2,
      Z_meta,
      P_meta,
      newLfdr,
      cumNew,
      meta,
      replication
    ) %>%
    arrange(cat, P_meta, newLfdr)
  
  cat("\n==============================\n")
  cat("Analysis:", analysis, "\n")
  cat("Pair:", para$pair[aID], "\n")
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

tab_overall <- run_one_analysis_table(
  gwas_file = "lc_overall_three.txt",
  lfdr_file = paste0("two_rep_overall_aID", aID, "_newlfdr.txt"),
  analysis = "overall",
  aID = aID,
  fdrLimitNew = fdrLimitNew,
  p_cutoff_meta = p_cutoff_meta
)

tab_scc <- run_one_analysis_table(
  gwas_file = "lc_scc_three.txt",
  lfdr_file = paste0("two_rep_scc_aID", aID, "_newlfdr.txt"),
  analysis = "LUSC",
  aID = aID,
  fdrLimitNew = fdrLimitNew,
  p_cutoff_meta = p_cutoff_meta
)

tab_adeno <- run_one_analysis_table(
  gwas_file = "lc_adeno_three.txt",
  lfdr_file = paste0("two_rep_adeno_aID", aID, "_newlfdr.txt"),
  analysis = "LUAD",
  aID = aID,
  fdrLimitNew = fdrLimitNew,
  p_cutoff_meta = p_cutoff_meta
)

# Combine all analyses
tab_all <- bind_rows(
  tab_overall,
  tab_adeno,
  tab_scc
)


tab_all <- tab_all %>%
  select("analysis","chrpos","RS","Z1","Z2","P_meta","newLfdr","cumNew","meta","replication")
tab_all <- tab_all %>%
  rename("cancer" = "analysis",
         "zILCCO" = "Z1",
         "zMVP" = "Z2",
         "BFDR" = "cumNew"
         
         )
# ============================================================
# Save results
# ============================================================

out_file_all <- file.path(
  outputDir_Tab,
  paste0("two_rep_sig_snps", "_", pair_name, ".csv")
)

write.csv(
  tab_all,
  file = out_file_all,
  row.names = FALSE
)
