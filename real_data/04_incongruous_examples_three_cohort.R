library(tidyverse)
library(ggplot2)
library(data.table)

here::i_am("real_data/04_incongruous_examples_three_cohort.R")

# source the .R scripts from the SupportingCode/ folder 
codePath <- c(here::here("SupportingCode"))
toBeSourced <- list.files(codePath, "\\.R$")
purrr::map(paste0(codePath, "/", toBeSourced), source)

# set output directory 
outputDir <- here::here("output")
outputDir_Fig <- here::here("Fig_Tab")
aID = 1
fnameRoot <- paste0(outputDir, "/three_rep_data_aID", aID)
# where is the data
summaryStatDir <- here::here("Data")



#read and clean three gwas summary statistics
cleanUKB <- fread(here::here(summaryStatDir, "lc_overall_three.txt"))



# Read lfdr results
lfdrKernel <- fread(paste0(fnameRoot, "_newResKernel.txt"))
lfdrRepfdr <- fread(paste0(fnameRoot, "_newResRepfdr.txt"))

# ============================================================
# Three-way replication: ILCCO + UKB + MVP + RS
# ============================================================

zMatrix_three <- cleanUKB %>%
  mutate(original_id = row_number()) %>%
  select(original_id, RS, zILCCO, zUKB, zMVP)

# ============================================================
# Kernel lfdr incongruous pairs: three-way
# ============================================================

kernel_dat <- zMatrix_three %>%
  mutate(
    lfdr = as.numeric(lfdrKernel$x)
  )

# near-threshold search
kernel_dat_sub <- kernel_dat %>%
  filter(lfdr > 0.05 & lfdr < 0.15)


find_incongruous_pairs2 <- function(zMatrix, lfdrVec, threshold = 0.1) {
  
  dat <- as.data.frame(zMatrix)
  
  if (is.null(colnames(dat))) {
    colnames(dat) <- paste0("Z", seq_len(ncol(dat)))
  }
  
  z_cols <- colnames(dat)
  
  dat <- dat %>%
    mutate(
      snp_id = row_number(),
      lfdr = as.numeric(lfdrVec)
    )
  
  # Add absolute Z and sign columns
  for (z in z_cols) {
    dat[[paste0("abs_", z)]]  <- abs(dat[[z]])
    dat[[paste0("sign_", z)]] <- sign(dat[[z]])
  }
  
  # Quadrant / octant label
  dat$octant <- apply(
    dat[, paste0("sign_", z_cols), drop = FALSE],
    1,
    paste0,
    collapse = ""
  )
  
  # All unordered pairs
  pair_df <- dat %>%
    inner_join(dat, by = character(), suffix = c("_A", "_B")) %>%
    filter(snp_id_A < snp_id_B)
  
  # Same quadrant / same sign pattern
  for (z in z_cols) {
    pair_df <- pair_df %>%
      filter(
        .data[[paste0("sign_", z, "_A")]] ==
          .data[[paste0("sign_", z, "_B")]]
      )
  }
  
  # A stronger than B in all cohorts, or B stronger than A in all cohorts
  A_stronger <- rep(TRUE, nrow(pair_df))
  B_stronger <- rep(TRUE, nrow(pair_df))
  
  for (z in z_cols) {
    A_stronger <- A_stronger &
      pair_df[[paste0("abs_", z, "_A")]] >
      pair_df[[paste0("abs_", z, "_B")]]
    
    B_stronger <- B_stronger &
      pair_df[[paste0("abs_", z, "_B")]] >
      pair_df[[paste0("abs_", z, "_A")]]
  }
  
  pair_df$A_stronger_freq <- A_stronger
  pair_df$B_stronger_freq <- B_stronger
  
  out <- pair_df %>%
    filter(A_stronger_freq | B_stronger_freq) %>%
    mutate(
      stronger_freq_snp = ifelse(A_stronger_freq, snp_id_A, snp_id_B),
      weaker_freq_snp   = ifelse(A_stronger_freq, snp_id_B, snp_id_A),
      
      stronger_lfdr = ifelse(A_stronger_freq, lfdr_A, lfdr_B),
      weaker_lfdr   = ifelse(A_stronger_freq, lfdr_B, lfdr_A),
      
      lfdr_gap = stronger_lfdr - weaker_lfdr,
      
      threshold_crossing =
        stronger_lfdr > threshold & weaker_lfdr < threshold,
      
      ranking_reversal =
        stronger_lfdr > weaker_lfdr
    ) %>%
    filter(ranking_reversal)
  
  # Add stronger/weaker Z values and Z gaps
  for (z in z_cols) {
    out[[paste0(z, "_stronger")]] <- ifelse(
      out$A_stronger_freq,
      out[[paste0(z, "_A")]],
      out[[paste0(z, "_B")]]
    )
    
    out[[paste0(z, "_weaker")]] <- ifelse(
      out$A_stronger_freq,
      out[[paste0(z, "_B")]],
      out[[paste0(z, "_A")]]
    )
    
    out[[paste0(z, "_gap")]] <- abs(out[[paste0(z, "_stronger")]]) -
      abs(out[[paste0(z, "_weaker")]])
  }
  
  gap_cols <- paste0(z_cols, "_gap")
  
  out <- out %>%
    mutate(
      min_z_gap = do.call(pmin, out[, gap_cols, drop = FALSE]),
      total_z_gap = rowSums(out[, gap_cols, drop = FALSE])
    ) %>%
    arrange(desc(threshold_crossing), desc(lfdr_gap), desc(min_z_gap))
  
  return(out)
}

pairs_kernel <- find_incongruous_pairs2(
  zMatrix = kernel_dat_sub %>% select(zILCCO, zUKB, zMVP),
  lfdrVec = kernel_dat_sub$lfdr,
  threshold = 0.1
)

pairs_kernel <- pairs_kernel %>%
  mutate(
    original_id_A = kernel_dat_sub$original_id[snp_id_A],
    original_id_B = kernel_dat_sub$original_id[snp_id_B],
    RS_A = kernel_dat_sub$RS[snp_id_A],
    RS_B = kernel_dat_sub$RS[snp_id_B]
  ) %>%
  select(
    RS_A,
    zILCCO_A,
    zUKB_A,
    zMVP_A,
    snp_id_A,
    original_id_A,
    lfdr_A,
    
    RS_B,
    zILCCO_B,
    zUKB_B,
    zMVP_B,
    snp_id_B,
    original_id_B,
    lfdr_B,
    
    A_stronger_freq,
    B_stronger_freq,
    stronger_freq_snp,
    weaker_freq_snp,
    stronger_lfdr,
    weaker_lfdr,
    lfdr_gap,
    threshold_crossing,
    ranking_reversal,
    zILCCO_gap,
    zUKB_gap,
    zMVP_gap,
    min_z_gap,
    total_z_gap
  )

pairs_kernel_cross <- pairs_kernel %>%
  filter(threshold_crossing)

pairs_kernel_simple <- pairs_kernel_cross %>%
  select(
    RS_A,
    zILCCO_A,
    zUKB_A,
    zMVP_A,
    lfdr_A,
    
    RS_B,
    zILCCO_B,
    zUKB_B,
    zMVP_B,
    lfdr_B
  )

# ============================================================
# repfdr lfdr incongruous pairs: three-way
# ============================================================

repfdr_dat <- zMatrix_three %>%
  mutate(
    lfdr = as.numeric(lfdrRepfdr$x)
  )

# near-threshold search
repfdr_dat_sub <- repfdr_dat %>%
  filter(lfdr > 0.05 & lfdr < 0.15)



pairs_repfdr <- find_incongruous_pairs2(
  zMatrix = repfdr_dat_sub %>% select(zILCCO, zUKB, zMVP),
  lfdrVec = repfdr_dat_sub$lfdr,
  threshold = 0.1
)

pairs_repfdr <- pairs_repfdr %>%
  mutate(
    original_id_A = repfdr_dat_sub$original_id[snp_id_A],
    original_id_B = repfdr_dat_sub$original_id[snp_id_B],
    RS_A = repfdr_dat_sub$RS[snp_id_A],
    RS_B = repfdr_dat_sub$RS[snp_id_B]
  ) %>%
  select(
    RS_A,
    zILCCO_A,
    zUKB_A,
    zMVP_A,
    snp_id_A,
    original_id_A,
    lfdr_A,
    
    RS_B,
    zILCCO_B,
    zUKB_B,
    zMVP_B,
    snp_id_B,
    original_id_B,
    lfdr_B,
    
    A_stronger_freq,
    B_stronger_freq,
    stronger_freq_snp,
    weaker_freq_snp,
    stronger_lfdr,
    weaker_lfdr,
    lfdr_gap,
    threshold_crossing,
    ranking_reversal,
    zILCCO_gap,
    zUKB_gap,
    zMVP_gap,
    min_z_gap,
    total_z_gap
  )

pairs_repfdr_cross <- pairs_repfdr %>%
  filter(threshold_crossing)

pairs_repfdr_simple <- pairs_repfdr_cross %>%
  select(
    RS_A,
    zILCCO_A,
    zUKB_A,
    zMVP_A,
    lfdr_A,
    
    RS_B,
    zILCCO_B,
    zUKB_B,
    zMVP_B,
    lfdr_B
  )
pairs_kernel_simple$method <- "kernel"
#
final_overall <- rbind(pairs_kernel_simple,pairs_repfdr_simple)
final_overall$cancer = "Overall"

# ============================================================
# LUAD: ILCCO + UKB + MVP + RS
# ============================================================

fnameRoot_luad <- paste0(outputDir, "/three_rep_adeno_data_aID", aID)

cleanUKB_luad <- fread(here::here(summaryStatDir, "lc_adeno_three.txt"))

lfdrKernel_luad <- fread(paste0(fnameRoot_luad, "_newResKernel.txt"))
lfdrRepfdr_luad <- fread(paste0(fnameRoot_luad, "_newResRepfdr.txt"))

zMatrix_three_luad <- cleanUKB_luad %>%
  mutate(original_id = row_number()) %>%
  select(original_id, RS, zILCCO, zUKB, zMVP)


# ============================================================
# LUAD kernel lfdr incongruous pairs
# ============================================================

kernel_dat_luad <- zMatrix_three_luad %>%
  mutate(
    lfdr = as.numeric(lfdrKernel_luad$x)
  )

kernel_dat_sub_luad <- kernel_dat_luad %>%
  filter(lfdr > 0.05 & lfdr < 0.15)

pairs_kernel_luad <- find_incongruous_pairs2(
  zMatrix = kernel_dat_sub_luad %>% select(zILCCO, zUKB, zMVP),
  lfdrVec = kernel_dat_sub_luad$lfdr,
  threshold = 0.1
)

pairs_kernel_luad <- pairs_kernel_luad %>%
  mutate(
    original_id_A = kernel_dat_sub_luad$original_id[snp_id_A],
    original_id_B = kernel_dat_sub_luad$original_id[snp_id_B],
    RS_A = kernel_dat_sub_luad$RS[snp_id_A],
    RS_B = kernel_dat_sub_luad$RS[snp_id_B]
  ) %>%
  select(
    RS_A,
    zILCCO_A,
    zUKB_A,
    zMVP_A,
    snp_id_A,
    original_id_A,
    lfdr_A,
    
    RS_B,
    zILCCO_B,
    zUKB_B,
    zMVP_B,
    snp_id_B,
    original_id_B,
    lfdr_B,
    
    A_stronger_freq,
    B_stronger_freq,
    stronger_freq_snp,
    weaker_freq_snp,
    stronger_lfdr,
    weaker_lfdr,
    lfdr_gap,
    threshold_crossing,
    ranking_reversal,
    zILCCO_gap,
    zUKB_gap,
    zMVP_gap,
    min_z_gap,
    total_z_gap
  )

pairs_kernel_cross_luad <- pairs_kernel_luad %>%
  filter(threshold_crossing)

pairs_kernel_simple_luad <- pairs_kernel_cross_luad %>%
  select(
    RS_A,
    zILCCO_A,
    zUKB_A,
    zMVP_A,
    lfdr_A,
    
    RS_B,
    zILCCO_B,
    zUKB_B,
    zMVP_B,
    lfdr_B
  )


# ============================================================
# LUAD repfdr lfdr incongruous pairs
# ============================================================

repfdr_dat_luad <- zMatrix_three_luad %>%
  mutate(
    lfdr = as.numeric(lfdrRepfdr_luad$x)
  )

repfdr_dat_sub_luad <- repfdr_dat_luad %>%
  filter(lfdr > 0.05 & lfdr < 0.15)

pairs_repfdr_luad <- find_incongruous_pairs2(
  zMatrix = repfdr_dat_sub_luad %>% select(zILCCO, zUKB, zMVP),
  lfdrVec = repfdr_dat_sub_luad$lfdr,
  threshold = 0.1
)

pairs_repfdr_luad <- pairs_repfdr_luad %>%
  mutate(
    original_id_A = repfdr_dat_sub_luad$original_id[snp_id_A],
    original_id_B = repfdr_dat_sub_luad$original_id[snp_id_B],
    RS_A = repfdr_dat_sub_luad$RS[snp_id_A],
    RS_B = repfdr_dat_sub_luad$RS[snp_id_B]
  ) %>%
  select(
    RS_A,
    zILCCO_A,
    zUKB_A,
    zMVP_A,
    snp_id_A,
    original_id_A,
    lfdr_A,
    
    RS_B,
    zILCCO_B,
    zUKB_B,
    zMVP_B,
    snp_id_B,
    original_id_B,
    lfdr_B,
    
    A_stronger_freq,
    B_stronger_freq,
    stronger_freq_snp,
    weaker_freq_snp,
    stronger_lfdr,
    weaker_lfdr,
    lfdr_gap,
    threshold_crossing,
    ranking_reversal,
    zILCCO_gap,
    zUKB_gap,
    zMVP_gap,
    min_z_gap,
    total_z_gap
  )

pairs_repfdr_cross_luad <- pairs_repfdr_luad %>%
  filter(threshold_crossing)

pairs_repfdr_simple_luad <- pairs_repfdr_cross_luad %>%
  select(
    RS_A,
    zILCCO_A,
    zUKB_A,
    zMVP_A,
    lfdr_A,
    
    RS_B,
    zILCCO_B,
    zUKB_B,
    zMVP_B,
    lfdr_B
  )

pairs_kernel_simple_luad$method <- "kernel"


final_luad <-pairs_kernel_simple_luad
final_luad$cancer = "LUAD"


# ============================================================
# LUSC: ILCCO + UKB + MVP + RS
# ============================================================

fnameRoot_lusc <- paste0(outputDir, "/three_rep_scc_data_aID", aID)

cleanUKB_lusc <- fread(here::here(summaryStatDir, "lc_scc_three.txt"))

lfdrKernel_lusc <- fread(paste0(fnameRoot_lusc, "_newResKernel.txt"))
lfdrRepfdr_lusc <- fread(paste0(fnameRoot_lusc, "_newResRepfdr.txt"))

zMatrix_three_lusc <- cleanUKB_lusc %>%
  mutate(original_id = row_number()) %>%
  select(original_id, RS, zILCCO, zUKB, zMVP)


# ============================================================
# LUSC kernel lfdr incongruous pairs
# ============================================================

kernel_dat_lusc <- zMatrix_three_lusc %>%
  mutate(
    lfdr = as.numeric(lfdrKernel_lusc$x)
  )

kernel_dat_sub_lusc <- kernel_dat_lusc %>%
  filter(lfdr > 0.05 & lfdr < 0.15)

pairs_kernel_lusc <- find_incongruous_pairs2(
  zMatrix = kernel_dat_sub_lusc %>% select(zILCCO, zUKB, zMVP),
  lfdrVec = kernel_dat_sub_lusc$lfdr,
  threshold = 0.1
)

pairs_kernel_lusc <- pairs_kernel_lusc %>%
  mutate(
    original_id_A = kernel_dat_sub_lusc$original_id[snp_id_A],
    original_id_B = kernel_dat_sub_lusc$original_id[snp_id_B],
    RS_A = kernel_dat_sub_lusc$RS[snp_id_A],
    RS_B = kernel_dat_sub_lusc$RS[snp_id_B]
  ) %>%
  select(
    RS_A,
    zILCCO_A,
    zUKB_A,
    zMVP_A,
    snp_id_A,
    original_id_A,
    lfdr_A,
    
    RS_B,
    zILCCO_B,
    zUKB_B,
    zMVP_B,
    snp_id_B,
    original_id_B,
    lfdr_B,
    
    A_stronger_freq,
    B_stronger_freq,
    stronger_freq_snp,
    weaker_freq_snp,
    stronger_lfdr,
    weaker_lfdr,
    lfdr_gap,
    threshold_crossing,
    ranking_reversal,
    zILCCO_gap,
    zUKB_gap,
    zMVP_gap,
    min_z_gap,
    total_z_gap
  )

pairs_kernel_cross_lusc <- pairs_kernel_lusc %>%
  filter(threshold_crossing)

pairs_kernel_simple_lusc <- pairs_kernel_cross_lusc %>%
  select(
    RS_A,
    zILCCO_A,
    zUKB_A,
    zMVP_A,
    lfdr_A,
    
    RS_B,
    zILCCO_B,
    zUKB_B,
    zMVP_B,
    lfdr_B
  )


# ============================================================
# LUSC repfdr lfdr incongruous pairs
# ============================================================

repfdr_dat_lusc <- zMatrix_three_lusc %>%
  mutate(
    lfdr = as.numeric(lfdrRepfdr_lusc$x)
  )

repfdr_dat_sub_lusc <- repfdr_dat_lusc %>%
  filter(lfdr > 0.05 & lfdr < 0.15)

pairs_repfdr_lusc <- find_incongruous_pairs2(
  zMatrix = repfdr_dat_sub_lusc %>% select(zILCCO, zUKB, zMVP),
  lfdrVec = repfdr_dat_sub_lusc$lfdr,
  threshold = 0.1
)

pairs_repfdr_lusc <- pairs_repfdr_lusc %>%
  mutate(
    original_id_A = repfdr_dat_sub_lusc$original_id[snp_id_A],
    original_id_B = repfdr_dat_sub_lusc$original_id[snp_id_B],
    RS_A = repfdr_dat_sub_lusc$RS[snp_id_A],
    RS_B = repfdr_dat_sub_lusc$RS[snp_id_B]
  ) %>%
  select(
    RS_A,
    zILCCO_A,
    zUKB_A,
    zMVP_A,
    snp_id_A,
    original_id_A,
    lfdr_A,
    
    RS_B,
    zILCCO_B,
    zUKB_B,
    zMVP_B,
    snp_id_B,
    original_id_B,
    lfdr_B,
    
    A_stronger_freq,
    B_stronger_freq,
    stronger_freq_snp,
    weaker_freq_snp,
    stronger_lfdr,
    weaker_lfdr,
    lfdr_gap,
    threshold_crossing,
    ranking_reversal,
    zILCCO_gap,
    zUKB_gap,
    zMVP_gap,
    min_z_gap,
    total_z_gap
  )

pairs_repfdr_cross_lusc <- pairs_repfdr_lusc %>%
  filter(threshold_crossing)

pairs_repfdr_simple_lusc <- pairs_repfdr_cross_lusc %>%
  select(
    RS_A,
    zILCCO_A,
    zUKB_A,
    zMVP_A,
    lfdr_A,
    
    RS_B,
    zILCCO_B,
    zUKB_B,
    zMVP_B,
    lfdr_B
  )

# pairs_kernel_simple_lusc$method <- "kernel"
# pairs_repfdr_simple_lusc$method <- "repfdr"

# final_lusc <- rbind(
#   pairs_kernel_simple_lusc,
#   pairs_repfdr_simple_lusc
# )



final_all <- rbind(
  final_overall,
  final_luad
)

summary_file_all <- file.path(
  outputDir_Fig,
  "Three_incon_extreme_example_all.csv"
)

write.csv(
  final_all,
  file = summary_file_all,
  row.names = FALSE
)




###summarize significant SNPs
kernel_dat_sub <- kernel_dat %>%
  filter(lfdr < 0.1)
repfdr_dat_sub <- repfdr_dat %>%
  filter(lfdr < 0.1)
kernel_dat_sub$method ="kernel"
repfdr_dat_sub$method ="repfdr"
overall_sig = rbind(kernel_dat_sub,repfdr_dat_sub)
overall_sig$cancer = "Overall"


kernel_dat_sub_luad <- kernel_dat_luad %>%
  filter(lfdr < 0.1)
repfdr_dat_sub_luad <- repfdr_dat_luad %>%
  filter(lfdr < 0.1)
kernel_dat_sub_luad$method ="kernel"
kernel_dat_sub_luad$method ="repfdr"
luad_sig = rbind(kernel_dat_sub_luad,kernel_dat_sub_luad)
luad_sig$cancer = "LUAD"




kernel_dat_sub_lusc <- kernel_dat_lusc %>%
  filter(lfdr < 0.1)
repfdr_dat_sub_lusc <- repfdr_dat_lusc %>%
  filter(lfdr < 0.1)
kernel_dat_sub_lusc$method ="kernel"
kernel_dat_sub_lusc$method ="repfdr"
lusc_sig = rbind(kernel_dat_sub_lusc,kernel_dat_sub_lusc)
lusc_sig$cancer = "LUSC"

final <- rbind(
  overall_sig,
  luad_sig
)

final <- final[,-c("original_id")]



summary_file_all <- file.path(
  outputDir_Fig,
  "Three_way_repfdr_kernel_sig.csv"
)

write.csv(
  final,
  file = summary_file_all,
  row.names = FALSE
)