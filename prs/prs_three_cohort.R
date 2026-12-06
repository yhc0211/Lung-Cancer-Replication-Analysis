# ============================================================
# Lung cancer PRS - three SNP sets (ILCCO GWAS / Meta / IRA replication)
#
# RUN IN TWO STAGES. Set STAGE in the CONFIG block below.
#   STAGE "A" : build base files, print diagnostics, then stop
#   -- submit run_prsice_three_cohort.sh on the cluster --
#   STAGE "C" : combine scores and evaluate
#
# KEY FIX: PRS weights now come from Beta_ILCCO, not Beta_ukb.
# Previously every score used UKB betas applied to UKB genotypes and was
# evaluated in UKB. With ~2,400 UKB cases those weights are noisy, so
# this inflated all three AUCs and compressed the differences between
# them. It also meant PRSice's p-value filter and clumping index
# selection were UKB-driven.
#
# Other fixes:
#   - no hidden pUKB < 0.05 filter (uses Pt_1)
#   - SNP counts read from PRSice .snp output, not nrow(snp_sets)
#   - chromosome completeness enforced rather than zero-filled
#   - decile ORs averaged on the log scale, failures counted
#   - pairwise DeLong between PRSs, not just each PRS vs covariates
#   - base AUC and delta AUC reported
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(magrittr)
  library(data.table); library(here); library(stringr)
  library(ggplot2); library(cowplot); library(ggpubr); library(broom)
  library(pROC); library(SeqArray)
})

here::i_am("prs/prs_three_cohort.R")
source(here::here("config.R"))

codePath <- here::here("SupportingCode")
invisible(lapply(list.files(codePath, "\\.R$", full.names = TRUE), source))

outputDir     <- here::here("output")
outputDir_Fig <- file.path(PGS_DIR, "Fig")
dataDir       <- here::here("Data")
geno_dir      <- file.path(PGS_DIR, "data")
score_dir     <- geno_dir
gds_template  <- UKB_GDS_TEMPLATE
pheno_path    <- file.path(geno_dir, "pheno.txt")
cov_path      <- file.path(geno_dir, "cov.txt")


# ============================================================
# 0. CONFIG
# ============================================================

STAGE <- "A"              # "A" = build base files then stop; "C" = evaluate

COL_BETA <- "Beta_ILCCO"  # weights: ILCCO effect sizes
COL_P    <- "pILCCO"      # p-values: ILCCO

# Alleles written to the base file must match the .bim, i.e. UKB coding.
# Betas are already harmonised to UKB via same_ukb / flipped_ukb;
# Section 1 verifies this before writing anything out.
COL_A1   <- "A1_UKB"
COL_A2   <- "A2_UKB"

DROP_AMBIGUOUS <- FALSE
# FALSE keeps the SNP sets identical to the previous run, so existing BED
# files can be reused and Section 2 stays commented out.
# Alleles are already harmonised across the three cohorts, so this is
# reasonable. Residual risk: for A/T and C/G SNPs a strand difference is
# indistinguishable from an allele-order difference, so a harmoniser can
# "fix" a strand flip in the wrong direction. Setting this TRUE is a
# clean sensitivity check, but it changes the SNP sets and therefore
# requires re-exporting BED (Section 2) and re-running PRSice.

REP_FDR <- 0.10           # IRA posterior-FDR level
PT_COL  <- NULL           # NULL = auto-detect the single Pt column

EXPORT_MISSING_BED <- FALSE
# TRUE = during STAGE A, export BED only for (tag, chr) combinations that
# do not already have one. Existing files are never overwritten.

EXCLUDE_CHR15 <- FALSE
# Sensitivity analysis. TRUE = build every score from chromosomes other
# than 15, reusing the same per-chromosome PRSice output (scores are
# additive, so no re-run is needed). Because the IRA set is heavily
# concentrated at 15q25.1, this separates "the PRS works" from "15q25
# works". Run STAGE C once with FALSE and once with TRUE and compare.
# Output files get a "_nochr15" suffix so nothing is overwritten.

N_REPS     <- 100
TRAIN_FRAC <- 0.80
SEED0      <- 20250518

# File naming. These MUST match run_prsice_three_cohort.sh.
bed_prefix  <- function(tag, chr) sprintf("%s_three_way_ukb_chr%s_filtered", tag, chr)
score_pat   <- function(tag) sprintf("^%s_three_way_prs_chr[0-9]+_r2\\.all_score$", tag)
snpfile_pat <- function(tag) sprintf("^%s_three_way_prs_chr[0-9]+_r2\\.snp$", tag)


# ============================================================
# 1. SNP sets
# ============================================================

three_Z <- fread(here::here(dataDir, "lc_overall_three.txt"), data.table = FALSE)
tempNew <- fread(file.path(outputDir, "three_rep_data_aID1_newlfdr.txt"),
                 header = TRUE, data.table = FALSE)
stopifnot(nrow(three_Z) == nrow(tempNew))

# Attach lfdr while row order is still original, then filter freely.
three_Z$newLfdr <- tempNew$x

need_cols <- c("RS", "chrom", "pos", COL_A1, COL_A2, COL_BETA, COL_P,
               "A1_ILCCO", "A2_ILCCO", "zILCCO", "zMVP", "zUKB", "pILCCO")
miss_cols <- setdiff(need_cols, names(three_Z))
if (length(miss_cols)) {
  stop("Missing columns: ", paste(miss_cols, collapse = ", "),
       "\nAvailable: ", paste(names(three_Z), collapse = ", "))
}

# --- allele alignment ---------------------------------------------
# A1_UKB / A2_UKB is UKB's native coding and matches the .bim, so the
# base file must use those alleles. Beta_ILCCO refers to A1_ILCCO, which
# is NOT always the same allele. Each SNP is classified and the beta is
# flipped where the effect allele differs. Doing this explicitly (rather
# than relying on PRSice's internal matching) keeps it auditable.
#
#   match      A1_ILCCO == A1_UKB                  -> keep sign
#   swap       A1_ILCCO == A2_UKB                  -> flip sign
#   comp       A1_ILCCO == complement(A1_UKB)      -> keep sign
#   comp_swap  A1_ILCCO == complement(A2_UKB)      -> flip sign
#   unresolved alleles do not correspond           -> drop

complement <- function(a) chartr("ACGTacgt", "TGCATGCA", a)

a1i <- toupper(three_Z$A1_ILCCO); a2i <- toupper(three_Z$A2_ILCCO)
a1u <- toupper(three_Z[[COL_A1]]); a2u <- toupper(three_Z[[COL_A2]])

three_Z$allele_class <- case_when(
  a1i == a1u             & a2i == a2u             ~ "match",
  a1i == a2u             & a2i == a1u             ~ "swap",
  a1i == complement(a1u) & a2i == complement(a2u) ~ "comp",
  a1i == complement(a2u) & a2i == complement(a1u) ~ "comp_swap",
  TRUE                                            ~ "unresolved"
)
three_Z$flip <- three_Z$allele_class %in% c("swap", "comp_swap")

cat("\n--- allele classification (ILCCO vs UKB) ---\n")
print(table(three_Z$allele_class))

# Strand-ambiguous SNPs (A/T, C/G) cannot be resolved from alleles alone:
# a swap and a strand complement look identical. The classification above
# picks one arbitrarily for these. Report how many are affected so the
# cost of dropping them is visible.
amb_flag <- paste0(a1u, a2u) %in% c("AT", "TA", "CG", "GC")
n_amb_risky <- sum(amb_flag & three_Z$allele_class != "match")
cat(sprintf("Strand-ambiguous SNPs: %d total, %d of which are not a direct match\n",
            sum(amb_flag), n_amb_risky))
cat("  (for those, swap vs complement is indistinguishable from alleles alone;\n")
cat("   set DROP_AMBIGUOUS <- TRUE for a clean sensitivity analysis)\n")

# Cross-check against the harmonisation flags already in the file.
if (all(c("same_ukb", "flipped_ukb") %in% names(three_Z))) {
  cat("\n--- cross-check vs same_ukb / flipped_ukb ---\n")
  print(table(class = three_Z$allele_class,
              same = three_Z$same_ukb, flipped = three_Z$flipped_ukb))
}

n_unres <- sum(three_Z$allele_class == "unresolved")
if (n_unres > 0) {
  cat(sprintf("\nDropping %d unresolved SNPs (%.2f%%)\n",
              n_unres, 100 * n_unres / nrow(three_Z)))
  three_Z <- three_Z[three_Z$allele_class != "unresolved", ]
}

# Aligned effect size: Beta_ILCCO expressed with respect to A1_UKB.
three_Z$BETA_ALIGNED <- ifelse(three_Z$flip,
                               -three_Z[[COL_BETA]],
                               three_Z[[COL_BETA]])

# --- verification --------------------------------------------------
# Beta_ukb is on A1_UKB, so after alignment BETA_ALIGNED and Beta_ukb
# must agree in direction for strong signals. A negative or near-zero
# correlation means the flip logic is wrong - stop and investigate
# rather than proceed.
strong <- three_Z$pILCCO < 5e-8
if (sum(strong) > 10) {
  r_aligned <- cor(three_Z$BETA_ALIGNED[strong], three_Z$Beta_ukb[strong],
                   use = "complete.obs")
  r_raw <- cor(three_Z[[COL_BETA]][strong], three_Z$Beta_ukb[strong],
               use = "complete.obs")
  cat(sprintf("\nAt ILCCO GW-sig SNPs (n=%d):\n", sum(strong)))
  cat(sprintf("  cor(Beta_ILCCO raw,     Beta_ukb) = %+.3f\n", r_raw))
  cat(sprintf("  cor(Beta_ILCCO aligned, Beta_ukb) = %+.3f\n", r_aligned))
  cat(sprintf("  sign agreement after alignment    = %.1f%%\n",
              100 * mean(sign(three_Z$BETA_ALIGNED[strong]) ==
                           sign(three_Z$Beta_ukb[strong]))))
  if (r_aligned < 0.5) {
    stop("Aligned ILCCO betas do not agree with UKB betas at strong signals. ",
         "The flip logic or the allele columns are wrong. Do not proceed.")
  }
  if (r_aligned < r_raw) {
    warning("Alignment made agreement WORSE - check the allele columns.")
  }
}

# --- optional strand-ambiguous filter -----------------------------
if (DROP_AMBIGUOUS) {
  amb <- paste0(toupper(three_Z[[COL_A1]]), toupper(three_Z[[COL_A2]])) %in%
    c("AT", "TA", "CG", "GC")
  cat(sprintf("\nStrand-ambiguous SNPs removed: %d of %d (%.2f%%)\n",
              sum(amb), length(amb), 100 * mean(amb)))
  three_Z <- three_Z[!amb, ]
  message("NOTE: SNP sets changed -> BED must be re-exported (Section 2).")
}

# --- meta-analysis weights ----------------------------------------
calc_neff <- function(n_case, n_ctrl) 4 / (1 / n_case + 1 / n_ctrl)
N_ILCCO <- calc_neff(29266, 56450)
N_MVP   <- calc_neff(10398, 62708)
N_UKB   <- calc_neff( 2404, 330018)
w1 <- sqrt(N_ILCCO); w2 <- sqrt(N_MVP); w3 <- sqrt(N_UKB)

# --- IRA replication set (posterior-FDR rule) ---------------------
tempDat <- three_Z %>%
  mutate(origIdx = seq_len(n())) %>%
  arrange(newLfdr) %>%
  mutate(cumNew = cummean(newLfdr),
         rejNew = as.integer(cumNew < REP_FDR)) %>%
  arrange(origIdx)

mk_base <- function(df) {
  df %>%
    transmute(SNP  = RS,
              CHR  = chrom,
              BP   = pos,
              A1   = .data[[COL_A1]],
              A2   = .data[[COL_A2]],
              BETA = BETA_ALIGNED,   # ILCCO beta, flipped onto A1_UKB
              P    = .data[[COL_P]]) %>%
    filter(is.finite(BETA), is.finite(P), !is.na(SNP)) %>%
    distinct(SNP, .keep_all = TRUE)
}

rep_SNPs  <- mk_base(tempDat %>% filter(rejNew == 1))
gwas_SNPs <- mk_base(tempDat %>% filter(pILCCO < 5e-8))
meta_SNPs <- tempDat %>%
  mutate(Z_meta = (zILCCO * w1 + zMVP * w2 + zUKB * w3) /
           sqrt(w1^2 + w2^2 + w3^2),
         P_meta = 2 * pnorm(abs(Z_meta), lower.tail = FALSE)) %>%
  filter(P_meta < 5e-8) %>%
  mk_base()

snp_sets <- list(
  gwas = list(tag = "gwas", label = "GWAS-significant PRS", snps = gwas_SNPs),
  meta = list(tag = "meta", label = "Meta-analysis PRS",    snps = meta_SNPs),
  rep  = list(tag = "rep",  label = "IRA replication PRS",  snps = rep_SNPs)
)

cat("\n--- selected SNP sets ---\n")
for (s in snp_sets) {
  cat(sprintf("%-22s : %6d SNPs, %2d chromosomes\n",
              s$label, nrow(s$snps), dplyr::n_distinct(s$snps$CHR)))
}

# --- locus concentration ------------------------------------------
# If most IRA variants sit in one locus, the score is effectively a
# single-locus PRS. That changes how the AUC comparison should be read
# and how the manuscript should frame it.
cat("\n--- concentration at chr15:78.5-79.5Mb (15q25.1) ---\n")
for (s in snp_sets) {
  n15 <- sum(s$snps$CHR == 15 & s$snps$BP > 78.5e6 & s$snps$BP < 79.5e6)
  cat(sprintf("%-22s : %5d / %5d (%.1f%%)\n",
              s$label, n15, nrow(s$snps), 100 * n15 / nrow(s$snps)))
}

# --- BED export helper (defined here so STAGE A can use it) --------
white_id <- fread(UKB_WHITE_BRITISH_IDS)
white_id$eid <- paste0(white_id$V1, "_", white_id$V1)

export_chr_bed <- function(chr, snp_df, out_prefix, sample_ids) {
  gdsfile <- seqOpen(sprintf(gds_template, chr), allow.duplicate = TRUE)
  on.exit(seqClose(gdsfile), add = TRUE)
  
  gds_df <- data.frame(
    CHR   = as.numeric(seqGetData(gdsfile, "chromosome")),
    BP    = as.numeric(seqGetData(gdsfile, "position")),
    REF   = as.character(seqGetData(gdsfile, "$ref")),
    ALT   = as.character(seqGetData(gdsfile, "$alt")),
    SNP   = seqGetData(gdsfile, "annotation/id"),
    Index = seq_along(seqGetData(gdsfile, "annotation/id")),
    stringsAsFactors = FALSE
  )
  matched <- snp_df %>% inner_join(gds_df, by = "SNP") %>% distinct()
  if (!nrow(matched)) { message("CHR ", chr, ": no matches"); return(invisible(NULL)) }
  
  variant_keep <- seqGetData(gdsfile, "variant.id")[matched$Index]
  seqSetFilter(gdsfile, sample.id = sample_ids, variant.id = variant_keep)
  if (!length(seqGetData(gdsfile, "variant.id"))) return(invisible(NULL))
  
  tryCatch(seqGDS2BED(gdsfile, out.fn = out_prefix, verbose = FALSE),
           error = function(e) message("CHR ", chr, " export error: ", e$message))
}


if (STAGE == "A") {
  for (s in snp_sets) {
    fwrite(s$snps,
           file.path(geno_dir, paste0("three_way_base_", s$tag, ".txt")),
           sep = "\t", quote = FALSE)
  }
  cat("\nBase files written to", geno_dir, "\n")
  
  cat("\n--- existing BED files ---\n")
  missing_bed <- list()
  for (s in snp_sets) {
    chrs <- sort(unique(s$snps$CHR))
    have <- file.exists(file.path(geno_dir, paste0(bed_prefix(s$tag, chrs), ".bed")))
    cat(sprintf("%-6s : %2d / %2d chromosomes have .bed%s\n",
                s$tag, sum(have), length(chrs),
                if (any(!have)) paste0("   MISSING chr: ",
                                       paste(chrs[!have], collapse = ", ")) else ""))
    if (any(!have)) missing_bed[[s$tag]] <- chrs[!have]
  }
  
  if (length(missing_bed) && EXPORT_MISSING_BED) {
    cat("\n--- exporting missing BED ---\n")
    for (tg in names(missing_bed)) {
      for (chr in missing_bed[[tg]]) {
        cat(sprintf("exporting %s chr%s ...\n", tg, chr))
        export_chr_bed(chr, snp_sets[[tg]]$snps,
                       file.path(geno_dir, bed_prefix(tg, chr)),
                       white_id$eid)
      }
    }
    cat("\n--- BED status after export ---\n")
    for (s in snp_sets) {
      chrs <- sort(unique(s$snps$CHR))
      have <- file.exists(file.path(geno_dir, paste0(bed_prefix(s$tag, chrs), ".bed")))
      cat(sprintf("%-6s : %2d / %2d\n", s$tag, sum(have), length(chrs)))
    }
  } else if (length(missing_bed)) {
    cat("\nSome BED files are missing. Set EXPORT_MISSING_BED <- TRUE and rerun STAGE A.\n")
  }
  
  cat("\nSTAGE A complete.\n")
  cat("When all BED are present, submit run_prsice_three_cohort.sh, then set STAGE <- \"C\".\n")
  if (!interactive()) quit(save = "no") else stop("STAGE A finished (not an error).")
}


# ============================================================
# 2. GDS -> PLINK BED
# ============================================================
# Handled inside STAGE A via EXPORT_MISSING_BED. The helper
# export_chr_bed() is defined above, before the STAGE A block.
#
# To force a full re-export (e.g. after changing DROP_AMBIGUOUS), delete
# the affected .bed/.bim/.fam files and rerun STAGE A with
# EXPORT_MISSING_BED <- TRUE.


# ============================================================
# 3. PRSice runs on the cluster - run_prsice_three_cohort.sh
# ============================================================


# ============================================================
# 4. Combine per-chromosome scores
# ============================================================
# Summing across chromosomes is valid ONLY because PRSice ran with
# --score sum. The PRSice default is an average, which cannot be summed.

sfx <- if (EXCLUDE_CHR15) "_nochr15" else ""
if (EXCLUDE_CHR15) {
  cat("\n*** SENSITIVITY MODE: chromosome 15 excluded from all scores ***\n")
  cat("*** Output files carry the suffix", sfx, "***\n")
}

chr_from_file <- function(f) as.integer(sub(".*_chr([0-9]+)_.*", "\\1", basename(f)))

score_files <- function(tag) {
  f <- list.files(score_dir, score_pat(tag), full.names = TRUE)
  if (EXCLUDE_CHR15) f <- f[chr_from_file(f) != 15]
  f
}

check_complete <- function(tag) {
  want <- sort(unique(snp_sets[[tag]]$snps$CHR))
  if (EXCLUDE_CHR15) want <- want[want != 15]
  want <- want[file.exists(file.path(geno_dir, paste0(bed_prefix(tag, want), ".bed")))]
  if (!length(want))
    stop(sprintf("[%s] no chromosomes left after excluding chr15", tag))
  missing <- setdiff(want, sort(chr_from_file(score_files(tag))))
  if (length(missing)) {
    stop(sprintf("[%s] PRSice output missing for chromosome(s): %s. ",
                 tag, paste(missing, collapse = ", ")),
         "Zero-filling these would bias the score downward and would ",
         "affect the three methods unequally. Fix the PRSice run first.")
  }
  invisible(TRUE)
}

detect_pt <- function(dt) {
  if (!is.null(PT_COL)) return(PT_COL)
  cand <- setdiff(names(dt), c("FID", "IID"))
  if (length(cand) != 1) {
    stop("Expected exactly one score column, found: ",
         paste(cand, collapse = ", "), "\n-> set PT_COL in CONFIG.")
  }
  cand
}

combine_chr_scores <- function(tag) {
  check_complete(tag)
  files <- score_files(tag)
  
  dt <- as.data.table(fread(files[1]))
  setnames(dt, 1:2, c("FID", "IID"))
  dt <- dt[, .(IID, score = as.numeric(get(detect_pt(dt))))]
  n0 <- nrow(dt)
  
  for (f in files[-1]) {
    d <- as.data.table(fread(f))
    setnames(d, 1:2, c("FID", "IID"))
    d <- d[, .(IID, score2 = as.numeric(get(detect_pt(d))))]
    # Inner join, not all = TRUE + zero-fill. Every chromosome was scored
    # on the same sample list, so nobody should be dropped; if someone is,
    # we want to see it rather than silently score them as zero.
    dt <- merge(dt, d, by = "IID", all = FALSE)
    dt[, score := score + score2][, score2 := NULL]
  }
  
  if (nrow(dt) != n0) {
    warning(sprintf("[%s] samples dropped %d -> %d when merging chromosomes",
                    tag, n0, nrow(dt)))
  }
  if (anyNA(dt$score)) stop(sprintf("[%s] NA in combined score", tag))
  setnames(dt, "score", paste0(tag, "_PRS"))
  dt
}

# Variants ACTUALLY in each score. The manuscript counts must come from
# here, not from nrow(snp_sets).
count_snps_used <- function(tag) {
  f <- list.files(score_dir, snpfile_pat(tag), full.names = TRUE)
  if (EXCLUDE_CHR15) f <- f[chr_from_file(f) != 15]
  if (!length(f)) { warning("no .snp files for ", tag); return(NA_integer_) }
  message(sprintf("[%s] .snp columns: %s", tag,
                  paste(names(fread(f[1], nrows = 1)), collapse = ", ")))
  # With --bar-levels 1 every clumped SNP enters the score, so the row
  # count is the answer. Check the header printed above once: if PRSice
  # added a per-threshold indicator column, sum that instead.
  sum(vapply(f, function(x) nrow(fread(x)), integer(1)))
}

ph  <- fread(pheno_path)[, .(FID, IID, Phenotype)]
cov <- fread(cov_path)

prs_list <- lapply(snp_sets, function(s) combine_chr_scores(s$tag))
prs_wide <- Reduce(function(a, b) merge(a, b, by = "IID", all = FALSE), prs_list)

n_snp_used <- vapply(names(snp_sets), count_snps_used, integer(1))
cat("\n--- variants actually in each score ---\n")
print(n_snp_used)
cat(sprintf("IRA vs GWAS: %.1f%% fewer\nIRA vs meta: %.1f%% fewer\n",
            100 * (1 - n_snp_used["rep"] / n_snp_used["gwas"]),
            100 * (1 - n_snp_used["rep"] / n_snp_used["meta"])))

final <- prs_wide %>%
  inner_join(ph,  by = "IID") %>%
  inner_join(cov, by = "IID") %>%
  as.data.frame()

prs_cols <- paste0(vapply(snp_sets, `[[`, "", "tag"), "_PRS")
need <- c("Phenotype", "age", "sex", paste0("PC", 1:10), prs_cols)
final <- final[complete.cases(final[, need]), ]
final$Phenotype <- as.integer(final$Phenotype)
if (!is.numeric(final$sex)) final$sex <- factor(final$sex)

cat(sprintf("\nEvaluation set: N = %d (cases = %d, controls = %d)\n",
            nrow(final), sum(final$Phenotype == 1), sum(final$Phenotype == 0)))

# LIMITATIONS TO STATE IN THE MANUSCRIPT
#  - No smoking covariate is available, so these models cannot separate
#    direct genetic effects from smoking-mediated ones. This matters
#    especially at 15q25.1, where much of the lung cancer signal is
#    thought to act through smoking behaviour.
#  - white_british_ids does not exclude relatives, so related pairs may
#    straddle the train/test split. If a kinship file becomes available:
#      final <- final[final$IID %in% fread(".../unrelated.txt")$IID, ]
#  - UKB contributes to both the meta-analysis and the IRA replication,
#    so variant selection for those two scores is not independent of the
#    target sample. The GWAS-significant PRS is selected on ILCCO only
#    and is clean. Consider an IRA run on ILCCO + MVP only as a
#    sensitivity analysis.


# ============================================================
# 5. Repeated 80/20 evaluation
# ============================================================

covar_terms <- c("age", "sex", paste0("PC", 1:10))
f_base <- as.formula(paste("Phenotype ~", paste(covar_terms, collapse = " + ")))

zscore_train_test <- function(tr_v, te_v) {
  mu <- mean(tr_v, na.rm = TRUE); sg <- sd(tr_v, na.rm = TRUE)
  if (!is.finite(sg) || sg == 0) sg <- 1
  list(train = (tr_v - mu) / sg, test = (te_v - mu) / sg)
}

stratified_split <- function(y, frac, seed) {
  set.seed(seed)
  idx <- seq_along(y); i1 <- idx[y == 1]; i0 <- idx[y == 0]
  s1 <- sample(i1, floor(length(i1) * frac))
  s0 <- sample(i0, floor(length(i0) * frac))
  list(train = sort(c(s1, s0)), test = sort(setdiff(idx, c(s1, s0))))
}

tags    <- vapply(snp_sets, `[[`, "", "tag")
labels  <- vapply(snp_sets, `[[`, "", "label")
pairs   <- combn(tags, 2, simplify = FALSE)
pair_nm <- vapply(pairs, paste, "", collapse = "_vs_")

auc_mat   <- matrix(NA_real_, N_REPS, length(tags) + 1,
                    dimnames = list(NULL, c("base", tags)))
or_mat    <- matrix(NA_real_, N_REPS, length(tags), dimnames = list(NULL, tags))
delong_p  <- matrix(NA_real_, N_REPS, length(tags), dimnames = list(NULL, tags))
delong_pw <- matrix(NA_real_, N_REPS, length(pairs), dimnames = list(NULL, pair_nm))
decile_records  <- vector("list", N_REPS)
extreme_records <- vector("list", N_REPS)
primary <- NULL

for (r in seq_len(N_REPS)) {
  
  spl <- stratified_split(final$Phenotype, TRAIN_FRAC, SEED0 + r)
  tr <- final[spl$train, , drop = FALSE]
  te <- final[spl$test,  , drop = FALSE]
  
  # Standardize using TRAIN moments only, applied unchanged to TEST.
  for (tg in tags) {
    col <- paste0(tg, "_PRS")
    z <- zscore_train_test(tr[[col]], te[[col]])
    tr[[paste0(col, "_z")]] <- z$train
    te[[paste0(col, "_z")]] <- z$test
  }
  
  m_base   <- glm(f_base, data = tr, family = binomial())
  roc_base <- roc(te$Phenotype,
                  predict(m_base, newdata = te, type = "response"),
                  quiet = TRUE)
  auc_mat[r, "base"] <- as.numeric(auc(roc_base))
  
  rocs_full <- list()
  for (tg in tags) {
    z_col <- paste0(tg, "_PRS_z")
    fml   <- update(f_base, as.formula(paste(". ~ . +", z_col)))
    m_tr  <- glm(fml, data = tr, family = binomial())
    rocs_full[[tg]] <- roc(te$Phenotype,
                           predict(m_tr, newdata = te, type = "response"),
                           quiet = TRUE)
    auc_mat[r, tg] <- as.numeric(auc(rocs_full[[tg]]))
    # OR per SD estimated on TEST, so it sits on the same footing as the
    # AUC and the decile ORs (previously this came from the training fit).
    or_mat[r, tg] <- exp(coef(glm(fml, data = te, family = binomial()))[z_col])
  }
  
  for (tg in tags) {
    delong_p[r, tg] <- roc.test(rocs_full[[tg]], roc_base,
                                method = "delong", paired = TRUE)$p.value
  }
  # Pairwise is what supports "IRA is indistinguishable from meta".
  # Comparing each PRS against the covariates-only model does not.
  for (k in seq_along(pairs)) {
    delong_pw[r, k] <- roc.test(rocs_full[[pairs[[k]][1]]],
                                rocs_full[[pairs[[k]][2]]],
                                method = "delong", paired = TRUE)$p.value
  }
  
  if (r == 1) primary <- list(base = roc_base, full = rocs_full)
  
  per_rep <- lapply(tags, function(tg) {
    
    z_col <- paste0(tg, "_PRS_z")
    te$decile <- ntile(te[[z_col]], 10)
    
    fit <- try(glm(as.formula(paste("Phenotype ~ factor(decile) +",
                                    paste(covar_terms, collapse = " + "))),
                   data = te, family = binomial()), silent = TRUE)
    or_tbl <- if (inherits(fit, "try-error")) {
      tibble(decile = integer(0), or = numeric(0))
    } else {
      tidy(fit, exponentiate = TRUE) %>%
        filter(grepl("^factor\\(decile\\)", term)) %>%
        transmute(decile = as.integer(gsub("factor\\(decile\\)", "", term)),
                  or = estimate) %>%
        bind_rows(tibble(decile = 1L, or = 1))
    }
    or_tbl <- or_tbl %>% mutate(tag = tg, rep = r)
    
    # Top decile vs middle 80%: far more stable than top vs bottom, which
    # in a 20% test split rests on only a few dozen reference cases.
    te$grp <- ifelse(te$decile == 10, "top",
                     ifelse(te$decile == 1, "bottom", "mid"))
    grp_or <- function(ref, drop) {
      f <- try(glm(as.formula(paste0("Phenotype ~ relevel(factor(grp), '", ref, "') + ",
                                     paste(covar_terms, collapse = " + "))),
                   data = te[te$grp != drop, ], family = binomial()),
               silent = TRUE)
      if (inherits(f, "try-error")) return(NA_real_)
      cf <- coef(f); i <- grep("grp.*top", names(cf))
      if (length(i) == 1) exp(cf[i]) else NA_real_
    }
    ex <- tibble(tag = tg, rep = r,
                 or_top_vs_bot = grp_or("bottom", "mid"),
                 or_top_vs_mid = grp_or("mid", "bottom"))
    
    prev <- te %>%
      group_by(decile) %>%
      summarise(n = n(), cases = sum(Phenotype == 1),
                prev = cases / n, .groups = "drop") %>%
      mutate(tag = tg, rep = r)
    
    list(or = or_tbl, prev = prev, ex = ex)
  })
  
  decile_records[[r]]  <- list(or   = bind_rows(lapply(per_rep, `[[`, "or")),
                               prev = bind_rows(lapply(per_rep, `[[`, "prev")))
  extreme_records[[r]] <- bind_rows(lapply(per_rep, `[[`, "ex"))
  
  if (r %% 10 == 0) message("rep ", r, "/", N_REPS, " done")
}


# ============================================================
# 6. Summarize
# ============================================================
# The quantiles below describe variation ACROSS RESAMPLES of the same
# data. They are NOT confidence intervals for the population AUC and must
# not be labelled as such in the manuscript. Use the DeLong intervals
# from the primary split for formal inference.

rng   <- function(x) quantile(x, c(0.025, 0.5, 0.975), na.rm = TRUE)gmean <- function(x) {
  x <- x[is.finite(x) & x > 0]
  if (!length(x)) NA_real_ else exp(mean(log(x)))
}
gq <- function(x, p) {
  x <- x[is.finite(x) & x > 0]
  if (!length(x)) NA_real_ else exp(quantile(log(x), p))
}

summary_tab <- data.frame(
  Method      = c("Covariates only", labels),
  N_SNPs_used = c(NA, n_snp_used[tags]),
  AUC_mean    = c(mean(auc_mat[, "base"]),
                  sapply(tags, function(t) mean(auc_mat[, t]))),
  AUC_q025    = c(rng(auc_mat[, "base"])[1],
                  sapply(tags, function(t) rng(auc_mat[, t])[1])),
  AUC_q975    = c(rng(auc_mat[, "base"])[3],
                  sapply(tags, function(t) rng(auc_mat[, t])[3])),
  dAUC_mean   = c(0, sapply(tags, function(t) mean(auc_mat[, t] - auc_mat[, "base"]))),
  dAUC_q025   = c(NA, sapply(tags, function(t) rng(auc_mat[, t] - auc_mat[, "base"])[1])),
  dAUC_q975   = c(NA, sapply(tags, function(t) rng(auc_mat[, t] - auc_mat[, "base"])[3])),
  OR_perSD    = c(NA, sapply(tags, function(t) gmean(or_mat[, t]))),
  OR_q025     = c(NA, sapply(tags, function(t) gq(or_mat[, t], 0.025))),
  OR_q975     = c(NA, sapply(tags, function(t) gq(or_mat[, t], 0.975))),
  row.names = NULL
)
print(summary_tab, row.names = FALSE, digits = 4)
fwrite(summary_tab, file.path(outputDir_Fig, paste0("three_way", sfx, "_AUC_summary_cv.csv")))

cat("\n--- primary split (seed ", SEED0 + 1, "), DeLong ---\n", sep = "")
cat(sprintf("%-22s AUC %.4f [%.4f, %.4f]\n", "Covariates only",
            as.numeric(auc(primary$base)),
            ci.auc(primary$base)[1], ci.auc(primary$base)[3]))
for (i in seq_along(tags)) {
  a <- primary$full[[tags[i]]]
  cat(sprintf("%-22s AUC %.4f [%.4f, %.4f]  vs base p = %.3g\n",
              labels[i], as.numeric(auc(a)), ci.auc(a)[1], ci.auc(a)[3],
              roc.test(a, primary$base, method = "delong", paired = TRUE)$p.value))
}

cat("\nPairwise DeLong (primary split):\n")
for (k in seq_along(pairs)) {
  cat(sprintf("  %-14s p = %.3g\n", pair_nm[k],
              roc.test(primary$full[[pairs[[k]][1]]],
                       primary$full[[pairs[[k]][2]]],
                       method = "delong", paired = TRUE)$p.value))
}

cat("\nPairwise DeLong across resamples (median p, fraction p < 0.05):\n")
print(round(rbind(median   = apply(delong_pw, 2, median, na.rm = TRUE),
                  frac_sig = apply(delong_pw, 2, function(x) mean(x < 0.05, na.rm = TRUE))), 4))

fwrite(as.data.frame(auc_mat),   file.path(outputDir_Fig, paste0("three_way", sfx, "_AUC_per_rep.csv")))
fwrite(as.data.frame(or_mat),    file.path(outputDir_Fig, paste0("three_way", sfx, "_OR_per_rep.csv")))
fwrite(as.data.frame(delong_p),  file.path(outputDir_Fig, paste0("three_way", sfx, "_DeLong_vs_base_per_rep.csv")))
fwrite(as.data.frame(delong_pw), file.path(outputDir_Fig, paste0("three_way", sfx, "_DeLong_pairwise_per_rep.csv")))

# --- decile ORs, averaged on the LOG scale ------------------------
# Arithmetic means of ORs are dominated by unstable fits in the sparse
# bottom decile, which is the likely source of the inflated top-vs-bottom
# OR in the earlier draft.
or_df <- bind_rows(lapply(decile_records, `[[`, "or")) %>%
  group_by(tag, decile) %>%
  summarise(or     = gmean(or),
            lo     = gq(or, 0.025),
            hi     = gq(or, 0.975),
            n_ok   = sum(is.finite(or) & or > 0),
            n_fail = sum(!(is.finite(or) & or > 0)),
            .groups = "drop") %>%
  mutate(PRS = factor(setNames(labels, tags)[tag], levels = labels))

if (any(or_df$n_fail > 0)) {
  message("Unstable decile fits detected (report this, or use top-vs-middle):")
  print(or_df %>% filter(n_fail > 0) %>% select(PRS, decile, n_ok, n_fail))
}
fwrite(or_df, file.path(outputDir_Fig, paste0("three_way", sfx, "_decile_OR_cv.csv")))

ex_all <- bind_rows(extreme_records) %>%
  group_by(tag) %>%
  summarise(top_vs_bot = gmean(or_top_vs_bot),
            tvb_lo     = gq(or_top_vs_bot, 0.025),
            tvb_hi     = gq(or_top_vs_bot, 0.975),
            tvb_fail   = sum(!is.finite(or_top_vs_bot)),
            top_vs_mid = gmean(or_top_vs_mid),
            tvm_lo     = gq(or_top_vs_mid, 0.025),
            tvm_hi     = gq(or_top_vs_mid, 0.975),
            .groups = "drop") %>%
  mutate(PRS = setNames(labels, tags)[tag])

cat("\nExtreme-group ORs (geometric mean across resamples):\n")
print(as.data.frame(ex_all), row.names = FALSE, digits = 4)
fwrite(ex_all, file.path(outputDir_Fig, paste0("three_way", sfx, "_extreme_OR_cv.csv")))

message("Done. Outputs in: ", outputDir_Fig)
