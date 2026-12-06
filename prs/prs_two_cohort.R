# ============================================================
# Lung cancer PRS — three SNP sets (ILCCO GWAS / Meta / Replication)
# 1. Build SNP lists for each method
# 2. Subset UKB GDS → PLINK bed/bim/fam per chromosome
# 3. (shell) Run PRSice per chromosome × method
# 4. Combine per-chr scores
# 5. Evaluate on repeated 80/20 splits: AUC ranges, OR/SD, decile ORs
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(magrittr)
  library(data.table); library(here); library(stringr)
  library(ggplot2); library(cowplot); library(ggpubr); library(broom)
  library(pROC); library(SeqArray)
})

here::i_am("prs/prs_two_cohort.R")
source(here::here("config.R"))

codePath <- here::here("SupportingCode")
invisible(lapply(list.files(codePath, "\\.R$", full.names = TRUE), source))

# Paths
outputDir     <- here::here("output")
outputDir_Fig <- file.path(PGS_DIR, "Fig")
dataDir       <- here::here("Data")
geno_dir      <- file.path(PGS_DIR, "data_revised")
score_dir     <- geno_dir
gds_template  <- UKB_GDS_TEMPLATE
pheno_path    <- file.path(geno_dir, "pheno.txt")
cov_path      <- file.path(geno_dir, "cov.txt")

# Resampling settings
N_REPS     <- 100
TRAIN_FRAC <- 0.80
SEED0      <- 20250518

# ============================================================
# 1. SNP sets for the three methods
# ============================================================
three_Z <- fread(here::here(dataDir, "lc_overall_three.txt"))
tempNew <- fread(file.path(outputDir, "two_rep_overall_aID2_newlfdr.txt"),
                 header = TRUE, data.table = FALSE)

tempDat <- three_Z %>%
  mutate(origIdx = seq_len(n()),
         newLfdr = tempNew$x) %>%
  arrange(newLfdr) %>%
  mutate(cumNew = cummean(newLfdr),
         rejNew = as.integer(cumNew < 0.1)) %>%
  arrange(origIdx)

# IMPORTANT:
# UKB is the target/evaluation cohort only. To avoid weight and p-value leakage,
# all three PRSs use ILCCO effect alleles, effect sizes, and p-values.
# PRSice will still apply the requested P < 0.05 threshold.
required_ilcco_cols <- c("A1_ILCCO", "A2_ILCCO", "Beta_ILCCO", "pILCCO")
missing_ilcco_cols <- setdiff(required_ilcco_cols, names(tempDat))
if (length(missing_ilcco_cols) > 0) {
  stop("Missing required ILCCO columns: ",
       paste(missing_ilcco_cols, collapse = ", "))
}

make_ilcco_base <- function(dat) {
  dat %>%
    transmute(
      SNP  = RS,
      CHR  = chrom,
      BP   = pos,
      A1   = A1_ILCCO,
      A2   = A2_ILCCO,
      BETA = Beta_ILCCO,
      P    = pILCCO
    ) %>%
    filter(
      !is.na(SNP), !is.na(CHR), !is.na(BP),
      !is.na(A1), !is.na(A2),
      is.finite(BETA), is.finite(P),
      P >= 0, P <= 1
    ) %>%
    distinct(SNP, .keep_all = TRUE)
}

rep_SNPs <- tempDat %>%
  filter(rejNew == 1) %>%
  make_ilcco_base()

gwas_SNPs <- tempDat %>%
  filter(pILCCO < 5e-8) %>%
  make_ilcco_base()

calc_neff <- function(n_case, n_ctrl) 4 / (1 / n_case + 1 / n_ctrl)
N_ILCCO <- calc_neff(29266, 56450); N_MVP <- calc_neff(10398, 62708)
w1 <- sqrt(N_ILCCO); w2 <- sqrt(N_MVP)

meta_SNPs <- three_Z %>%
  mutate(
    Z_meta = (zILCCO * w1 + zMVP * w2) / sqrt(w1^2 + w2^2),
    P_meta = 2 * pnorm(abs(Z_meta), lower.tail = FALSE)
  ) %>%
  filter(P_meta < 5e-8) %>%
  make_ilcco_base()

snp_sets <- list(
  gwas = list(tag = "gwas", label = "GWAS-significant PRS",  snps = gwas_SNPs),
  meta = list(tag = "meta", label = "Meta-analysis PRS",     snps = meta_SNPs),
  rep  = list(tag = "rep",  label = "Replication-based PRS", snps = rep_SNPs)
)
# Write PRSice base files. These retain ILCCO P values because PRSice
# is intentionally run at Pt_0.05.
base_input_counts <- bind_rows(lapply(snp_sets, function(s) {
  message(sprintf("%-25s : %d input SNPs across %d chromosomes",
                  s$label, nrow(s$snps), dplyr::n_distinct(s$snps$CHR)))
  fwrite(
    s$snps,
    file.path(geno_dir, paste0("base_", s$tag, ".txt")),
    sep = "\t",
    quote = FALSE
  )
  tibble(
    tag = s$tag,
    Method = s$label,
    N_selected_before_PRSice = nrow(s$snps),
    N_with_ILCCO_P_lt_0.05 = sum(s$snps$P < 0.05, na.rm = TRUE)
  )
}))
fwrite(
  base_input_counts,
  file.path(outputDir_Fig, "two_way_PRS_base_input_counts.csv")
)

# ============================================================
# 2. GDS → PLINK BED
# ============================================================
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

# for (s in snp_sets) {
#   for (chr in sort(unique(s$snps$CHR))) {
#     export_chr_bed(chr, s$snps,
#                    file.path(geno_dir, sprintf("%s_ukb_chr%s_filtered", s$tag, chr)),
#                    white_id$eid)
#   }
# }

# ============================================================
# 3. PRSice (shell) — see run_prsice_two_cohort.sh
# ============================================================

# ============================================================
# 4. Combine per-chromosome PRS into a single wide table
# ============================================================
combine_chr_scores <- function(
    tag,
    expected_chr = NULL,
    allow_missing_chr = integer(0),
    pattern_template = "^%s_prs_chr[0-9]+_r2\\.all_score$"
) {
  files <- list.files(
    score_dir,
    pattern = sprintf(pattern_template, tag),
    full.names = TRUE
  )
  if (length(files) == 0) stop("No PRS files found for tag: ", tag)
  
  # FIX: the shell script deliberately continues past per-chromosome
  # failures, so a missing chromosome would otherwise be summed over
  # silently and produce a score built on fewer chromosomes than its
  # comparators. Fail loudly instead.
  found_chr <- as.integer(sub(".*_chr([0-9]+)_r2\\.all_score$", "\\1",
                              basename(files)))
  if (!is.null(expected_chr)) {
    missing_chr <- setdiff(expected_chr, found_chr)
    waived_chr  <- intersect(missing_chr, allow_missing_chr)
    missing_chr <- setdiff(missing_chr, allow_missing_chr)
    if (length(waived_chr) > 0) {
      message(sprintf(
        "%-5s : chromosome(s) %s waived — audited zero-variant contribution",
        tag, paste(sort(waived_chr), collapse = ", ")))
    }
    if (length(missing_chr) > 0) {
      stop("Tag '", tag, "': missing PRS output for chromosome(s) ",
           paste(sort(missing_chr), collapse = ", "),
           ". The three PRSs would not be comparable. ",
           "Check the corresponding *_prs_chr*_r2.log files, and only add a ",
           "chromosome to ALLOW_MISSING_CHR after confirming from the log ",
           "that zero variants legitimately remained.")
    }
  }
  message(sprintf("%-5s : combining %d chromosomes (%s)",
                  tag, length(files), paste(sort(found_chr), collapse = ",")))
  
  score_list <- lapply(files, function(f) {
    d <- fread(f)
    
    # FIX: do not rename columns 1:2 blindly. With --ignore-fid some PRSice
    # builds emit only IID, in which case the old code renamed the score
    # column to "IID" and destroyed it.
    if (identical(toupper(names(d)[1:2]), c("FID", "IID"))) {
      setnames(d, 1:2, c("FID", "IID"))
    } else if (toupper(names(d)[1]) == "IID") {
      d[, FID := get(names(d)[1])]
      setnames(d, names(d)[1], "IID")
      setcolorder(d, c("FID", "IID", setdiff(names(d), c("FID", "IID"))))
    } else {
      stop("Unexpected header in ", basename(f), ": ",
           paste(names(d)[1:min(3, ncol(d))], collapse = ", "),
           ". Expected FID/IID or IID as the leading column(s).")
    }
    
    score_cols <- setdiff(names(d), c("FID", "IID"))
    for (nm in score_cols) {
      d[[nm]] <- as.numeric(d[[nm]])
    }
    
    if (anyDuplicated(d$IID)) {
      stop("Duplicated IID in ", basename(f))
    }
    if (anyNA(d[, ..score_cols])) {
      stop(
        "Missing PRS value found in ", basename(f),
        ". Do not replace missing chromosome scores with zero."
      )
    }
    d
  })
  
  reference_iids <- sort(score_list[[1]]$IID)
  for (j in seq_along(score_list)) {
    if (!identical(reference_iids, sort(score_list[[j]]$IID))) {
      stop(
        "IID mismatch across chromosome score files. Problem file: ",
        basename(files[j])
      )
    }
  }
  
  # PRSice shell script explicitly uses --score sum.
  # Therefore chromosome-specific scores can be added directly.
  dt <- score_list[[1]]
  for (j in 2:length(score_list)) {
    d <- score_list[[j]]
    dt <- merge(
      dt, d,
      by = c("FID", "IID"),
      all = FALSE,
      suffixes = c("", ".new")
    )
    
    new_cols <- grep("\\.new$", names(dt), value = TRUE)
    for (new_nm in new_cols) {
      old_nm <- sub("\\.new$", "", new_nm)
      if (!old_nm %in% names(dt)) {
        setnames(dt, new_nm, old_nm)
      } else {
        dt[[old_nm]] <- dt[[old_nm]] + dt[[new_nm]]
        dt[[new_nm]] <- NULL
      }
    }
  }
  dt
}

pull_prs <- function(dt, tag, thresh = "Pt_0.05") {
  if (!thresh %in% names(dt)) {
    stop("Threshold column ", thresh, " was not found for ", tag)
  }
  out <- dt[, .(IID, score = as.numeric(get(thresh)))]
  if (any(!is.finite(out$score))) {
    stop("Non-finite Pt_0.05 score found for ", tag)
  }
  setnames(out, "score", paste0(tag, "_PRS"))
  out
}

# Read the actual number of SNPs contributing to Pt_0.05 from PRSice
# per-chromosome .summary files. PRSice versions differ slightly in
# capitalization, so the parser accepts common column-name variants.
count_prsice_snps <- function(tag, threshold = 0.05) {
  files <- list.files(
    score_dir,
    pattern = sprintf("^%s_prs_chr[0-9]+_r2\\.summary$", tag),
    full.names = TRUE
  )
  if (length(files) == 0) {
    warning("No PRSice .summary files found for ", tag,
            "; final SNP count will be NA.")
    return(NA_integer_)
  }
  
  counts <- vapply(files, function(f) {
    d <- fread(f)
    
    threshold_col <- intersect(
      c("Threshold", "threshold", "P_Threshold", "P.threshold"),
      names(d)
    )[1]
    nsnp_col <- intersect(
      c("Num_SNP", "Num.SNP", "N_SNP", "NSNP", "SNP"),
      names(d)
    )[1]
    
    if (is.na(threshold_col) || is.na(nsnp_col)) {
      warning("Cannot identify threshold/SNP-count columns in ", basename(f))
      return(NA_real_)
    }
    
    threshold_value <- suppressWarnings(as.numeric(d[[threshold_col]]))
    row_id <- which.min(abs(threshold_value - threshold))
    if (!length(row_id) || !is.finite(threshold_value[row_id]) ||
        abs(threshold_value[row_id] - threshold) > 1e-10) {
      warning("Pt_", threshold, " not found in ", basename(f))
      return(NA_real_)
    }
    
    as.numeric(d[[nsnp_col]][row_id])
  }, numeric(1))
  
  if (anyNA(counts)) return(NA_integer_)
  as.integer(sum(counts))
}

tags <- vapply(snp_sets, `[[`, "", "tag")
actual_prsice_counts <- setNames(
  vapply(tags <- vapply(snp_sets, `[[`, "", "tag"),
         count_prsice_snps, integer(1)),
  tags
)

ph  <- fread(pheno_path)[, .(FID, IID, Phenotype)]
cov <- fread(cov_path)

# Chromosomes allowed to be absent from a tag's PRS output.
# Each entry must be verified in the PRSice .log before being added here.
#
#   meta chr4 : base_meta.txt contains exactly 1 chr4 variant; it is
#               strand-ambiguous and excluded by PRSice, leaving
#               "0 variant(s) included / Error: No vairant remained!".
#               A genuine zero contribution — adding 0 does not affect
#               comparability across the three PRSs.
#   rep chr6  : base_rep.txt contains exactly 1 chr6 variant; no bed/bim/fam
#               was produced by export_chr_bed, so PRSice never ran for this
#               chromosome. A genuine zero contribution (1 of 478 variants).
#               NOTE: gwas and meta both produced chr6 output normally.
ALLOW_MISSING_CHR <- list(
  gwas = integer(0),
  meta = 4L,
  rep  = 6L
)

prs_list <- lapply(snp_sets, function(s) {
  # FIX: expected chromosomes come from the SNP set itself, so a chromosome
  # that failed in PRSice is caught rather than silently dropped.
  pull_prs(
    combine_chr_scores(
      s$tag,
      expected_chr      = sort(unique(as.integer(s$snps$CHR))),
      allow_missing_chr = if (is.null(ALLOW_MISSING_CHR[[s$tag]]))
        integer(0) else ALLOW_MISSING_CHR[[s$tag]]
    ),
    s$tag
  )
})
prs_wide <- Reduce(function(a, b) merge(a, b, by = "IID", all = FALSE), prs_list)

final <- prs_wide %>%
  inner_join(ph,  by = "IID") %>%
  inner_join(cov, by = "IID") %>%
  as.data.frame()

# Keep complete cases on all evaluation columns
prs_cols <- paste0(vapply(snp_sets, `[[`, "", "tag"), "_PRS")
need <- c("Phenotype", "age", "sex", paste0("PC", 1:10), prs_cols)
final <- final[complete.cases(final[, need]), ]
final$Phenotype <- as.integer(final$Phenotype)
if (!is.numeric(final$sex)) final$sex <- factor(final$sex)

cat(sprintf("Evaluation set: N = %d (cases = %d, controls = %d)\n",
            nrow(final), sum(final$Phenotype == 1), sum(final$Phenotype == 0)))

# ============================================================
# 5. Repeated 80/20 split evaluation
# ============================================================
covar_terms <- c("age", "sex", paste0("PC", 1:10))
f_base <- as.formula(paste("Phenotype ~", paste(covar_terms, collapse = " + ")))

# z-score on TRAIN only, apply same mean/sd to TEST
zscore_train_test <- function(train_vec, test_vec) {
  mu <- mean(train_vec, na.rm = TRUE); sg <- sd(train_vec, na.rm = TRUE)
  if (!is.finite(sg) || sg == 0) sg <- 1
  list(train = (train_vec - mu) / sg, test = (test_vec - mu) / sg)
}

# Stratified split index by Phenotype to keep case prevalence stable
stratified_split <- function(y, train_frac, seed) {
  set.seed(seed)
  idx <- seq_along(y)
  i1  <- idx[y == 1]; i0 <- idx[y == 0]
  s1  <- sample(i1, floor(length(i1) * train_frac))
  s0  <- sample(i0, floor(length(i0) * train_frac))
  list(train = sort(c(s1, s0)), test = sort(setdiff(idx, c(s1, s0))))
}

tags   <- vapply(snp_sets, `[[`, "", "tag")
labels <- vapply(snp_sets, `[[`, "", "label")

# Storage
auc_mat   <- matrix(NA_real_, nrow = N_REPS, ncol = length(tags) + 1,
                    dimnames = list(NULL, c("base", tags)))
log_or_mat <- matrix(NA_real_, nrow = N_REPS, ncol = length(tags),
                     dimnames = list(NULL, tags))
delong_p_base <- matrix(NA_real_, nrow = N_REPS, ncol = length(tags),
                        dimnames = list(NULL, tags))

pair_defs <- list(
  rep_vs_meta  = c("rep", "meta"),
  rep_vs_gwas  = c("rep", "gwas"),
  meta_vs_gwas = c("meta", "gwas")
)
delong_p_pair <- matrix(
  NA_real_,
  nrow = N_REPS,
  ncol = length(pair_defs),
  dimnames = list(NULL, names(pair_defs))
)
auc_diff_pair <- matrix(
  NA_real_,
  nrow = N_REPS,
  ncol = length(pair_defs),
  dimnames = list(NULL, names(pair_defs))
)
decile_records <- vector("list", N_REPS)

for (r in seq_len(N_REPS)) {
  spl <- stratified_split(final$Phenotype, TRAIN_FRAC, SEED0 + r)
  tr  <- final[spl$train, , drop = FALSE]
  te  <- final[spl$test,  , drop = FALSE]
  
  # z-score every PRS using TRAIN moments
  for (tg in tags) {
    col <- paste0(tg, "_PRS")
    z   <- zscore_train_test(tr[[col]], te[[col]])
    tr[[paste0(col, "_z")]] <- z$train
    te[[paste0(col, "_z")]] <- z$test
  }
  
  # base model (covariates only)
  m_base   <- glm(f_base, data = tr, family = binomial())
  p_te     <- predict(m_base, newdata = te, type = "response")
  # FIX: pin levels and direction. With direction = "auto" pROC silently
  # flips and reports 1 - AUC whenever the empirical AUC falls below 0.5.
  roc_base <- roc(te$Phenotype, p_te, quiet = TRUE,
                  levels = c(0, 1), direction = "<")
  auc_mat[r, "base"] <- as.numeric(auc(roc_base))
  
  rocs_full <- list()
  for (tg in tags) {
    z_col  <- paste0(tg, "_PRS_z")
    m_full <- glm(update(f_base, as.formula(paste(". ~ . +", z_col))),
                  data = tr, family = binomial())
    p_te_f <- predict(m_full, newdata = te, type = "response")
    roc_f  <- roc(te$Phenotype, p_te_f, quiet = TRUE,
                  levels = c(0, 1), direction = "<")
    auc_mat[r, tg] <- as.numeric(auc(roc_f))
    log_or_mat[r, tg] <- unname(coef(m_full)[z_col])
    rocs_full[[tg]] <- roc_f
  }
  
  # DeLong tests on the same held-out test subjects
  for (tg in tags) {
    delong_p_base[r, tg] <- roc.test(
      rocs_full[[tg]], roc_base,
      method = "delong", paired = TRUE
    )$p.value
  }
  
  # Direct PRS-vs-PRS comparisons (these address the manuscript comparison)
  for (nm in names(pair_defs)) {
    pair <- pair_defs[[nm]]
    delong_p_pair[r, nm] <- roc.test(
      rocs_full[[pair[1]]], rocs_full[[pair[2]]],
      method = "delong", paired = TRUE
    )$p.value
    auc_diff_pair[r, nm] <- auc_mat[r, pair[1]] - auc_mat[r, pair[2]]
  }
  
  
  # decile ORs on TEST
  per_rep <- lapply(tags, function(tg) {
    z_col   <- paste0(tg, "_PRS_z")
    te$decile <- ntile(te[[z_col]], 10)
    fml <- as.formula(paste("Phenotype ~ factor(decile) +",
                            paste(covar_terms, collapse = " + ")))
    fit <- glm(fml, data = te, family = binomial())
    td  <- tidy(fit, conf.int = TRUE, exponentiate = TRUE)
    or_tbl <- td %>%
      filter(grepl("^factor\\(decile\\)", term)) %>%
      transmute(decile = as.integer(gsub("factor\\(decile\\)", "", term)),
                or = estimate, lo = conf.low, hi = conf.high) %>%
      bind_rows(tibble(decile = 1L, or = 1, lo = 1, hi = 1)) %>%
      mutate(tag = tg, rep = r)
    prev <- te %>%
      mutate(decile = ntile(.data[[z_col]], 10)) %>%
      group_by(decile) %>%
      summarise(n = n(),
                cases = sum(Phenotype == 1),
                prev = cases / n, .groups = "drop") %>%
      mutate(tag = tg, rep = r)
    list(or = or_tbl, prev = prev)
  })
  decile_records[[r]] <- list(
    or   = bind_rows(lapply(per_rep, `[[`, "or")),
    prev = bind_rows(lapply(per_rep, `[[`, "prev"))
  )
  
  if (r %% 10 == 0) message("rep ", r, "/", N_REPS, " done")
}

# ============================================================
# 6. Summarize across reps
# ============================================================
empirical_range <- function(x) {
  quantile(x, c(0.025, 0.5, 0.975), na.rm = TRUE)
}

summary_tab <- data.frame(
  Method = c("Covariates only", labels),
  N_SNPs_selected = c(
    NA_integer_,
    vapply(snp_sets, function(s) nrow(s$snps), integer(1))
  ),
  N_SNPs_in_Pt_0.05_score = c(
    NA_integer_,
    unname(actual_prsice_counts[tags])
  ),
  AUC_mean = c(
    mean(auc_mat[, "base"], na.rm = TRUE),
    vapply(tags, function(tg) mean(auc_mat[, tg], na.rm = TRUE), numeric(1))
  ),
  AUC_P2.5 = c(
    empirical_range(auc_mat[, "base"])[1],
    vapply(tags, function(tg) empirical_range(auc_mat[, tg])[1], numeric(1))
  ),
  AUC_P97.5 = c(
    empirical_range(auc_mat[, "base"])[3],
    vapply(tags, function(tg) empirical_range(auc_mat[, tg])[3], numeric(1))
  ),
  Delta_AUC_mean = c(
    0,
    vapply(
      tags,
      function(tg) mean(auc_mat[, tg] - auc_mat[, "base"], na.rm = TRUE),
      numeric(1)
    )
  ),
  OR_per_SD_geometric_mean = c(
    NA_real_,
    vapply(
      tags,
      function(tg) exp(mean(log_or_mat[, tg], na.rm = TRUE)),
      numeric(1)
    )
  ),
  OR_P2.5 = c(
    NA_real_,
    vapply(
      tags,
      function(tg) exp(quantile(log_or_mat[, tg], 0.025, na.rm = TRUE)),
      numeric(1)
    )
  ),
  OR_P97.5 = c(
    NA_real_,
    vapply(
      tags,
      function(tg) exp(quantile(log_or_mat[, tg], 0.975, na.rm = TRUE)),
      numeric(1)
    )
  ),
  N_OR_failed = c(
    NA_integer_,
    vapply(tags, function(tg) sum(!is.finite(log_or_mat[, tg])), integer(1))
  ),
  row.names = NULL
)

print(summary_tab, row.names = FALSE, digits = 4)
fwrite(
  summary_tab,
  file.path(outputDir_Fig, "two_way_AUC_summary_cv.csv")
)

cat(
  "\nNOTE: AUC_P2.5 and AUC_P97.5 are empirical percentiles across\n",
  "overlapping repeated train/test splits; they are not population 95% CIs.\n",
  sep = ""
)

# PRS vs covariates-only
delong_base_summary <- data.frame(
  Comparison = paste(tags, "vs base"),
  Median_p = apply(delong_p_base, 2, median, na.rm = TRUE),
  Fraction_p_lt_0.05 = apply(
    delong_p_base, 2, function(x) mean(x < 0.05, na.rm = TRUE)
  ),
  row.names = NULL
)
fwrite(
  delong_base_summary,
  file.path(outputDir_Fig, "two_way_DeLong_PRS_vs_base.csv")
)

# Direct PRS-vs-PRS comparisons
pairwise_auc_summary <- data.frame(
  Comparison = names(pair_defs),
  Mean_AUC_difference = colMeans(auc_diff_pair, na.rm = TRUE),
  AUC_difference_P2.5 = apply(
    auc_diff_pair, 2, quantile, probs = 0.025, na.rm = TRUE
  ),
  AUC_difference_P97.5 = apply(
    auc_diff_pair, 2, quantile, probs = 0.975, na.rm = TRUE
  ),
  Median_DeLong_p = apply(delong_p_pair, 2, median, na.rm = TRUE),
  Fraction_DeLong_p_lt_0.05 = apply(
    delong_p_pair, 2, function(x) mean(x < 0.05, na.rm = TRUE)
  ),
  row.names = NULL
)
print(pairwise_auc_summary, row.names = FALSE, digits = 4)
fwrite(
  pairwise_auc_summary,
  file.path(outputDir_Fig, "two_way_pairwise_AUC_comparisons.csv")
)

# Pool decile records and summarize ORs on the log scale.
or_all <- bind_rows(lapply(decile_records, `[[`, "or"))

or_df <- or_all %>%
  mutate(
    valid_or = is.finite(or) & or > 0,
    log_or = if_else(valid_or, log(or), NA_real_)
  ) %>%
  group_by(tag, decile) %>%
  summarise(
    n_reps = n(),
    n_fail = sum(!valid_or),
    or = exp(mean(log_or, na.rm = TRUE)),
    lo = exp(quantile(log_or, 0.025, na.rm = TRUE)),
    hi = exp(quantile(log_or, 0.975, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(
    PRS = factor(setNames(labels, tags)[tag], levels = labels)
  )

fwrite(
  or_df,
  file.path(outputDir_Fig, "two_way_decile_OR_cv.csv")
)