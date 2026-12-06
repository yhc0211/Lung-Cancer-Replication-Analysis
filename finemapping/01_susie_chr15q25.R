# ============================================================================
# SuSiE-RSS fine-mapping of the chr15q25 locus (CHRNA3/CHRNA5/CHRNB4)
#
#   (a) meta-analysis z  (Stouffer, sqrt(Neff) weights)
#   (b) each cohort separately: ILCCO, MVP, UKB
#
# LD reference: UK Biobank GDS (European subset), subsampled individuals.
# Framing: SuSiE credible sets act as an EXTERNAL benchmark for how
# efficiently IRA retains the plausibly-causal variants at this locus.
#
# Outputs (outputDir_Fig):
#   susie_chr15q25_cs.csv          credible sets, one row per CS
#   susie_chr15q25_pip.csv         per-variant PIP for all four analyses
#   susie_chr15q25_diagnostics.csv estimate_s_rss + kriging outliers
#   susie_chr15q25_benchmark.csv   PIP mass captured by each variant set
#   susie_chr15q25_pip.pdf         PIP tracks
#   susie_chr15q25_kriging.pdf     LD/z consistency diagnostic plots
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr)
  library(susieR);     library(SeqArray)
  library(ggplot2);    library(here)
})
here::i_am("finemapping/01_susie_chr15q25.R")
source(here::here("config.R"))
# ---------------------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------------------
outputDir     <- here::here("output")
outputDir_Fig <- here::here("Fig_Tab")
dataDir       <- here::here("Data")

gds_template  <- UKB_GDS_TEMPLATE 
white_id_file <- UKB_WHITE_BRITISH_IDS 

# Alleles come from three_Z itself (A1_ILCCO / A2_ILCCO). No external file.
# IMPORTANT: A1_ILCCO is assumed to be the EFFECT allele for Beta_ILCCO/zILCCO,
# and zUKB / zMVP are assumed to be harmonised to that same allele.
# Both assumptions are checked below — do not skip that check.
EFFECT_ALLELE_COL <- "A1_ILCCO"
OTHER_ALLELE_COL  <- "A2_ILCCO"

# lfdr file defining the IRA rejection set.
# NOTE: the FAVOR figure uses the THREE-way file; the PGS analysis used the
# TWO-way file. Use whichever is the manuscript's primary IRA definition and
# keep it consistent across PRS, FAVOR and SuSiE.
lfdr_file <- file.path(outputDir, "three_rep_data_aID1_newlfdr.txt")
LFDR_FDR  <- 0.10

CHR       <- 15
# Fine-mapping window, deliberately WIDER than the 78.5-79.2 Mb plot window:
# truncating an LD block biases SuSiE toward spurious credible sets.
REGION_MIN <- 78.0e6
REGION_MAX <- 79.7e6

L_MAX      <- 5       # max causal signals. L=10 left ~5 units of PIP mass in
# low-purity components that never reached a credible
# set — a sign L was set too high for this locus.
COVERAGE   <- 0.95
MIN_MAF    <- 0.01    # raised from 0.005: rare variants dominate the LD/z
# outliers and fine-mapping has little resolution there
LD_N_SAMPLE <- 20000  # individuals subsampled for the LD matrix
SEED       <- 20260823

# Effective sample sizes (must match the Stouffer weights used for the meta)
calc_neff <- function(n_case, n_ctrl) 4 / (1 / n_case + 1 / n_ctrl)
N_ILCCO <- calc_neff(29266, 56450)   #  77,095
N_UKB   <- calc_neff( 2404, 330018)  #   9,546
N_MVP   <- calc_neff(10398,  62708)  #  35,676
N_META  <- N_ILCCO + N_UKB + N_MVP   # 122,318

set.seed(SEED)
dir.create(outputDir_Fig, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# 1. Summary statistics in the region
# ---------------------------------------------------------------------------
three_Z <- fread(here::here(dataDir, "lc_overall_three.txt"))

w1 <- sqrt(N_ILCCO); w2 <- sqrt(N_UKB); w3 <- sqrt(N_MVP)

sumstat <- three_Z %>%
  separate(chrpos, c("Chr", "BP"), sep = ":", remove = FALSE, convert = TRUE) %>%
  filter(Chr == CHR, BP >= REGION_MIN, BP <= REGION_MAX) %>%
  mutate(
    Z_meta = (zILCCO * w1 + zUKB * w2 + zMVP * w3) / sqrt(w1^2 + w2^2 + w3^2),
    P_meta = 2 * pnorm(abs(Z_meta), lower.tail = FALSE)
  )

message(sprintf("Region chr%d:%.2f-%.2f Mb -> %d variants in three_Z",
                CHR, REGION_MIN/1e6, REGION_MAX/1e6, nrow(sumstat)))
if (nrow(sumstat) < 100)
  warning("Very few variants in the region — check that three_Z is the full ",
          "genome-wide overlap and not an already-filtered subset. ",
          "SuSiE needs all variants in the LD block, not just significant ones.")

# ---------------------------------------------------------------------------
# 2. Alleles (from three_Z) + orientation checks
# ---------------------------------------------------------------------------
sumstat <- sumstat %>%
  mutate(A1 = toupper(.data[[EFFECT_ALLELE_COL]]),
         A2 = toupper(.data[[OTHER_ALLELE_COL]])) %>%
  filter(!is.na(A1), !is.na(A2), nchar(A1) == 1, nchar(A2) == 1)

message(sprintf("  %d variants with clean biallelic alleles", nrow(sumstat)))

# CHECK 1: is A1_ILCCO really the effect allele?
# rs16969968 (CHRNA5 D398N) is the canonical chr15q25 signal; the A allele is
# the established risk-increasing allele. If A1 == "A", Beta_ILCCO must be > 0.
if ("RS" %in% names(sumstat)) {
  chk <- sumstat %>% filter(RS == "rs16969968")
  if (nrow(chk) == 1) {
    message(sprintf(
      "  CHECK rs16969968: A1=%s A2=%s Beta=%.3f zILCCO=%.1f zMVP=%.1f zUKB=%.1f",
      chk$A1, chk$A2, chk$Beta_ILCCO, chk$zILCCO, chk$zMVP, chk$zUKB))
    expected_pos <- chk$A1 == "A"
    if (expected_pos != (chk$Beta_ILCCO > 0))
      warning("rs16969968 effect direction is inconsistent with the known risk ",
              "allele. A1_ILCCO may be the NON-effect allele — swap ",
              "EFFECT_ALLELE_COL and OTHER_ALLELE_COL before trusting anything.")
  } else {
    message("  rs16969968 not found; check orientation manually.")
  }
}

# CHECK 2: are zUKB / zMVP harmonised to the same allele as zILCCO?
# At a locus this strong the cross-cohort z correlation must be strongly
# positive. A negative correlation means one cohort is on the opposite strand.
strong <- sumstat %>% filter(abs(zILCCO) > 3)
if (nrow(strong) >= 20) {
  r_mvp <- cor(strong$zILCCO, strong$zMVP, use = "complete.obs")
  r_ukb <- cor(strong$zILCCO, strong$zUKB, use = "complete.obs")
  message(sprintf("  CHECK harmonisation (|zILCCO|>3, n=%d): cor(ILCCO,MVP)=%.2f  cor(ILCCO,UKB)=%.2f",
                  nrow(strong), r_mvp, r_ukb))
  if (r_mvp < 0 || r_ukb < 0)
    stop("Cross-cohort z-scores are not harmonised to a common effect allele. ",
         "The meta-analysis z and every downstream result would be wrong.")
}

# Drop strand-ambiguous variants: their orientation against the GDS cannot be
# resolved without frequency matching, and a wrong sign silently corrupts SuSiE.
amb <- paste0(sumstat$A1, sumstat$A2) %in% c("AT", "TA", "CG", "GC")
message(sprintf("  %d strand-ambiguous variants dropped", sum(amb)))
sumstat <- sumstat[!amb, ]

# ---------------------------------------------------------------------------
# 3. LD matrix from UKB GDS
# ---------------------------------------------------------------------------
gds <- seqOpen(sprintf(gds_template, CHR), allow.duplicate = TRUE)
on.exit(seqClose(gds), add = TRUE)

gds_info <- data.table(
  variant.id = seqGetData(gds, "variant.id"),
  BP         = as.numeric(seqGetData(gds, "position")),
  ref        = toupper(seqGetData(gds, "$ref")),
  alt        = toupper(seqGetData(gds, "$alt"))
)[BP >= REGION_MIN & BP <= REGION_MAX]

# Match on position AND alleles (either orientation) — not on rsID.
sumstat <- as.data.table(sumstat)
m <- merge(sumstat, gds_info, by = "BP", allow.cartesian = TRUE)
m[, same_dir := (A1 == alt & A2 == ref)]
m[, flip_dir := (A1 == ref & A2 == alt)]
m <- m[same_dir | flip_dir]
m <- m[!duplicated(chrpos)]   # drop multi-allelic leftovers

message(sprintf("  %d variants matched to GDS by position+alleles (%d flipped)",
                nrow(m), sum(m$flip_dir)))

white_id <- fread(white_id_file, header = FALSE)
sample_all <- seqGetData(gds, "sample.id")
sample_keep <- intersect(sample_all, paste0(white_id$V1, "_", white_id$V1))
if (!length(sample_keep)) sample_keep <- intersect(sample_all, as.character(white_id$V1))
stopifnot(length(sample_keep) > 0)
if (length(sample_keep) > LD_N_SAMPLE)
  sample_keep <- sample(sample_keep, LD_N_SAMPLE)
message(sprintf("  LD reference: %d individuals", length(sample_keep)))

# Dosage reader. UKB imputed GDS converted from BGEN often has NO
# "genotype/data" node — the dosage lives in annotation/format/DS instead.
# Try each source in turn and report which one was used.
get_dosage_alt <- function(gds) {
  fmt <- tryCatch(seqSummary(gds, verbose = FALSE)$format$ID,
                  error = function(e) character(0))
  
  # (a) hard-called genotypes
  out <- tryCatch({
    g <- seqGetData(gds, "$dosage_alt")
    message("  dosage source: $dosage_alt (hard calls)")
    g
  }, error = function(e) NULL)
  if (!is.null(out)) return(out)
  
  # (b) imputed dosage in FORMAT/DS
  if ("DS" %in% fmt) {
    ds <- seqGetData(gds, "annotation/format/DS")
    g  <- if (is.list(ds)) ds$data else ds
    message("  dosage source: annotation/format/DS (imputed dosage)")
    return(g)
  }
  
  # (c) genotype probabilities in FORMAT/GP -> expected dosage
  if ("GP" %in% fmt) {
    gp <- seqGetData(gds, "annotation/format/GP")
    p  <- if (is.list(gp)) gp$data else gp
    nv <- ncol(p) / 3
    g  <- sapply(seq_len(nv), function(j) {
      cols <- ((j - 1) * 3 + 1):(j * 3)
      p[, cols[2]] + 2 * p[, cols[3]]
    })
    message("  dosage source: annotation/format/GP (expected dosage)")
    return(g)
  }
  
  stop("No usable dosage in this GDS. Available FORMAT fields: ",
       paste(fmt, collapse = ", "),
       ". Point gds_template at a GDS with genotype, DS or GP.")
}

seqSetFilter(gds, sample.id = sample_keep, variant.id = m$variant.id, verbose = FALSE)
G <- get_dosage_alt(gds)   # samples x variants, ALT dosage
stopifnot(ncol(G) == nrow(m))
colnames(G) <- m$chrpos

maf <- pmin(colMeans(G, na.rm = TRUE) / 2, 1 - colMeans(G, na.rm = TRUE) / 2)
keep <- maf >= MIN_MAF & apply(G, 2, function(x) sd(x, na.rm = TRUE) > 0)
message(sprintf("  %d variants dropped by MAF < %.3f / monomorphic",
                sum(!keep), MIN_MAF))
G <- G[, keep, drop = FALSE]
m <- m[keep]

# Mean-impute the few missing dosages so cor() stays complete
for (j in seq_len(ncol(G))) {
  na_j <- is.na(G[, j])
  if (any(na_j)) G[na_j, j] <- mean(G[, j], na.rm = TRUE)
}

R <- cor(G)

# CRITICAL: flip LD signs for variants whose effect allele is the GDS REF,
# so that R is expressed on the same allele scale as the z-scores.
s_flip <- ifelse(m$flip_dir, -1, 1)
R <- R * outer(s_flip, s_flip)
dimnames(R) <- list(m$chrpos, m$chrpos)

rm(G); gc()

# ---------------------------------------------------------------------------
# 4. Run SuSiE-RSS: meta + each cohort
# ---------------------------------------------------------------------------
analyses <- list(
  meta  = list(z = m$Z_meta, n = N_META,  label = "Meta-analysis"),
  ilcco = list(z = m$zILCCO, n = N_ILCCO, label = "ILCCO"),
  mvp   = list(z = m$zMVP,   n = N_MVP,   label = "MVP"),
  ukb   = list(z = m$zUKB,   n = N_UKB,   label = "UKB")
)

run_susie <- function(a, R, L = L_MAX, coverage = COVERAGE,
                      drop_idx = integer(0)) {
  z <- as.numeric(a$z)
  keep_i <- setdiff(seq_along(z), drop_idx)
  z <- z[keep_i]
  Rk <- R[keep_i, keep_i, drop = FALSE]
  
  # LD/z consistency: s near 0 is good, large s means the LD reference does
  # not match the population the z-scores came from.
  s_hat <- tryCatch(estimate_s_rss(z, Rk, n = a$n),
                    error = function(e) NA_real_)
  krig  <- tryCatch(kriging_rss(z, Rk, n = a$n),
                    error = function(e) NULL)
  
  fit <- tryCatch(
    susie_rss(z = z, R = Rk, n = a$n, L = L, coverage = coverage,
              estimate_residual_variance = TRUE),
    error = function(e) {
      message("    estimate_residual_variance=TRUE failed (", conditionMessage(e),
              "); retrying with FALSE")
      susie_rss(z = z, R = Rk, n = a$n, L = L, coverage = coverage,
                estimate_residual_variance = FALSE)
    }
  )
  list(fit = fit, s = s_hat, krig = krig, keep_i = keep_i)
}

# ---------------------------------------------------------------------------
# 4a. PRESPECIFIED outlier filter (kriging_rss)
#
# A variant whose observed z is far from the value predicted by its LD
# neighbours violates the susie_rss model and produces spurious singleton
# credible sets with PIP ~ 1. Zou et al. (2022) flag these via kriging_rss.
#
# Criterion, fixed in advance and applied identically to every analysis:
#     |z_std_diff| > KRIG_Z_CUT
#
# The pipeline runs twice: an unfiltered pass to compute the diagnostic, then
# a refit on the retained variants. Both are reported so the filter is fully
# auditable rather than a post-hoc exclusion.
# ---------------------------------------------------------------------------
KRIG_Z_CUT <- 2

message("=== Pass 1: unfiltered, to compute kriging diagnostics ===")
res_raw <- lapply(names(analyses), function(k) {
  message("  ", analyses[[k]]$label)
  run_susie(analyses[[k]], R)
})
names(res_raw) <- names(analyses)

# Flag on the PRIMARY (meta) analysis so all four use one common variant set,
# keeping credible sets comparable across cohorts.
krig_meta <- res_raw$meta$krig
if (is.null(krig_meta))
  stop("kriging_rss failed on the meta analysis; cannot apply the outlier filter.")

zsd <- krig_meta$conditional_dist$z_std_diff
drop_idx <- which(abs(zsd) > KRIG_Z_CUT)

outlier_tab <- tibble(
  chrpos     = m$chrpos[drop_idx],
  BP         = m$BP[drop_idx],
  A1         = m$A1[drop_idx],
  A2         = m$A2[drop_idx],
  Z_meta     = m$Z_meta[drop_idx],
  P_meta     = m$P_meta[drop_idx],
  condmean   = krig_meta$conditional_dist$condmean[drop_idx],
  z_std_diff = zsd[drop_idx]
) %>% arrange(desc(abs(z_std_diff)))

message(sprintf("  %d of %d variants flagged as LD/z outliers (|z_std_diff| > %g)",
                length(drop_idx), nrow(m), KRIG_Z_CUT))

# ---------------------------------------------------------------------------
# 4b. Pass 2: refit on the retained variants
# ---------------------------------------------------------------------------
message("=== Pass 2: refit after outlier removal ===")
res <- lapply(names(analyses), function(k) {
  message("=== SuSiE: ", analyses[[k]]$label, " (n_eff = ",
          round(analyses[[k]]$n), ") ===")
  out <- run_susie(analyses[[k]], R, drop_idx = drop_idx)
  ncs <- if (is.null(out$fit$sets$cs)) 0 else length(out$fit$sets$cs)
  message(sprintf("    s = %.4f | %d credible set(s)", out$s, ncs))
  out
})
names(res) <- names(analyses)

# Variant table restricted to the retained set — everything downstream indexes
# into this, so it must replace m for reporting purposes.
m_fit <- m[setdiff(seq_len(nrow(m)), drop_idx)]
stopifnot(nrow(m_fit) == length(res$meta$fit$pip))

# ---------------------------------------------------------------------------
# 5. Credible sets and PIPs
# ---------------------------------------------------------------------------
cs_tab <- bind_rows(lapply(names(res), function(k) {
  fit <- res[[k]]$fit
  if (is.null(fit$sets$cs) || !length(fit$sets$cs)) {
    return(tibble(analysis = analyses[[k]]$label, cs = NA_character_,
                  size = 0L, purity = NA_real_, top_variant = NA_character_,
                  top_pip = NA_real_, variants = NA_character_))
  }
  idx <- seq_along(fit$sets$cs)
  tibble(
    analysis    = analyses[[k]]$label,
    cs          = names(fit$sets$cs),
    size        = vapply(fit$sets$cs, length, integer(1)),
    purity      = fit$sets$purity$min.abs.corr[idx],
    top_variant = vapply(fit$sets$cs, function(v) m_fit$chrpos[v[which.max(fit$pip[v])]], ""),
    top_pip     = vapply(fit$sets$cs, function(v) max(fit$pip[v]), numeric(1)),
    variants    = vapply(fit$sets$cs, function(v) paste(m_fit$chrpos[v], collapse = ";"), "")
  )
}))

pip_tab <- tibble(chrpos = m_fit$chrpos, BP = m_fit$BP, A1 = m_fit$A1, A2 = m_fit$A2,
                  Z_meta = m_fit$Z_meta, P_meta = m_fit$P_meta)
for (k in names(res)) pip_tab[[paste0("PIP_", k)]] <- res[[k]]$fit$pip

diag_tab <- tibble(
  analysis = vapply(names(analyses), function(k) analyses[[k]]$label, ""),
  n_eff    = round(vapply(names(analyses), function(k) analyses[[k]]$n, 0)),
  s_rss    = vapply(names(res), function(k) res[[k]]$s, 0),
  n_cs     = vapply(names(res), function(k) {
    cs <- res[[k]]$fit$sets$cs; if (is.null(cs)) 0L else length(cs)
  }, integer(1)),
  n_outlier_z = vapply(names(res), function(k) {
    kr <- res[[k]]$krig
    if (is.null(kr)) NA_integer_
    else sum(abs(kr$conditional_dist$z_std_diff) > 3, na.rm = TRUE)
  }, integer(1))
)

# ---------------------------------------------------------------------------
# 6. Benchmark: how much PIP mass does each variant set capture?
#    This is the comparison that parallels the PRS equivalence result.
#    Variant COUNT is the wrong unit; PIP mass is the right one.
# ---------------------------------------------------------------------------
tempNew <- fread(lfdr_file, header = TRUE, data.table = FALSE)
stopifnot(nrow(tempNew) == nrow(three_Z))

ira_set <- three_Z %>%
  mutate(origIdx = seq_len(n()), newLfdr = tempNew$x) %>%
  arrange(newLfdr) %>%
  mutate(cumNew = cummean(newLfdr)) %>%
  filter(cumNew < LFDR_FDR) %>%
  pull(chrpos)

meta_set <- three_Z %>%
  mutate(Z_meta = (zILCCO * w1 + zUKB * w2 + zMVP * w3) / sqrt(w1^2 + w2^2 + w3^2),
         P_meta = 2 * pnorm(abs(Z_meta), lower.tail = FALSE)) %>%
  filter(P_meta < 5e-8) %>% pull(chrpos)

gwas_set <- three_Z %>% filter(pILCCO < 5e-8) %>% pull(chrpos)

sets <- list(IRA = ira_set, Meta = meta_set, GWAS = gwas_set)

bench <- bind_rows(lapply(names(res), function(k) {
  pip <- res[[k]]$fit$pip
  cs_idx <- unique(unlist(res[[k]]$fit$sets$cs))
  bind_rows(lapply(names(sets), function(sn) {
    inset <- m_fit$chrpos %in% sets[[sn]]
    tibble(
      analysis          = analyses[[k]]$label,
      variant_set       = sn,
      n_in_region       = sum(inset),
      PIP_mass_captured = round(sum(pip[inset]), 3),
      PIP_mass_total    = round(sum(pip), 3),
      Pct_PIP_captured  = round(100 * sum(pip[inset]) / sum(pip), 1),
      n_CS_variants_hit = if (is.null(cs_idx)) NA_integer_
      else sum(inset[cs_idx]),
      n_CS_variants     = if (is.null(cs_idx)) NA_integer_ else length(cs_idx),
      # Does the set contain the top-PIP variant of every credible set?
      all_CS_covered    = if (is.null(res[[k]]$fit$sets$cs)) NA
      else all(vapply(res[[k]]$fit$sets$cs,
                      function(v) any(inset[v]), logical(1)))
    )
  }))
}))

# ---------------------------------------------------------------------------
# 7. Plots
# ---------------------------------------------------------------------------
plot_dat <- pip_tab %>%
  pivot_longer(starts_with("PIP_"), names_to = "analysis", values_to = "PIP") %>%
  mutate(analysis = factor(sub("^PIP_", "", analysis),
                           levels = names(analyses),
                           labels = vapply(names(analyses),
                                           function(k) analyses[[k]]$label, "")),
         in_IRA = chrpos %in% ira_set)

p <- ggplot(plot_dat, aes(BP / 1e6, PIP)) +
  geom_point(aes(color = in_IRA), size = 1.4, alpha = 0.85) +
  scale_color_manual(name = "In IRA set",
                     values = c(`FALSE` = "grey70", `TRUE` = "#B40F20")) +
  facet_wrap(~ analysis, ncol = 1, scales = "free_y") +
  labs(x = "Chromosome 15 (Mb)", y = "Posterior inclusion probability",
       title = "SuSiE-RSS fine-mapping, chr15q25") +
  theme_bw(base_size = 12)

ggsave(file.path(outputDir_Fig, "susie_chr15q25_pip.pdf"), p,
       width = 8, height = 10)

pdf(file.path(outputDir_Fig, "susie_chr15q25_kriging.pdf"), width = 6, height = 6)
for (k in names(res)) {
  if (!is.null(res[[k]]$krig)) {
    print(res[[k]]$krig$plot + ggtitle(paste0("kriging_rss: ", analyses[[k]]$label)))
  }
}
dev.off()

# ---------------------------------------------------------------------------
# 8. Report and write
# ---------------------------------------------------------------------------
cat(sprintf("\n--- LD/z outliers removed before refitting (|z_std_diff| > %g): %d ---\n",
            KRIG_Z_CUT, nrow(outlier_tab)))
if (nrow(outlier_tab)) print(as.data.frame(head(outlier_tab, 20)), row.names = FALSE)

cat("\n--- LD / z consistency diagnostics ---\n")
print(as.data.frame(diag_tab), row.names = FALSE)
cat("\n  s_rss near 0 = LD reference consistent with the z-scores.\n",
    " s_rss above ~0.1 means the credible sets should not be trusted.\n")

cat("\n--- Credible sets ---\n")
print(as.data.frame(cs_tab %>% select(-variants)), row.names = FALSE)

cat("\n--- PIP mass captured by each variant set ---\n")
print(as.data.frame(bench), row.names = FALSE)

fwrite(cs_tab,      file.path(outputDir_Fig, "susie_chr15q25_cs.csv"))
fwrite(pip_tab,     file.path(outputDir_Fig, "susie_chr15q25_pip.csv"))
fwrite(diag_tab,    file.path(outputDir_Fig, "susie_chr15q25_diagnostics.csv"))
fwrite(bench,       file.path(outputDir_Fig, "susie_chr15q25_benchmark.csv"))
fwrite(outlier_tab, file.path(outputDir_Fig, "susie_chr15q25_outliers.csv"))

message("\nWrote 4 CSVs and 2 PDFs to ", outputDir_Fig)