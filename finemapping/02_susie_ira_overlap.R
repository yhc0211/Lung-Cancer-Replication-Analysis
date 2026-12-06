here::i_am("finemapping/02_susie_ira_overlap.R")
# ============================================================================
# Overlap between meta-analysis SuSiE credible sets and the IRA variant set
# at chr15q25.
#
# Reads the outputs of 01_susie_chr15q25.R and answers, per credible set:
#   - does IRA retain at least one variant from this CS?      (coverage)
#   - does IRA retain the top-PIP variant?                    (precision)
#   - how much PIP mass does IRA capture vs the meta set?     (efficiency)
#   - which CS variants does IRA MISS, and at what PIP?       (failure cases)
#
# Outputs:
#   susie_ira_cs_overlap.csv        one row per credible set
#   susie_ira_missed_variants.csv   CS variants absent from the IRA set
#   susie_ira_efficiency.csv        PIP mass per retained variant
#   susie_ira_overlap.pdf           PIP track coloured by set membership
# ============================================================================

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(tidyr)
  library(ggplot2);    library(here)
})

outputDir     <- here::here("output")
outputDir_Fig <- here::here("Fig_Tab")
dataDir       <- here::here("Data")

lfdr_file <- file.path(outputDir, "three_rep_data_aID1_newlfdr.txt")
LFDR_FDR  <- 0.10
PRIMARY   <- "Meta-analysis"   # which SuSiE analysis defines the credible sets

# ---------------------------------------------------------------------------
# 1. Load SuSiE output + rebuild the three variant sets
# ---------------------------------------------------------------------------
pip_tab <- fread(file.path(outputDir_Fig, "susie_chr15q25_pip.csv"))
cs_tab  <- fread(file.path(outputDir_Fig, "susie_chr15q25_cs.csv"))

three_Z <- fread(here::here(dataDir, "lc_overall_three.txt"))
tempNew <- fread(lfdr_file, header = TRUE, data.table = FALSE)
stopifnot(nrow(tempNew) == nrow(three_Z))

calc_neff <- function(a, b) 4 / (1/a + 1/b)
w1 <- sqrt(calc_neff(29266, 56450))
w2 <- sqrt(calc_neff( 2404, 330018))
w3 <- sqrt(calc_neff(10398,  62708))

ira_set <- three_Z %>%
  mutate(origIdx = seq_len(n()), newLfdr = tempNew$x) %>%
  arrange(newLfdr) %>% mutate(cumNew = cummean(newLfdr)) %>%
  filter(cumNew < LFDR_FDR) %>% pull(chrpos)

meta_set <- three_Z %>%
  mutate(Z_meta = (zILCCO*w1 + zUKB*w2 + zMVP*w3) / sqrt(w1^2 + w2^2 + w3^2),
         P_meta = 2 * pnorm(abs(Z_meta), lower.tail = FALSE)) %>%
  filter(P_meta < 5e-8) %>% pull(chrpos)

pip_tab[, `:=`(in_IRA  = chrpos %in% ira_set,
               in_META = chrpos %in% meta_set)]
pip_tab[, membership := fifelse(in_IRA & in_META, "Both",
                                fifelse(in_META, "Meta only",
                                        fifelse(in_IRA,  "IRA only", "Neither")))]

pip_col <- switch(PRIMARY,
                  "Meta-analysis" = "PIP_meta", "ILCCO" = "PIP_ilcco",
                  "MVP" = "PIP_mvp", "UKB" = "PIP_ukb")
stopifnot(pip_col %in% names(pip_tab))

# ---------------------------------------------------------------------------
# 2. Per-credible-set overlap
# ---------------------------------------------------------------------------
cs_primary <- cs_tab[analysis == PRIMARY & !is.na(cs)]
if (!nrow(cs_primary)) stop("No credible sets for ", PRIMARY, " — nothing to compare.")

cs_overlap <- bind_rows(lapply(seq_len(nrow(cs_primary)), function(i) {
  v   <- strsplit(cs_primary$variants[i], ";")[[1]]
  sub <- pip_tab[chrpos %in% v]
  setorderv(sub, pip_col, order = -1L)
  
  tibble(
    cs              = cs_primary$cs[i],
    cs_size         = length(v),
    purity          = cs_primary$purity[i],
    top_variant     = sub$chrpos[1],
    top_PIP         = round(sub[[pip_col]][1], 3),
    # coverage: does IRA contain any variant from this CS?
    IRA_covers_CS   = any(sub$in_IRA),
    IRA_has_top     = sub$in_IRA[1],
    n_in_IRA        = sum(sub$in_IRA),
    n_in_META       = sum(sub$in_META),
    # how much of this CS's probability mass each set holds
    PIP_in_CS       = round(sum(sub[[pip_col]]), 3),
    PIP_held_IRA    = round(sum(sub[[pip_col]][sub$in_IRA]),  3),
    PIP_held_META   = round(sum(sub[[pip_col]][sub$in_META]), 3),
    Pct_PIP_IRA     = round(100 * sum(sub[[pip_col]][sub$in_IRA])  / sum(sub[[pip_col]]), 1),
    Pct_PIP_META    = round(100 * sum(sub[[pip_col]][sub$in_META]) / sum(sub[[pip_col]]), 1)
  )
}))

# ---------------------------------------------------------------------------
# 3. Failure cases: CS variants IRA did not retain
# ---------------------------------------------------------------------------
cs_all_variants <- unique(unlist(strsplit(cs_primary$variants, ";")))
missed <- pip_tab[chrpos %in% cs_all_variants & !in_IRA]
setorderv(missed, pip_col, order = -1L)
missed <- missed[, .(chrpos, BP, A1, A2, Z_meta, P_meta,
                     PIP = get(pip_col), in_META)]

# ---------------------------------------------------------------------------
# 4. Efficiency: PIP mass per retained variant
# ---------------------------------------------------------------------------
region_pip <- sum(pip_tab[[pip_col]])
efficiency <- bind_rows(lapply(
  list(IRA = "in_IRA", Meta = "in_META"),
  function(col) {
    idx <- pip_tab[[col]]
    tibble(
      variant_set        = NA_character_,
      n_variants_region  = sum(idx),
      PIP_captured       = round(sum(pip_tab[[pip_col]][idx]), 3),
      Pct_region_PIP     = round(100 * sum(pip_tab[[pip_col]][idx]) / region_pip, 1),
      PIP_per_variant    = round(sum(pip_tab[[pip_col]][idx]) / max(sum(idx), 1), 4),
      n_CS_variants_held = sum(pip_tab$chrpos[idx] %in% cs_all_variants),
      n_CS_variants      = length(cs_all_variants)
    )
  })) %>% mutate(variant_set = c("IRA", "Meta"))

# What do the meta-only variants buy?
meta_only <- pip_tab[in_META & !in_IRA]
meta_only_summary <- tibble(
  n_meta_only          = nrow(meta_only),
  PIP_in_meta_only     = round(sum(meta_only[[pip_col]]), 3),
  Pct_region_PIP       = round(100 * sum(meta_only[[pip_col]]) / region_pip, 1),
  n_in_any_CS          = sum(meta_only$chrpos %in% cs_all_variants),
  max_PIP              = round(max(c(meta_only[[pip_col]], 0)), 3)
)

# ---------------------------------------------------------------------------
# 5. Figure
# ---------------------------------------------------------------------------
plot_dat <- pip_tab %>%
  mutate(PIP = .data[[pip_col]],
         membership = factor(membership,
                             levels = c("Both", "Meta only", "IRA only", "Neither")),
         in_CS = chrpos %in% cs_all_variants)

library(wesanderson)

pal <- wes_palette("Darjeeling1")

p <- ggplot(plot_dat, aes(BP / 1e6, PIP)) +
  geom_point(aes(color = membership, shape = in_CS, size = in_CS), alpha = 0.85) +
  scale_color_manual(
    name   = "Selected by",
    values = c(`Both`       = pal[1],
               `Meta only`  = pal[2],
               `IRA only`   = pal[5],
               `Neither`    = "grey75"),
    labels = c(`Both`       = "Both",
               `Meta only`  = "Meta-analysis",
               `IRA only`   = "IRA",
               `Neither`    = "Neither")) +
  scale_shape_manual(name = "In credible set",
                     values = c(`FALSE` = 16, `TRUE` = 17),
                     labels = c(`FALSE` = "No", `TRUE` = "Yes")) +
  scale_size_manual(name = "In credible set",
                    values = c(`FALSE` = 1.3, `TRUE` = 2.8),
                    labels = c(`FALSE` = "No", `TRUE` = "Yes")) +
  labs(x = "Chromosome 15 (Mb)", y = "PIP") +
  theme_bw(base_size = 12)

ggsave(file.path(outputDir_Fig, "susie_ira_overlap.pdf"), p, width = 9, height = 5)

# ---------------------------------------------------------------------------
# 6. Report
# ---------------------------------------------------------------------------
cat("\n=== Credible sets (", PRIMARY, ") vs IRA ===\n", sep = "")
print(as.data.frame(cs_overlap), row.names = FALSE)

cat(sprintf("\nCS coverage: IRA retains >=1 variant in %d of %d credible sets\n",
            sum(cs_overlap$IRA_covers_CS), nrow(cs_overlap)))
cat(sprintf("Top variant: IRA retains the top-PIP variant in %d of %d\n",
            sum(cs_overlap$IRA_has_top), nrow(cs_overlap)))

cat("\n=== Efficiency (region-wide PIP mass) ===\n")
print(as.data.frame(efficiency), row.names = FALSE)

cat("\n=== What the meta-only variants add ===\n")
print(as.data.frame(meta_only_summary), row.names = FALSE)

cat(sprintf("\n=== CS variants NOT retained by IRA: %d ===\n", nrow(missed)))
if (nrow(missed)) print(as.data.frame(head(missed, 20)), row.names = FALSE)

fwrite(cs_overlap,        file.path(outputDir_Fig, "susie_ira_cs_overlap.csv"))
fwrite(missed,            file.path(outputDir_Fig, "susie_ira_missed_variants.csv"))
fwrite(efficiency,        file.path(outputDir_Fig, "susie_ira_efficiency.csv"))
fwrite(meta_only_summary, file.path(outputDir_Fig, "susie_ira_meta_only.csv"))

message("\nWrote 4 CSVs and 1 PDF to ", outputDir_Fig)