# Analysis of real data - overall lung cancer two-way analysis (kernel & repfdr)

# Using the here package to manage file paths. If an error is thrown, please
# set the working directory to the folder that holds this Rscript, e.g.
# Run from the repository root (see README).
# in the .lsf file, and then run again.
here::i_am("real_data/02_kernel_repfdr_two_cohort_overall.R")

# load libraries
library(data.table)
library(dplyr)
library(devtools)
library(ks)
library(csmGmm)
library(here)
library(repfdr)
library(locfdr)

# record input - controls seed, parameters, etc.
args <- commandArgs(trailingOnly=TRUE)
aID <- as.numeric(args[1])
Snum <- as.numeric(args[2])

# source the .R scripts from the SupportingCode/ folder 
codePath <- c(here::here("SupportingCode"))
toBeSourced <- list.files(codePath, "\\.R$")
purrr::map(paste0(codePath, "/", toBeSourced), source)

# set output directory 
outputDir <- here::here("output")
fnameRoot <- paste0(outputDir, "/two_rep_overall_aID", aID)

# where is the data
summaryStatDir <- here::here("Data")

# controls convergence of EM algorithms
oldEps <- 0.01
newEps <- 10^(-5)



#read and clean three gwas summary statistics
cleanUKB <- fread(here::here(summaryStatDir, "lc_overall_three.txt"))
testDat <- cleanUKB %>% select(zILCCO,zUKB,zMVP)



#select GWAS Summary Statistics combination
if (aID == 1) {
  #zILCCO,zUKB
  testDat <- testDat %>% select(zILCCO,zUKB)
} else if (aID == 2) {
  #zILCCO, zMVP
  testDat <- testDat %>% select(zILCCO, zMVP)
} else if (aID == 3) {
  #zUKB,zMVP
  testDat <- testDat %>% select(zUKB,zMVP)
} 



# adjust so test statistics are not too large for R
testDat <- testDat %>% as.matrix(.)
# for (col_it in 1:ncol(testDat)) {
#   tooBig <- which(testDat[, col_it] > 8.1)
#   tooSmall <- which(testDat[, col_it] < -8.1)
#   if (length(tooBig) > 0) {
#     testDat[tooBig, col_it] <- 8.1
#   }
#   if (length(tooSmall) > 0) {
#     testDat[tooSmall, col_it] <- -8.1
#   }
# }

## =========================
## kernel
## =========================


oldResKernel <- emp_bayes_framework(summary_tab = testDat[, 1:2], sameDirAlt=TRUE, kernel = TRUE, joint=FALSE, ind = TRUE,
                                    dfFit = 7, Hdist_epsilon=10^(-2), checkpoint=TRUE)



# save
write.table(oldResKernel$lfdrVec, paste0(fnameRoot, "_newResKernel.txt"), append=F, quote=F, row.names=F, col.names=T)


## =========================
## repfdr
## =========================


bin_out <- ztobins(
  testDat[, 1:2],
  df = 15,
  plot.diagnostics = FALSE
)

H <- hconfigs(
  n.studies = 2,
  n.association.status = 3
)

non.null.rows <- which(
  apply(H, 1, function(x) all(x == -1) || all(x == 1))
)

rep_out <- repfdr(
  bin_out$pdf.binned.z,
  bin_out$binned.z.mat,
  non.null = "user.defined",
  non.null.rows = non.null.rows,
  control = em.control(
    tol = 1e-4,
    verbose = FALSE
  )
)


write.table(rep_out$mat[, "Fdr"], paste0(fnameRoot, "_newResRepfdr.txt"), append=F, quote=F, row.names=F, col.names=T)
