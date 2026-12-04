# GWAS + PRS
  # predict an individual's genetic predisposition toward phenotype height
    # across all chromosomes

# GWAS Concepts
  # identify SNPs that are associated with a particular trait or disease
    # Beta: magnitude of its association with height per additional copy of the effect allele
  # sumstats provide each SNP's estimated effect size and pval across entire
  # simulated height GWAS summary statistics

# IMPORTANT CONCEPTS
  # no longer need to match genotype to gene exp individuals

# GWAS summary statistics obtained from the PRS Tutorial:
# https://choishingwan.github.io/PRS-Tutorial/base/
# https://choishingwan.github.io/PRS-Tutorial/plink/

# The base data contain GWAS summary statistics for simulated height.
# Effect estimates are provided in exponentiated form (OR).
# Following the tutorial, we recover BETA using log(OR).
# The original regression model and phenotype scale are unspecified.

# A preliminary check confirms that BETA / SE approximately
# reproduces the reported association p-values using a Z-test.


# ==========================================================
# Step 0: PLINK setup
# ==========================================================

# Automatically locate PLINK2 executable
plink <- Sys.which("plink2")

# If PLINK2 is not found on the system PATH,
# manually specify the path to your PLINK2 executable
if (!nzchar(plink)) {
  plink <- path.expand("~/Downloads/plink2_mac_arm64_20261001/plink2")
}

# Verify PLINK2 executable exists
stopifnot(file.exists(plink))

# Verify PLINK2 is executable
stopifnot(
  system2(plink, args = "--version") == 0
)


# ==========================================================
# Step 1: Inspect height GWAS data
# ==========================================================


# load height GWAS sumstats
height_gwas <- read.table(
  "data/Height.gwas.txt.gz",
  header = TRUE
  )

dim(height_gwas) # 529,504 SNP associations
colnames(height_gwas)
head(height_gwas)


# ---------------------------------- Step 1a ------------------------------- 
# OR col: exponentiated effect estimates
# OR = exp(beta_1) <==> beta_1 = log(OR)


# Check whether OR and SE are consistent with the reported p-values
  # Z-normalization
beta_check <- log(height_gwas$OR[1:6])
z_check <- beta_check / height_gwas$SE[1:6]
p_check <- 2 * pnorm(-abs(z_check))

data.frame(
  SNP = height_gwas$SNP[1:6],
  reported_P = height_gwas$P[1:6],
  calculated_P = p_check
  )
# consistent!

# PRS = sum(log(OR)*G)

# convert exponentiated effect estimates to regression coefficients
height_gwas$BETA <- log(height_gwas$OR)

# Inspect converted effect sizes
head(height_gwas[, c("SNP", "A1", "A2", "BETA", "P")])


# -------------------------------- Step 1b --------------------------------- 
# check for duplicate SNP identifiers in GWAS. Important for PLINK LD Clumping


sum(duplicated(height_gwas$SNP))

# check for missing SNP identifiers, pvals, and betas
colSums(is.na(height_gwas[, c("SNP", "P", "BETA", "A1", "A2")]))

# identify all rows associated with duplicated SNP identifiers
  # returns every occurrence of a duplicated SNP identifier, including its first
duplicate_rows <- height_gwas[
  duplicated(height_gwas$SNP) |
    duplicated(height_gwas$SNP, fromLast = TRUE),
  ]

# SNP: {rs7622072, rs113309830} exact identical records == redundant copies
duplicate_rows

# remove duplicate SNP records
height_gwas <- height_gwas[
  !duplicated(height_gwas$SNP),
  ]

# verify that SNP identifiers are now unique
sum(duplicated(height_gwas$SNP))
# verify remaining number of SNPs
nrow(height_gwas)


# ==========================================================
# Step 2: GWAS Quality Control, Imputation and MAF
# ==========================================================


# investigate SNPs failing GWAS QC criteria
sum(height_gwas$INFO <= 0.8, na.rm = TRUE)
sum(height_gwas$MAF <= 0.01, na.rm = TRUE)

# check for missing INFO and MAF values
colSums(is.na(height_gwas[, c("INFO", "MAF")]))

# record number of SNPs before filtering
n_before_qc <- nrow(height_gwas)

# pply GWAS QC filters
height_gwas <- subset(
  height_gwas,
  INFO > 0.8 & MAF > 0.01
)

# record number of SNPs after filtering
nrow(height_gwas)

# verify number of excluded SNPs
n_before_qc - nrow(height_gwas)

# verify all retained SNPs satisfy GWAS QC criteria
all(height_gwas$INFO > 0.8)
all(height_gwas$MAF > 0.01)

# verify validity of GWAS association statistics
all(is.finite(height_gwas$BETA))
all(is.finite(height_gwas$SE) & height_gwas$SE > 0)
all(height_gwas$P >= 0 & height_gwas$P <= 1)


# ==========================================================
# Step 3: Genotype data SNP and Individual level Missingness QC
# ==========================================================


# -------------------------------- Step 3a -------------------------------- 


# create directory for target genotype QC outputs
dir.create(
  "processed/height_target_qc",
  showWarnings = FALSE,
  recursive = TRUE
)

# investigate target genotype missingness and allele frequencies
for (chr in 1:22) {
  
  command <- paste(
    shQuote(plink),
    "--bfile",
    paste0("data/LDREF/1000G.EUR.", chr),
    "--missing",
    "--freq",
    "--out",
    paste0("processed/height_target_qc/chr", chr)
  )
  
  status <- system(command)
  
  if (status != 0) {
    stop(paste("Target genotype QC failed for chromosome", chr))
  }
}


# -------------------------------- Step 3b -------------------------------- 
# summarize target genotype QC results
  # reads the three QC output files for each chr and summarizes their results


# initialize target genotype QC summary
target_qc_results <- data.frame()

for (chr in 1:22) {
  
  # load SNP-level missingness
  vmiss <- read.table(
    paste0("processed/height_target_qc/chr", chr, ".vmiss"),
    header = TRUE,
    comment.char = ""
  )
  
  # load individual-level missingness
  smiss <- read.table(
    paste0("processed/height_target_qc/chr", chr, ".smiss"),
    header = TRUE,
    comment.char = ""
  )
  
  # load allele frequencies
  afreq <- read.table(
    paste0("processed/height_target_qc/chr", chr, ".afreq"),
    header = TRUE,
    comment.char = ""
  )
  
  # calculate MAF for biallelic variants
  alt_freq <- as.numeric(
    afreq$ALT_FREQS[!grepl(",", afreq$ALT_FREQS)]
  )
  
  maf <- pmin(alt_freq, 1 - alt_freq)
  
  # summarize chr-specific QC results
  target_qc_results <- rbind(
    target_qc_results,
    data.frame(
      chromosome = chr,
      n_individuals = nrow(smiss),
      n_snps = nrow(vmiss),
      snps_high_missingness = sum(vmiss$F_MISS > 0.02),
      individuals_high_missingness = sum(smiss$F_MISS > 0.02),
      snps_low_maf = sum(maf <= 0.01)
    )
  )
}

# inspect chr-specific QC results
target_qc_results

# verify consistent sample size across chr
all(target_qc_results$n_individuals == 489)

# total SNPs with high missingness
sum(target_qc_results$snps_high_missingness)

# check whether any chr has individuals with high missingness
any(target_qc_results$individuals_high_missingness > 0)

# total biallelic variants with low MAF
sum(target_qc_results$snps_low_maf)


# SUMMARY:
  # Both SNP-level and individual-level missingness checks pass!
    # SNP_missingness <= 2%
    # Individual_missingness <= 2%
  # MAF filtering (Diagnostic only)
    # about 1.12% of the target variant records were flagged
    # BUT keep them because...
      # already applied MAF and INFO filtering to our base GWAS data


# ==========================================================
# Step 4: Identify GWAS SNPs overlapped in genotype data
# ==========================================================


# IMPORTANT! Across all chromosomes

# vector to store matching SNP counts for each chr
overlap_counts <- numeric(22)

# examine SNPs in each chr (.bim) genotype file
for (chr in 1:22) {
  
  # construct chr specific (.bim) filename
  bim_file <- paste0(
    "data/LDREF/1000G.EUR.", chr, ".bim"
  )
  
  # read (.bim) file
  bim <- read.table(bim_file, header = FALSE)
  
  # count GWAS SNPs present in chr genotype data
  overlap_counts[chr] <- sum(
    bim$V2 %in% height_gwas$SNP
  )
}

# summarize overlap across chromosomes
overlap_results <- data.frame(
  chromosome = 1:22,
  matching_snps = overlap_counts
)
overlap_results

# total matching SNPs across all chr == 138,489 SNPs
sum(overlap_counts)


# ==========================================================
# Step 5: Check allele compatibility
# ==========================================================


# PRS requires the number of copies the indivdual has for the recorded allele
  # GWAS data $A1 col
  # Genotype data (.bim) file

# Direct match - both datasets contain same alleles in same order
# Reversed match - both datasets contain same alleles, but diff order
# Other - the allele pairs don't match in either order

# This function checks:
  # 1. SNP must have same rsID in both datasets (like Step 2)
  # 2. chr assignments agree
  # 3. genome build compatibility (bp cols match between genotype and GWAS data)
  # 4. the allele pair must be a direct or reversed match
  # 5. SNP must not be palindromic

match_gwas_alleles <- function(chr, gwas) {
  
  # ------------------------------------ 
  # load and filter chr genotype and GWAS data
  
  # read chr specific BIM file
  bim_file <- paste0(
    "data/LDREF/1000G.EUR.", chr, ".bim"
    )
  
  bim <- read.table(bim_file, header = FALSE)
  
  colnames(bim) <- c(
    "CHR", "SNP", "CM", "BP", "BIM_A1", "BIM_A2"
    )
  
  # verify chr and unique SNP identifiers
  stopifnot(all(bim$CHR == chr))
  stopifnot(!anyDuplicated(bim$SNP))
  
  # restrict GWAS to the corresponding chr
  gwas_chr <- gwas[gwas$CHR == chr, ]
  
  # retain overlapping SNPs in genotype .bim data
  matched <- bim[bim$SNP %in% gwas_chr$SNP, ]
  
  # retrieve corresponding GWAS info
  gwas_idx <- match(matched$SNP, gwas_chr$SNP)
  
  matched$GWAS_A1 <- gwas_chr$A1[gwas_idx]
  matched$GWAS_A2 <- gwas_chr$A2[gwas_idx]
  matched$BETA <- gwas_chr$BETA[gwas_idx]
  matched$P <- gwas_chr$P[gwas_idx]
  
  # ------------------------------------ 
  # Genome build compatibility 
  
  # retrieve corresponding GWAS physical positions (base pair)
  matched$GWAS_BP <- gwas_chr$BP[gwas_idx]
  
  # check physical position agreement
  matched$bp_match <- matched$BP == matched$GWAS_BP
  
  # Report coordinate agreement for each chromosome
  cat("Chromosome", chr, "\n")
  print(table(matched$bp_match, useNA = "ifany"))
  
  # ------------------------------------ 
  # Classify allele compatibility
  
  # identify direct matches
  direct_match <- (
    matched$GWAS_A1 == matched$BIM_A1 &
      matched$GWAS_A2 == matched$BIM_A2
    )
  
  # identify reversed matches
  reversed_match <- (
    matched$GWAS_A1 == matched$BIM_A2 &
      matched$GWAS_A2 == matched$BIM_A1
    )
  
  # assign each SNP to a category
  matched$allele_status <- ifelse(
    direct_match, "Direct", # alleles match in same order --> assign Direct
    ifelse(reversed_match, "Reversed", "Other")
    # else assign Reversed if reversed_match True
    # if neither true assign Other
    )
  
  # ------------------------------------ 
  # identify ambiguous (palindromic) SNPs: (A/T or T/A), (C/G or G/C)

  # combine into a pair
  allele_pair <- paste0(
    matched$GWAS_A1,
    matched$GWAS_A2
    )
  
  matched$palindromic <- allele_pair %in% c(
    "AT", "TA", "CG", "GC"
    )
  
  # retain compatible, non-palindromic SNPs
  compatible <- matched[
    matched$allele_status %in% c("Direct", "Reversed") &
      !matched$palindromic &
      matched$bp_match,
    ]
  
  return(compatible)
  }

# list of df to store compatible SNPs for each chr
compatible_snps <- vector("list", 22)

# apply allele compatibility function to each chr
  # df1 == chr 1 : SNP, GWAS_A1, BETA, P
for (chr in 1:22) {
  compatible_snps[[chr]] <- match_gwas_alleles(
    chr, height_gwas
    )
  }


# --------------------------------- Step 5a -------------------------------- 
# check how many overlapped, retained SNPs compared to Step 2


# initialize vector for retained SNP counts
compatible_counts <- numeric(22)

# count retained SNPs for each chr
for (chr in 1:22) {
  compatible_counts[chr] <- nrow(compatible_snps[[chr]])
  }

# summarize allele compatibility results
compatibility_results <- data.frame(
  chromosome = 1:22,
  matching_snps = overlap_counts,
  compatible_snps = compatible_counts,
  excluded_snps = overlap_counts - compatible_counts
  )

compatibility_results

# total retained SNPs
sum(compatible_counts) # 138,480 SNPs

# total excluded SNPs
sum(overlap_counts - compatible_counts) # 9 SNPs excluded after additional criterias


# ==========================================================
# Step 6: Chr Specific PLINK LD Clumping
# ==========================================================


# reduce redundancy among correlated SNPs
# PLINK requires:
  # 1. GWAS pvals
  # 2. SNP identifiers

# use compatible_snps which is a list of df for each chr


# -------------------------------- Step 6a -------------------------------- 
# create PLINK score files


# create directory for clumping files
dir.create(
  "processed/height_clumping",
  recursive = TRUE,
  showWarnings = FALSE
)

# generate chr specific clumping inputs
for (chr in 1:22) {
  
  # extract SNP identifiers and pvals
  clump_input <- compatible_snps[[chr]][, c("SNP", "P")]
  
  # output filename
  output_file <- paste0(
    "processed/height_clumping/chr", chr, "_clump_input.txt"
    )
  
  # save clumping input
  write.table(
    clump_input,
    file = output_file,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
    )
  }

# verify generated clumping files
list.files("processed/height_clumping")

# verify number of generated input files
length(list.files(
  "processed/height_clumping",
  pattern = "_clump_input\\.txt$"
  ))

# inspect an example clumping input (chr 22)
readLines(
  "processed/height_clumping/chr22_clump_input.txt",
  n = 6
  )


# -------------------------------- Step 6b -------------------------------- 
# perform chr-specific PLINK LD clumping


for (chr in 1:22) {
  
  # genotype file prefix name
  genotype_file <- paste0(
    "data/LDREF/1000G.EUR.", chr
  )
  
  # clumping input file name
  clump_file <- paste0(
    "processed/height_clumping/chr",
    chr, "_clump_input.txt"
  )
  
  # output file prefix name
  output_file <- paste0(
    "processed/height_clumping/chr",
    chr, "_clumped"
  )
  
  # construct PLINK command
  command <- paste(
    shQuote(plink),
    "--bfile", shQuote(genotype_file),
    "--clump", shQuote(clump_file),
    "--clump-p1 1",
    "--clump-r2 0.1",
    "--clump-kb 250",
    "--out", shQuote(output_file)
  )
  
  # execute PLINK command
  exit_status <- system(command)
  
  # stop if PLINK encounters an error
  stopifnot(exit_status == 0)
}

# verify generated clumping output files
list.files(
  "processed/height_clumping",
  pattern = "_clumped\\.clumps$"
)

# count generated clumping output files
length(list.files(
  "processed/height_clumping",
  pattern = "_clumped\\.clumps$"
))


# --------------------------------- Step 6c ------------------------------- 
# extract chr-specific retained index SNPs


# list of dfs to store retained SNPs by chromosome
retained_snps <- vector("list", 22)

for (chr in 1:22) {
  
  # specify chr-specific clumping output file
  clumped_file <- paste0(
    "processed/height_clumping/chr",
    chr, "_clumped.clumps"
  )
  
  # read PLINK clumping results
  clumped <- read.table(
    clumped_file,
    header = TRUE,
    comment.char = ""
  )
  
  # retain index SNPs from existing compatible SNPs
  retained_snps[[chr]] <- compatible_snps[[chr]][
    compatible_snps[[chr]]$SNP %in% clumped$ID,
  ]
  
  # verify that all index SNPs were retrieved
  stopifnot(
    setequal(retained_snps[[chr]]$SNP, clumped$ID)
  )
}


# -------------------------------- Step 6d -------------------------------- 
# summarize genome-wide LD clumping results


# vector for retained SNP counts
retained_counts <- numeric(22)

# count retained SNPs for each chr
for (chr in 1:22) {
  retained_counts[chr] <- nrow(retained_snps[[chr]])
}

# summarize LD clumping results
clumping_results <- data.frame(
  chromosome = 1:22,
  compatible_snps = compatible_counts,
  retained_snps = retained_counts,
  removed_snps = compatible_counts - retained_counts
)

clumping_results

# total SNPs retained after LD clumping
sum(retained_counts) # 67,388

# total SNPs removed by LD clumping
sum(compatible_counts - retained_counts)

# percentage of SNPs retained
sum(retained_counts) / sum(compatible_counts) * 100


# ==========================================================
# Step 7: Apply p-value threshold <= 0.001
# ==========================================================


# statistical evidence of association between genetic variants and height


# fixed p-value threshold
p_threshold <- 0.001

# list of dfs to store final SNPs by chr (after clumping and threshold)
final_snps <- vector("list", 22)

# vector for final SNP counts
final_counts <- numeric(22)

for (chr in 1:22) {
  
  # retain SNPs meeting the pval threshold
  final_snps[[chr]] <- retained_snps[[chr]][
    retained_snps[[chr]]$P <= p_threshold,
  ]
  
  # count final retained SNPs
  final_counts[chr] <- nrow(final_snps[[chr]])
}

# summarize pval thresholding results
threshold_results <- data.frame(
  chromosome = 1:22,
  retained_snps = retained_counts,
  final_snps = final_counts,
  removed_snps = retained_counts - final_counts
)

threshold_results

# total SNPs retained after thresholding
sum(final_counts) # 8,700

# total SNPs removed by thresholding
sum(retained_counts - final_counts)

# percentage of clumped SNPs retained
sum(final_counts) / sum(retained_counts) * 100

# Verify that all final SNPs meet the threshold
all(sapply(final_snps, function(x) {
  all(x$P <= p_threshold)
}))


# ==========================================================
# Step 8: PRS scoring
# ==========================================================


# PRS calculation:
  # Beta of GWAS effect coefficients for SNP_j
  # G_(ij) is the number of copies of the GWAS effect allele of individual i
  # j indexes of selected SNPs
# --> cols {SNP, GWAS_A1, BETA}

# PRS Interpretation:
  # essentially aggregating the estimated genetic contributions toward 
    # height across many SNPs
  # constructing and interpreting a polygenic score
    # NOT evaluating its predictive performance

# NOTE: the allele and beta must come from GWAS so the direction matches

# Summary:
  # final number of SNPs for height polygenic scoring = 8,700


# -------------------------------- Step 8a ------------------------------- 
# generate PLINK scoring input files (.txt)


# create directory for PRS files
dir.create(
  "processed/height_prs",
  recursive = TRUE,
  showWarnings = FALSE
  )

# generate chr-specific scoring input files
for (chr in 1:22) {
  
  # extract SNP identifiers, effect alleles, and betas
  score_input <- final_snps[[chr]][,c("SNP", "GWAS_A1", "BETA")]
  
  # output filename
  output_file <- paste0(
    "processed/height_prs/chr",
    chr, "_score_input.txt"
  )
  
  # PLINK scoring input
  write.table(
    score_input,
    file = output_file,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
}

# verify generated scoring input files
list.files("processed/height_prs")

# count generated scoring input files
length(list.files(
  "processed/height_prs",
  pattern = "_score_input\\.txt$"
))

# inspect an example scoring input (chr 22)
readLines(
  "processed/height_prs/chr22_score_input.txt",
  n = 6
)


# -------------------------------- Step 8b ------------------------------- 
# perform PRS scoring in PLINK
  # genotype data: "data/LDREF/1000G.EUR._"
  # score file: "chr(...)_score_input.txt"
    # 3 cols: {SNP, GWAS_A1, BETA}

# individual-level is a PRS score across all 22 chr for that individual


# PLINK PRS Score for all chr
for (chr in 1:22) {
  
  command <- paste(
    shQuote(plink),
    "--bfile",
    paste0("data/LDREF/1000G.EUR.", chr),
    "--score",
    paste0("processed/height_prs/chr", chr, "_score_input.txt"),
    "1 2 3 header-read cols=+scoresums",
    "--out",
    paste0("processed/height_prs/chr", chr, "_prs")
    )
  
  exit_status <- system(command)
  
  if (exit_status != 0) {
    stop(paste("PRS scoring failed for chromosome", chr))
    }
  }

# verify generated chr-specific PRS output files
list.files(
  "processed/height_prs",
  pattern = "_prs\\.sscore$"
  )

# count generated PRS output files
length(list.files(
  "processed/height_prs",
  pattern = "_prs\\.sscore$"
  ))


# -------------------------------- Step 8c ------------------------------- 
# load chr-specific PLINK PRS Score results and verify
  # list of dfs ~~> compatible_snps and final_snps


# list containing 22 dfs to store chr-specific PRS results
chromosome_prs <- vector("list", 22)

for (chr in 1:22) {
  
  chromosome_prs[[chr]] <- read.table(
    paste0("processed/height_prs/chr", chr, "_prs.sscore"),
    header = TRUE,
    comment.char = ""
    )
  }

# verify number of chr loaded
stopifnot(length(chromosome_prs) == 22)

# verify that all chr contain 489 individuals
stopifnot(
  all(sapply(chromosome_prs, function(x) {
    nrow(x) == 489
  }))
)

# verify that individual identifiers are unique and valid
stopifnot(
  all(sapply(chromosome_prs, function(x) {
    !anyNA(x$IID) &&
      length(x$IID) == nrow(x) &&
      sum(duplicated(x$IID)) == 0
  }))
)

# use chr 1 individual identifiers as reference
reference_ids <- chromosome_prs[[1]]$IID

# verify identical individuals and ordering across chromosomes
stopifnot(
  all(sapply(chromosome_prs, function(x) {
    identical(x$IID, reference_ids)
  }))
)

# verify complete genotype observations across chromosomes
complete_genotypes <- logical(22)

for (chr in 1:22) {
  
  complete_genotypes[chr] <- all(
    chromosome_prs[[chr]]$ALLELE_CT ==
      2 * nrow(final_snps[[chr]])
  )
}

stopifnot(all(complete_genotypes))

# verify that all chr-specific PRS values are finite
stopifnot(
  all(sapply(chromosome_prs, function(x) {
    length(x$BETA_SUM) == nrow(x) &&
      all(is.finite(x$BETA_SUM))
  }))
)


# ==========================================================
# Step 9: Perform GWAS-PRS for each individual
# ==========================================================


# -------------------------------- Step 9a ------------------------------- 
# put chr-specific PRS data together


# matrix to store chr-specific PRS
  # each entry chr-individual BETA_SUM effect
prs_matrix <- matrix(
  NA_real_,
  nrow = length(reference_ids), # row = individuals
  ncol = 22 # col = each chr
  )

# populate matrix with chr-specific PRS
for (chr in 1:22) {
  
  prs_matrix[, chr] <- chromosome_prs[[chr]]$BETA_SUM
}

# assign individual identifiers as row names
rownames(prs_matrix) <- reference_ids

# assign chr identifiers as col names
colnames(prs_matrix) <- paste0("chr", 1:22)

dim(prs_matrix)
prs_matrix[1:6, 1:6]


# -------------------------------- Step 9b ------------------------------- 
# calculate genome-wide height PRS for each individual


genome_wide_prs <- rowSums(prs_matrix)

# construct genome-wide height PRS df
height_prs <- data.frame(
  IID = reference_ids,
  PRS = unname(genome_wide_prs)
  )


# -------------------------------- Step 9c ------------------------------- 
# verify genome-wide PRS results 


dim(height_prs)
head(height_prs)

# verify expected dimensions
stopifnot(nrow(height_prs) == 489)

# verify unique individual identifiers
stopifnot(sum(duplicated(height_prs$IID)) == 0)

# verify all genome-wide PRS values are finite
stopifnot(all(is.finite(height_prs$PRS)))

# summarize genome-wide height PRS
summary(height_prs$PRS)

# calculate mean and standard deviation
mean(height_prs$PRS)
sd(height_prs$PRS)


# ==========================================================
# Step 10: Standardize genome-wide Height PRS
# ==========================================================


# calculate mean and standard deviation of raw PRS
prs_mean <- mean(height_prs$PRS)
prs_sd <- sd(height_prs$PRS)

# verify valid standard deviation before standardization
stopifnot(is.finite(prs_sd), prs_sd > 0)

# calculate standardized PRS
height_prs$PRS_Z <- (height_prs$PRS - prs_mean) / prs_sd

head(height_prs)
dim(height_prs)

# verify mean of standardized PRS
mean(height_prs$PRS_Z)

# verify standard deviation of standardized PRS
sd(height_prs$PRS_Z)

# summarize standardized PRS
summary(height_prs$PRS_Z)


# ==========================================================
# Step 11: Visualize genome-wide Height PRS
# ==========================================================


# produce one genome-wide PRS distribution plot


# -------------------------------- Step 11a ------------------------------- 
# select an individual to interpret their relative risk


# select an individual from the 1KG population
selected_id <- "HG00097"

# retrieve selected individual's PRS results
selected_individual <- subset(
  height_prs,
  IID == selected_id
  )

selected_individual

# Verify exactly one individual was retrieved
stopifnot(nrow(selected_individual) == 1)


# -------------------------------- Step 11b -------------------------------
# Plot the standardized PRS distribution

plot_height_prs <- function() {
  
  hist(
    height_prs$PRS_Z,
    breaks = 30,
    col = "lightblue",
    border = "white",
    main = "Distribution of Genome-wide Height PRS",
    xlab = "Standardized Polygenic Risk Score",
    ylab = "Frequency"
  )
  
  # add reference population mean
  abline(
    v = mean(height_prs$PRS_Z),
    col = "black",
    lty = 2,
    lwd = 2
  )
  
  # add selected individual's PRS
  abline(
    v = selected_individual$PRS_Z,
    col = "red",
    lty = 2,
    lwd = 2
  )
  
  # label population mean
  text(
    x = mean(height_prs$PRS_Z),
    y = 50,
    labels = "Reference Sample Mean",
    pos = 2,
    col = "black",
    cex = 0.85
  )
  
  # label selected individual
  text(
    x = selected_individual$PRS_Z,
    y = 50,
    labels = selected_id,
    pos = 4,
    col = "red",
    cex = 0.85
  )
}

# display plot when running interactively in RStudio
if (interactive()) {
  plot_height_prs()
}


# -------------------------------- Step 11c ------------------------------- 
# quantify where selected individual falls relative to everyone else
  # ==> empirical percentile

# Q: "What percentage of reference individuals have a lower height PRS than HG00097?"


# Count individuals with a lower height PRS
n_below <- sum(
  height_prs$PRS < selected_individual$PRS
)
n_below # 456 individuals with lower scores

# Calculate empirical percentile
prs_percentile <- (n_below / nrow(height_prs)) * 100

prs_percentile

# SUMMARY of selected individual:
  # has a height PRS approx 1.33 SD above the reference sample mean
  # has a higher height PRS than 93.25% of 489 European-ancestry individuals
  # falls within approx top 7% of reference sample in terms of genetic 
    # predisposition toward greater height
  # does NOT MEAN "HG00097" is taller than 93.25% of the individuals


# ==========================================================
# Step 12: Save final height PRS outputs
# ==========================================================

# save genome-wide height PRS results
write.csv(
  height_prs,
  file = "processed/height_prs/genome_wide_height_prs.csv",
  row.names = FALSE
  )

# create directory for final visualizations
dir.create(
  "figures",
  showWarnings = FALSE
  )

# save final genome-wide height PRS distribution plot
png(
  filename = "figures/height_prs_distribution.png",
  width = 2400,
  height = 1800,
  res = 300
)

plot_height_prs()

dev.off()

# verify final PRS data was saved
file.exists("processed/height_prs/genome_wide_height_prs.csv")

# verify final visualization was saved
file.exists("figures/height_prs_distribution.png")






