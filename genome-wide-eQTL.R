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
# Step 1: Load and match individual sample IDs
# ==========================================================


# ------------------------------------ 1a ------------------------------------
# load individual identifiers across all chr (using .fam genotype data)


# list to store chr-specific .fam files
chromosome_fam <- vector("list", 22)

# load individual info for each chr
for (chr in 1:22) {
  
  chromosome_fam[[chr]] <- read.table(
    paste0("data/LDREF/1000G.EUR.", chr, ".fam"),
    header = FALSE
  )
  
}

# inspect chr 1 .fam file
dim(chromosome_fam[[1]])
head(chromosome_fam[[1]])

# verify number of individuals across chr
sapply(chromosome_fam, nrow)

# verify unique individual identifiers within each chr
all(sapply(chromosome_fam, function(x) {
  sum(duplicated(x$V2)) == 0
}))

# use chr 1 individual identifiers as reference
genotype_IDs <- chromosome_fam[[1]]$V2

# verify identical individuals and ordering across chr
all(sapply(chromosome_fam, function(x) {
  identical(x$V2, genotype_IDs)
}))


# ------------------------------------ 1b ------------------------------------
# load gene exp data


# load gene exp data
gene_exp <- read.table(
  "data/GD462.GeneQuantRPKM.50FN.samplename.resk10.txt",
  header = TRUE,
  check.names = FALSE
)

dim(gene_exp) # expect [23722 gene exp records, 466 gene info + individual's]
head(colnames(gene_exp), 10)

# extract individual identifiers from exp data
expression_IDs <- colnames(gene_exp)[-c(1:4)]

# verify unique individual identifiers
sum(duplicated(expression_IDs))
length(expression_IDs) # expect 466-4 = 462


# ------------------------------------ 1c ------------------------------------
# match genotype and gene exp individuals


# identify individuals with both genotype and exp data
shared_IDs <- intersect(genotype_IDs, expression_IDs)

# inspect number of shared individuals
length(shared_IDs) # expect 344

# inspect shared individual identifiers
head(shared_IDs)
tail(shared_IDs)

# find positions of shared individuals in each dataset
genotype_idx <- match(shared_IDs, genotype_IDs)
expression_idx <- match(shared_IDs, expression_IDs)

# verify alignment of matched individuals
identical(
  genotype_IDs[genotype_idx],
  expression_IDs[expression_idx]
)

# number of genotype individuals without exp data
sum(!genotype_IDs %in% expression_IDs) # 145

# number of exp individuals without genotype data
sum(!expression_IDs %in% genotype_IDs) # 118

# proportion of exp individuals with genotype data
mean(expression_IDs %in% genotype_IDs) # 74.5%

# enforce individual alignment
stopifnot(
  identical(genotype_IDs[genotype_idx], shared_IDs),
  identical(expression_IDs[expression_idx], shared_IDs)
)


# ==========================================================
# Step 2: Identify protein-coding genes genome-wide
# ==========================================================


# ------------------------------------ 2a ------------------------------------
# prepare genome-wide gene exp data


# inspect distribution of genes across chromosomes
table(gene_exp$Chr)

# retain genes on autosomal chr (1-22)
  # gene exp contains chr labels {M, X, Y}
autosomal_gene_exp <- gene_exp[
  gene_exp$Chr %in% 1:22, 
]

dim(autosomal_gene_exp) # [22721 exp records, 466]

# verify chr coverage
table(autosomal_gene_exp$Chr)

# remove version numbers from Ensembl gene identifiers; save as new col
autosomal_gene_exp$gene_ID <- sub(
  "\\..*$", "", autosomal_gene_exp$TargetID
)

# inspect original and modified gene identifiers
head(autosomal_gene_exp[, c("TargetID", "gene_ID")])

# check for duplicate gene identifiers
sum(duplicated(autosomal_gene_exp$gene_ID))


# ------------------------------------ 2b ------------------------------------
# load and inspect gene annotation data
# genome build compatibility established in GRCh37-annotation-diagnostics.R


gene_annot <- read.table(
  "data/gene_annot_GRCh37.txt",
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  comment.char = ""
)

dim(gene_annot) # [63677 total annotations, 6]

# rename columns to match original annotation structure
colnames(gene_annot) <- c(
  "SYM", "ID", "CHR", "START", "STOP", "TYPE"
)

# reorder columns
gene_annot <- gene_annot[, c(
  "ID", "CHR", "START", "STOP", "SYM", "TYPE"
)]

# retain annotations on autosomal chromosomes
gene_annot <- gene_annot[
  gene_annot$CHR %in% as.character(1:22),
]

# convert chromosome identifiers to integers
gene_annot$CHR <- as.integer(gene_annot$CHR)

# inspect prepared annotation data
dim(gene_annot) # [54849 autosomal annotations only, 6]
head(gene_annot)
str(gene_annot)

# inspect distribution of annotations across chromosomes
table(gene_annot$CHR)

# inspect distribution of gene types
table(gene_annot$TYPE) # notice 19,430 autosomal protein-coding genes

# verify all 22 autosomal chromosomes are represented
identical(
  sort(unique(gene_annot$CHR)),
  1:22
)

# check for duplicate Ensembl gene identifiers
sum(duplicated(gene_annot$SYM))

# verify valid gene boundaries
all(
  gene_annot$START >= 1 &
    gene_annot$STOP >= gene_annot$START
)


# ------------------------------------ 2c ------------------------------------
# match gene expression data to gene annotations


# match Ensembl gene identifiers
annot_idx <- match(
  autosomal_gene_exp$gene_ID,
  gene_annot$SYM
)

# number of genes with matching annotations
sum(!is.na(annot_idx)) # 22,280

# number of genes without matching annotations
sum(is.na(annot_idx)) # 441

# proportion of successfully matched genes
mean(!is.na(annot_idx)) # 98.1%

# retain only genes with matching annotations
annotated_gene_exp <- autosomal_gene_exp[!is.na(annot_idx), ]

# retain corresponding annotation indices
annot_idx <- annot_idx[!is.na(annot_idx)]

# verify alignment of gene identifiers
all(annotated_gene_exp$gene_ID == gene_annot$SYM[annot_idx])

# verify chromosome alignment
all(as.character(annotated_gene_exp$Chr) ==
      as.character(gene_annot$CHR[annot_idx]))

# inspect dimensions
dim(annotated_gene_exp) # [22280 matched genes, 467]

# assign gene type from corresponding annotation
annotated_gene_exp$TYPE <- gene_annot$TYPE[annot_idx]

# inspect distribution of matched gene types
table(annotated_gene_exp$TYPE) # notice 14,559 matched autosomal protein-coding


# ------------------------------------ 2d ------------------------------------
# retain only protein-coding genes


# subset to protein-coding genes
protein_coding_gene_exp <- annotated_gene_exp[
  annotated_gene_exp$TYPE == "protein_coding", 
]

# retain corresponding annotation indices
annot_idx <- annot_idx[
  annotated_gene_exp$TYPE == "protein_coding"
]

# inspect dimensions
dim(protein_coding_gene_exp) # [14559 protein coding genes, 468]

# verify all genes are protein coding
all(protein_coding_gene_exp$TYPE == "protein_coding")

# verify gene annotation alignment after subsetting
all(protein_coding_gene_exp$gene_ID ==
      gene_annot$SYM[annot_idx])

# verify chromosome alignment
all(
  as.character(protein_coding_gene_exp$Chr) ==
    as.character(gene_annot$CHR[annot_idx])
)

# inspect distribution of protein-coding genes across chr
table(protein_coding_gene_exp$Chr)

# total number of eligible protein-coding genes
nrow(protein_coding_gene_exp) # 14559

# SUMMARY: identified 14,559 eligible protein-coding genes across all 22 chr
  # og gene exp: 23,722 gene exp measurements
  # only autosomal gene exp: 22,721
  # genes with matching annotations: 22,280


# ==========================================================
# Step 3: Define cis-regions for all eligible 14,559 genes
# ==========================================================


# ----------------------------------- 3a -----------------------------------
# construct genome-wide gene information dataset


gene_info <- data.frame(
  gene_ID = protein_coding_gene_exp$gene_ID,
  Chr = as.integer(protein_coding_gene_exp$Chr),
  Coord = protein_coding_gene_exp$Coord,
  START = gene_annot$START[annot_idx],
  STOP = gene_annot$STOP[annot_idx]
)

dim(gene_info) # [14559 genes, 5]
head(gene_info)
str(gene_info)

# verify alignment with gene expression data
all(
  gene_info$gene_ID ==
    protein_coding_gene_exp$gene_ID
)

# verify absence of missing gene information
sum(is.na(gene_info))

# verify absence of duplicate gene identifiers
sum(duplicated(gene_info$gene_ID))

# verify valid gene boundaries
all(
  gene_info$START >= 1 &
    gene_info$STOP >= gene_info$START
)


# ----------------------------------- 3b -----------------------------------
# define genome-wide cis-region boundaries


# define cis-window size (500 kb)
cis_window <- 500000

# calculate cis-region start
gene_info$cis_start <- pmax(
  gene_info$START - cis_window,
  1
)

# calculate cis-region end
gene_info$cis_end <- gene_info$STOP + cis_window

dim(gene_info) # [14559, 7]
head(gene_info)

# verify gene bodies are contained within cis-regions
all(
  gene_info$cis_start <= gene_info$START &
    gene_info$cis_end >= gene_info$STOP
)

# verify valid cis-region boundaries
all(
  gene_info$cis_start >= 1 &
    gene_info$cis_end >= gene_info$cis_start
)


# ----------------------------------- 3c -----------------------------------
# verify genomic coordinate compatibility


# proportion of expression coordinates within GRCh37 gene bodies
mean(
  gene_info$Coord >= gene_info$START &
    gene_info$Coord <= gene_info$STOP
)

# proportion of exp coordinates matching either gene boundary
mean(
  gene_info$Coord == gene_info$START |
    gene_info$Coord == gene_info$STOP
)

# number of exp coordinates outside defined cis-regions
sum(
  gene_info$Coord < gene_info$cis_start |
    gene_info$Coord > gene_info$cis_end
)


# ==========================================================
# Step 4: Construct aligned gene expression matrix
# ==========================================================


# ------------------------------------ 4a ------------------------------------
# verify exp data sample identifiers


# inspect column names after gene annotation and filtering
head(colnames(protein_coding_gene_exp), 15)
tail(colnames(protein_coding_gene_exp), 10)

# identify gene information columns
gene_metadata <- c(
  "TargetID", "Gene_Symbol", "Chr",
  "Coord", "gene_ID", "TYPE"
)

# extract individual identifiers from protein-coding gene exp
filtered_expression_IDs <- colnames(protein_coding_gene_exp)[
  !colnames(protein_coding_gene_exp) %in% gene_metadata
]

# inspect number of individuals
length(filtered_expression_IDs) # expect 462

# verify individual identifiers and ordering remain unchanged
identical(
  filtered_expression_IDs,
  expression_IDs
)

# enforce consistency of expression individual identifiers
stopifnot(
  identical(filtered_expression_IDs, expression_IDs)
)


# ------------------------------------ 4b ------------------------------------
# Construct aligned genome-wide gene expression matrix

# rows = 14,559 genes
# columns = 344 matched individuals
# each entry is the expression measurement of a gene
# for a particular individual

# Compared to:
  # gene_info: contains genomic coordinates and cis-region boundaries
  # expression_matrix: contains numerical gene expression measurements


# construct aligned gene expression matrix
expression_matrix <- as.matrix(
  protein_coding_gene_exp[, shared_IDs]
)

# assign Ensembl gene identifiers as row names
rownames(expression_matrix) <- protein_coding_gene_exp$gene_ID

# inspect dimensions
dim(expression_matrix) # expect [14559, 344]

# inspect first six genes and individuals
expression_matrix[1:6, 1:6]


# ------------------------------------ 4c ------------------------------------
# Validate expression matrix


# verify individual alignment
identical(
  colnames(expression_matrix),
  genotype_IDs[genotype_idx]
)

# verify gene alignment
identical(
  rownames(expression_matrix),
  gene_info$gene_ID
)

# verify numeric expression measurements
is.numeric(expression_matrix)

# inspect number of missing expression measurements
sum(is.na(expression_matrix))

# enforce alignment for reproducibility
stopifnot(
  identical(colnames(expression_matrix),
            genotype_IDs[genotype_idx]),
  identical(rownames(expression_matrix),
            gene_info$gene_ID),
  is.numeric(expression_matrix)
)


# ==========================================================
# Step 5: Generalized genome-wide genotype preparation
# ==========================================================


# ------------------------------------ 5a ------------------------------------
# prepare matched individual file for PLINK2


# retain FID and IID of matched individuals
  # use chromosome 1 as reference for individual identifiers
matched_individuals <- chromosome_fam[[1]][
  genotype_idx,
  c("V1", "V2")
]

# assign column names
colnames(matched_individuals) <- c("FID", "IID")

dim(matched_individuals)  # expect [344 individuals, 2]
head(matched_individuals)

# verify individual identifier alignment
identical(
  matched_individuals$IID,
  shared_IDs
)

# verify alignment with gene expression matrix
identical(
  matched_individuals$IID,
  colnames(expression_matrix)
)

# enforce individual alignment
stopifnot(
  identical(matched_individuals$IID, shared_IDs),
  identical(matched_individuals$IID,
            colnames(expression_matrix))
)

# create directory for genome-wide cis-eQTL processed data
dir.create(
  "processed/genome_wide_cis_eqtl",
  recursive = TRUE,
  showWarnings = FALSE
)

# export matched individual identifiers for PLINK2
write.table(
  matched_individuals,
  file = "processed/genome_wide_cis_eqtl/matched_individuals.txt",
  sep = "\t",
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE
)

# verify successful file creation
file.exists(
  "processed/genome_wide_cis_eqtl/matched_individuals.txt"
)

# inspect exported file
head(readLines(
  "processed/genome_wide_cis_eqtl/matched_individuals.txt"
))

# verify number of exported individuals
length(readLines(
  "processed/genome_wide_cis_eqtl/matched_individuals.txt"
)) # expect 344


# ------------------------------------ 5b ------------------------------------
# generalized chr-specific genotype preparation


# callable function that takes a chromosome number as input
# performs each step for each of the 22 chromosomes


prepare_genotype <- function(chr) {
  
  # --------------------------------------------------
  # PLINK genotype extraction
  
  # verify valid autosomal chromosome input
  stopifnot(
    length(chr) == 1,
    chr %in% 1:22
  )
  
  # define input genotype file prefix
  input_prefix <- paste0(
    "data/LDREF/1000G.EUR.", chr
  )
  
  # define output genotype file prefix
  output_prefix <- paste0(
    "processed/genome_wide_cis_eqtl/chr",
    chr,
    "_genotype"
  )
  
  # define matched individual file
  keep_file <- paste0(
    "processed/genome_wide_cis_eqtl/",
    "matched_individuals.txt"
  )
  
  # display current chromosome
  message("Preparing chromosome ", chr)
  
  # extract genotype measurements using PLINK2
  plink_status <- system2(
    plink,
    args = c(
      "--bfile", input_prefix,
      "--keep", keep_file,
      "--export", "A",
      "--out", output_prefix
    )
  )
  
  # enforce successful PLINK2 execution and file creation
  stopifnot(
    plink_status == 0,
    file.exists(paste0(output_prefix, ".raw"))
  )
  
  # --------------------------------------------------
  # load genotype (.raw) file and verify individual alignment with gene exp

  # individual alignment: genotype measurements correspond to the same 
                          # individuals, in same order, as expression_matrix
  
  # load chr-specific genotype measurements
  genotype <- read.table(
    paste0(output_prefix, ".raw"),
    header = TRUE,
    check.names = FALSE
  )
  
  # verify number of retained individuals
  stopifnot(
    nrow(genotype) == length(shared_IDs)
  )
  
  # verify absence of duplicate individual identifiers
  stopifnot(
    !anyDuplicated(genotype$IID)
  )
  
  # verify individual alignment with matched individuals
  stopifnot(
    identical(
      genotype$IID,
      shared_IDs
    )
  )
  
  # verify individual alignment with gene exp matrix
  stopifnot(
    identical(
      genotype$IID,
      colnames(expression_matrix)
    )
  )
  
  # summarize loaded genotype data
  message("Number of individuals: ", nrow(genotype))
  message("Number of SNPs: ", ncol(genotype) - 6)
  
  # --------------------------------------------------
  # SNP alignment: genotype measurements correspond to the correct SNP 
                  # identifiers and genomic positions in (.bim)
  
  # match genotype measurements to SNP information
  
  # load chr-specific SNP information
  bim <- read.table(
    paste0(input_prefix, ".bim"),
    header = FALSE
  )
  
  # assign column names
  colnames(bim) <- c(
    "CHR", "SNP", "CM", "BP", "A1", "A2"
  )
  
  # verify chr identity
  stopifnot(
    all(bim$CHR == chr)
  )
  
  # verify absence of missing SNP positions
  stopifnot(
    !anyNA(bim$BP)
  )
  
  # verify number of SNPs matches genotype data
  stopifnot(
    nrow(bim) == ncol(genotype) - 6
  )
  
  # extract SNP col names (exclude individual metadata)
  genotype_snp_names <- colnames(genotype)[-(1:6)]
  
  # extract SNP identifiers by removing counted allele suffix
  genotype_snp_IDs <- sub(
    "_[^_]+$",
    "",
    genotype_snp_names
  )
  
  # extract counted alleles
  counted_alleles <- sub(
    "^.*_",
    "",
    genotype_snp_names
  )
  
  # verify absence of duplicate SNP identifiers
  stopifnot(
    !anyDuplicated(genotype_snp_IDs),
    !anyDuplicated(bim$SNP)
  )
  
  # verify SNP identifier alignment
  stopifnot(
    identical(
      genotype_snp_IDs,
      bim$SNP
    )
  )
  
  # verify counted alleles correspond to valid SNP alleles
  stopifnot(
    all(
      counted_alleles == bim$A1 |
        counted_alleles == bim$A2
    )
  )
  
  # summarize SNP and allele matching
  message("SNP identifier alignment: TRUE")
  
  message(
    "Proportion of counted alleles corresponding to A1: ",
    mean(counted_alleles == bim$A1)
  )
  
  message(
    "Proportion of counted alleles corresponding to A2: ",
    mean(counted_alleles == bim$A2)
  )
  
  # --------------------------------------------------
  # construct SNP information and numerical genotype matrix for each chr
  
  # SNP info matrix:
    # rows = SNPs
    # cols = info {IDs, genomic positions, allele info, etc}
  
  # construct chr-specific SNP info
  snp_info <- bim
  
  # assign counted alleles
  snp_info$counted_allele <- counted_alleles
  
  # identify other alleles
  snp_info$other_allele <- ifelse(
    counted_alleles == bim$A1,
    bim$A2,
    bim$A1
  )
  
  # genotype matrix:
    # rows = individuals
    # cols = SNPs
    # each entry is the genotype value {0,1,2} of the individual-gene
  
  # construct numerical genotype matrix
  genotype_matrix <- as.matrix(
    genotype[, -(1:6)]
  )
  
  # assign individual identifiers as row names
  rownames(genotype_matrix) <- genotype$IID
  
  # assign SNP identifiers as column names
  colnames(genotype_matrix) <- genotype_snp_IDs
  
  # verify individual alignment with gene exp matrix
  stopifnot(
    identical(
      rownames(genotype_matrix),
      colnames(expression_matrix)
    )
  )
  
  # verify SNP alignment with SNP information
  stopifnot(
    identical(
      colnames(genotype_matrix),
      snp_info$SNP
    )
  )
  
  # verify numerical genotype measurements
  stopifnot(
    is.numeric(genotype_matrix)
  )
  
  # summarize constructed objects
  
  # [SNPs, SNP info]
  message(
    "SNP information dimensions: ",
    nrow(snp_info), " x ", ncol(snp_info)
  )
  
  # [individuals, SNPs]
  message(
    "Genotype matrix dimensions: ", 
    nrow(genotype_matrix), " x ", ncol(genotype_matrix)
  ) 
  
  # --------------------------------------------------
  # Before LR, we need to find whether genotype measurements are suitable
    # 1. valid genotypes {0,1,2}
    # 2. missing genotype
    # 3. genotype variability - are there SNPs which all 344 individuals have the same genotype?
  
  # verify all non-missing genotype measurements are valid
  stopifnot(
    all(
      genotype_matrix %in% c(0, 1, 2) |
        is.na(genotype_matrix)
    )
  )
  
  # calculate number of missing measurements per SNP
  missing_per_snp <- colSums(
    is.na(genotype_matrix)
  )
  
  # summarize missing genotype measurements
  message(
    "Total missing genotype measurements: ",
    sum(missing_per_snp)
  )
  
  message(
    "Number of SNPs with missing measurements: ",
    sum(missing_per_snp > 0)
  )
  
  # calculate genotype variance for each SNP
  snp_variances <- apply(
    genotype_matrix,
    2,
    var,
    na.rm = TRUE
  )
  
  # verify SNP variance alignment with SNP info
  stopifnot(
    identical(
      names(snp_variances),
      snp_info$SNP
    )
  )
  
  # summarize SNP genotype variation
  message(
    "Number of SNPs without genotype variation: ",
    sum(snp_variances == 0, na.rm = TRUE)
  )
  
  message(
    "Number of SNPs with genotype variation: ",
    sum(snp_variances > 0, na.rm = TRUE)
  )
  
  message(
    "Number of SNPs with undefined variance: ",
    sum(is.na(snp_variances))
  )
  
  # --------------------------------------------------
  # identify SNPs eligible for LR
  
  eligible_snps <- (
    missing_per_snp == 0 &
      !is.na(snp_variances) &
      snp_variances > 0
  )
  
  # verify eligibility alignment with SNP information
  stopifnot(
    identical(
      names(eligible_snps),
      snp_info$SNP
    )
  )
  
  # summarize SNP eligibility
  message(
    "Number of eligible SNPs: ",
    sum(eligible_snps)
  )
  
  message(
    "Number of ineligible SNPs: ",
    sum(!eligible_snps)
  )
  
  # --------------------------------------------------
  # last checks
  
  # append genotype quality and eligibility information
  snp_info$genotype_variance <- snp_variances
  snp_info$n_missing <- missing_per_snp
  snp_info$eligible <- eligible_snps
  
  # inspect final SNP information dimensions: [SNPs, SNP info + 3]
  message(
    "Final SNP information dimensions: ",
    nrow(snp_info), " x ", ncol(snp_info)
  )
  
  # enforce final genotype and SNP alignment
  stopifnot(
    identical(
      rownames(genotype_matrix),
      colnames(expression_matrix)
    ),
    identical(
      colnames(genotype_matrix),
      snp_info$SNP
    ),
    identical(
      names(snp_variances),
      snp_info$SNP
    ),
    is.numeric(genotype_matrix),
    !anyNA(snp_info$eligible)
  )
  
  # return list of two objects: snp_info matrix and genotype_matrix for each chr
  return(
    list(
      snp_info = snp_info,
      genotype_matrix = genotype_matrix
    )
  )
  
}


# ==========================================================
# Step 6: Generalized single-gene cis-eQTL mapping
# ==========================================================


# ------------------------------------ 6a ------------------------------------
# Define generalized single-gene mapping function

# The vectorized linear regression implementation was
# previously validated against R's lm() function using
# 628 eligible cis-SNPs.

map_gene_eqtl <- function(
    current_gene,
    chr_snp_info,
    chr_genotype_matrix,
    chr_expression_matrix
) {
  
  # identify eligible cis-SNPs
  eligible_cis_snp_idx <- which(
    chr_snp_info$BP >= current_gene$cis_start &
      chr_snp_info$BP <= current_gene$cis_end &
      chr_snp_info$eligible
  )
  
  # skip genes without eligible cis-SNPs
  if (length(eligible_cis_snp_idx) == 0) {
    return(NULL)
  }
  
  # extract gene exp measurements
  y <- chr_expression_matrix[
    current_gene$gene_ID,
  ]
  
  # skip genes with invalid exp measurements
    # genes that have missing or non-finite exp measurements
  if (!all(is.finite(y)) || var(y) <= 0) {
    return(NULL)
  }
  
  # extract eligible cis-SNP genotype measurements
  X <- chr_genotype_matrix[
    ,
    eligible_cis_snp_idx,
    drop = FALSE
  ]
  
  # extract corresponding SNP information
  cis_snp_info <- chr_snp_info[
    eligible_cis_snp_idx,
    ,
    drop = FALSE
  ]
  
  # verify identifier alignment
  stopifnot(
    identical(rownames(X), names(y)),
    identical(colnames(X), cis_snp_info$SNP)
  )
  
  # number of observations
  n <- length(y)
  
  # center genotype and expression measurements
  X_centered <- sweep(X, 2, colMeans(X), "-")
  y_centered <- y - mean(y)
  
  # calculate sums of squares and cross-products
  Sxx <- colSums(X_centered^2)
  Syy <- sum(y_centered^2)
  Sxy <- colSums(X_centered * y_centered)
  
  # estimate regression slopes
  beta_vec <- Sxy / Sxx
  
  # calculate residual sum of squares
  RSS_vec <- colSums(
    (y_centered - sweep(X_centered, 2, beta_vec, "*"))^2
  )
  
  # estimate standard errors
  se_vec <- sqrt((RSS_vec / (n - 2)) / Sxx)
  
  # calculate t-statistics
  t_stat_vec <- beta_vec / se_vec
  
  # calculate two-sided p-values
  p_value_vec <- 2 * pt(-abs(t_stat_vec), df = n - 2)
  
  # calculate coefficients of determination
  r_squared_vec <- 1 - RSS_vec / Syy
  
  # construct association results
  gene_results <- data.frame(
    gene_ID = current_gene$gene_ID,
    CHR = cis_snp_info$CHR,
    SNP = cis_snp_info$SNP,
    BP = cis_snp_info$BP,
    counted_allele = cis_snp_info$counted_allele,
    other_allele = cis_snp_info$other_allele,
    beta = unname(beta_vec),
    se = unname(se_vec),
    t_stat = unname(t_stat_vec),
    p_value = unname(p_value_vec),
    r_squared = unname(r_squared_vec),
    n = n
  )
  
  return(gene_results)
}


# ==========================================================
# Step 7: Generalized chromosome-wide cis-eQTL mapping
# ==========================================================


# ------------------------------------ 7a ------------------------------------
# Define generalized chromosome-wide mapping function (all genes one chr)


map_chromosome_eqtl <- function(
    chr,
    gene_info,
    expression_matrix,
    chr_snp_info,
    chr_genotype_matrix
) {
  
  # extract chr-specific gene information
  chr_gene_info <- gene_info[
    gene_info$Chr == chr,
    ,
    drop = FALSE
  ]
  
  # determine number of genes
  n_genes <- nrow(chr_gene_info)
  
  # handle chr without available genes
  if (n_genes == 0) {
    return(NULL)
  }
  
  # extract chr-specific exp measurements
  chr_expression_matrix <- expression_matrix[
    chr_gene_info$gene_ID,
    ,
    drop = FALSE
  ]
  
  # enforce essential data alignment requirements
  stopifnot(
    all(chr_snp_info$CHR == chr),
    identical(
      rownames(chr_expression_matrix),
      chr_gene_info$gene_ID
    ),
    identical(
      colnames(chr_genotype_matrix),
      chr_snp_info$SNP
    ),
    identical(
      rownames(chr_genotype_matrix),
      colnames(chr_expression_matrix)
    )
  )
  
  # initialize list to store gene-specific association results
  chr_gene_results <- vector("list", n_genes)
  
  names(chr_gene_results) <- chr_gene_info$gene_ID
  
  # iterate through all chr-specific genes
  for (i in seq_len(n_genes)) {
    
    # perform single-gene cis-eQTL mapping
    chr_gene_results[i] <- list(
      map_gene_eqtl(
        current_gene = chr_gene_info[i, ],
        chr_snp_info = chr_snp_info,
        chr_genotype_matrix = chr_genotype_matrix,
        chr_expression_matrix = chr_expression_matrix
      )
    )
    
    # report progress every 50 genes
    if (i %% 50 == 0 || i == n_genes) {
      cat(
        "Chromosome", chr, ":",
        "Processed", i, "of", n_genes, "genes\n"
      )
    }
  }
  
  # identify skipped genes
  skipped_genes <- sapply(chr_gene_results, is.null)
  
  # determine number of associations per gene
  n_associations <- sapply(chr_gene_results, NROW)
  
  # combine gene-specific association results
  chr_results <- do.call(rbind, chr_gene_results)
  
  # reset row names
  if (!is.null(chr_results)) {
    rownames(chr_results) <- NULL
  }
  
  # return chromosome-wide mapping results
  return(list(
    results = chr_results,
    n_genes = n_genes,
    n_tested_genes = sum(!skipped_genes),
    n_skipped_genes = sum(skipped_genes),
    skipped_gene_IDs = names(chr_gene_results)[skipped_genes],
    n_associations = n_associations,
    total_associations = sum(n_associations)
  ))
}


# ==========================================================
# Step 8: Genome-wide cis-eQTL mapping
# ==========================================================


# ------------------------------------ 8a ------------------------------------
# Prepare for genome-wide cis-eQTL mapping


# specify autosomal chromosomes
chromosomes <- 1:22

# inspect number of available genes per chromosome
table(gene_info$Chr)

# construct chromosome-specific PLINK file prefixes
input_prefixes <- paste0(
  "data/LDREF/1000G.EUR.",
  chromosomes
)

# verify required PLINK files exist
all(file.exists(paste0(input_prefixes, ".bed")))
all(file.exists(paste0(input_prefixes, ".bim")))
all(file.exists(paste0(input_prefixes, ".fam")))

# enforce availability of required PLINK files
stopifnot(
  all(file.exists(paste0(input_prefixes, ".bed"))),
  all(file.exists(paste0(input_prefixes, ".bim"))),
  all(file.exists(paste0(input_prefixes, ".fam")))
)

# establish directory for association results
results_dir <- "processed/genome_wide_cis_eqtl/results"

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# verify output directory exists
dir.exists(results_dir)


# ------------------------------------ 8b ------------------------------------
# perform genome-wide cis-eQTL mapping


genome_mapping_time <- system.time({
  
  for (chr in chromosomes) {
    
    # construct chromosome-specific output file path
    output_file <- file.path(
      results_dir,
      paste0("chr", chr, "_eqtl_results.rds")
    )
    
    # skip previously completed chromosomes
    if (file.exists(output_file)) {
      cat("Chromosome", chr, "already completed. Skipping.\n")
      next
    }
    
    # report chromosome being processed
    cat("\n========================================\n")
    cat("Processing chromosome", chr, "\n")
    cat("========================================\n")
    
    # prepare chromosome-specific genotype data
    genotype_time <- system.time({
      
      chr_prepared <- prepare_genotype(chr)
      
    })
    
    # perform chromosome-wide cis-eQTL mapping
    mapping_time <- system.time({
      
      chr_mapping <- map_chromosome_eqtl(
        chr = chr,
        gene_info = gene_info,
        expression_matrix = expression_matrix,
        chr_snp_info = chr_prepared$snp_info,
        chr_genotype_matrix = chr_prepared$genotype_matrix
      )
      
    })
    
    # record chromosome and computation times
    chr_mapping$chr <- chr
    chr_mapping$genotype_time <- unname(genotype_time["elapsed"])
    chr_mapping$mapping_time <- unname(mapping_time["elapsed"])
    
    # verify total number of association results
    stopifnot(
      NROW(chr_mapping$results) ==
        chr_mapping$total_associations
    )
    
    # save chromosome-specific mapping results
    temporary_file <- paste0(output_file, ".tmp")
    
    saveRDS(
      chr_mapping,
      file = temporary_file
    )
    
    # finalize output file after successful saving
    stopifnot(file.rename(temporary_file, output_file))
    
    # report chromosome-specific mapping summary
    cat("\nChromosome", chr, "completed\n")
    cat("Genes tested:", chr_mapping$n_tested_genes, "\n")
    cat("Genes skipped:", chr_mapping$n_skipped_genes, "\n")
    cat("Associations tested:", chr_mapping$total_associations, "\n")
    cat("Genotype preparation time:", chr_mapping$genotype_time, "seconds\n")
    cat("Mapping time:", chr_mapping$mapping_time, "seconds\n")
    cat("Results saved to:", output_file, "\n")
    
    # remove chromosome-specific objects from memory
    rm(chr_prepared, chr_mapping)
    
    # perform garbage collection
    gc()
  }
  
})


# ------------------------------------ 8c ------------------------------------
# inspect genome-wide mapping outcomes


# inspect total computation time
genome_mapping_time

# identify saved chromosome-specific results
result_files <- file.path(
  results_dir,
  paste0("chr", chromosomes, "_eqtl_results.rds")
)

# inspect number of completed chromosomes
sum(file.exists(result_files))

# verify all chromosomes completed
all(file.exists(result_files))

# inspect total storage occupied by association results (GB)
sum(file.info(result_files)$size) / 1024^3


# ==========================================================
# Step 9: Construct genome-wide mapping summary
# ==========================================================


# ------------------------------------ 9a ------------------------------------
# Construct chromosome-specific mapping summaries


# initialize list to store chr-specific summaries
chromosome_summaries <- vector("list", length(chromosomes))


# retrieve mapping summary for each chr
for (i in seq_along(chromosomes)) {
  
  # retrieve current chr
  chr <- chromosomes[i]
  
  # load chr-specific mapping results
  chr_mapping <- readRDS(result_files[i])
  
  # construct chr-specific summary
  chromosome_summaries[[i]] <- data.frame(
    CHR = chr,
    n_genes = chr_mapping$n_genes,
    n_tested_genes = chr_mapping$n_tested_genes,
    n_skipped_genes = chr_mapping$n_skipped_genes,
    total_associations = chr_mapping$total_associations
  )
  
  # release chr-specific mapping results
  rm(chr_mapping)
  gc()
}


# ------------------------------------ 9b ------------------------------------
# Combine chromosome-specific mapping summaries


# combine chr-specific summaries
genome_mapping_summary <- do.call(
  rbind,
  chromosome_summaries
)

# inspect genome-wide mapping summary
genome_mapping_summary


# ------------------------------------ 9c ------------------------------------
# inspect and validate genome-wide mapping totals


dim(genome_mapping_summary) # expect [22, 5]

# inspect total number of available genes
sum(genome_mapping_summary$n_genes)

# inspect total number of successfully tested genes
sum(genome_mapping_summary$n_tested_genes)

# inspect total number of skipped genes
sum(genome_mapping_summary$n_skipped_genes)

# inspect total number of SNP-gene associations tested
sum(genome_mapping_summary$total_associations)

# verify all available genes are accounted for
stopifnot(
  sum(genome_mapping_summary$n_genes) == nrow(gene_info),
  
  all(
    genome_mapping_summary$n_genes ==
      genome_mapping_summary$n_tested_genes +
      genome_mapping_summary$n_skipped_genes
  )
)


# ==========================================================
# Step 10: Multiple testing correction (association-level)
# ==========================================================


# ------------------------------------ 10a ------------------------------------
# retrieve genome-wide p-values


# initialize list to store chromosome-specific p-values
chromosome_p_values <- vector("list", length(chromosomes))

names(chromosome_p_values) <- chromosomes


# retrieve p-values from each chromosome
for (i in seq_along(chromosomes)) {
  
  # load chromosome-specific mapping results
  chr_mapping <- readRDS(result_files[i])
  
  # extract p-values
  chromosome_p_values[[i]] <- chr_mapping$results$p_value
  
  # release chromosome-specific mapping results
  rm(chr_mapping)
  gc()
}

# combine chromosome-specific p-values
genome_p_values <- unlist(
  chromosome_p_values,
  use.names = FALSE
)

# inspect number of genome-wide p-values
length(genome_p_values)

# inspect distribution of genome-wide p-values
summary(genome_p_values)

# inspect memory occupied by genome-wide p-values (MiB)
as.numeric(object.size(genome_p_values)) / 1024^2

# verify chromosome-specific p-value counts
stopifnot(
  all(
    lengths(chromosome_p_values) ==
      genome_mapping_summary$total_associations
  )
)

# verify genome-wide p-values
stopifnot(
  length(genome_p_values) ==
    sum(genome_mapping_summary$total_associations),
  
  all(is.finite(genome_p_values)),
  
  all(genome_p_values >= 0 & genome_p_values <= 1)
)


# ------------------------------------ 10b ------------------------------------
# perform genome-wide multiple hypothesis testing correction


# specify significance level
alpha <- 0.05

# determine total number of hypothesis tests
m <- length(genome_p_values)


# perform Bonferroni correction
bonferroni_p_values <- p.adjust(
  genome_p_values,
  method = "bonferroni"
)

# perform Benjamini-Hochberg correction
bh_p_values <- p.adjust(
  genome_p_values,
  method = "BH"
)


# inspect Bonferroni-adjusted significance threshold
alpha / m

# inspect distribution of adjusted p-values
summary(bonferroni_p_values)
summary(bh_p_values)

# number of nominally significant associations
sum(genome_p_values <= alpha)

# number of significant associations after Bonferroni correction
sum(bonferroni_p_values <= alpha)

# number of significant associations after BH correction
sum(bh_p_values <= alpha)

# inspect minimum genome-wide p-value
min(genome_p_values)

# inspect number of exact zero p-values
sum(genome_p_values == 0)


# ==========================================================
# Step 11: Assign adjusted p-values to original results
# ==========================================================


# ------------------------------------ 11a ------------------------------------
# Determine chromosome-specific index boundaries


# determine number of associations per chromosome
chr_association_counts <- lengths(chromosome_p_values)

# determine ending index of each chromosome
chr_end_idx <- cumsum(chr_association_counts)

# determine starting index of each chromosome
chr_start_idx <- c(
  1,
  head(chr_end_idx, -1) + 1
)

# construct chromosome-specific index information
chr_index_info <- data.frame(
  CHR = chromosomes,
  n_associations = chr_association_counts,
  start_idx = chr_start_idx,
  end_idx = chr_end_idx
)

# inspect chromosome-specific index information
chr_index_info

# verify chromosome-specific index lengths
stopifnot(
  all(
    chr_end_idx - chr_start_idx + 1 ==
      chr_association_counts
  ),
  
  tail(chr_end_idx, 1) ==
    length(genome_p_values)
)


# ------------------------------------ 11b ------------------------------------
# Prepare corrected results directory


# specify corrected results directory
corrected_results_dir <- file.path(
  results_dir,
  "corrected"
)

# create output directory
dir.create(
  corrected_results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# construct chromosome-specific output file paths
corrected_result_files <- file.path(
  corrected_results_dir,
  paste0("chr", chromosomes, "_eqtl_corrected.rds")
)

# verify output directory exists
dir.exists(corrected_results_dir)


# ------------------------------------ 11c ------------------------------------
# Assign and save adjusted p-values for all chromosomes


correction_time <- system.time({
  
  for (i in seq_along(chromosomes)) {
    
    chr <- chromosomes[i]
    
    # load original chromosome-specific mapping results
    chr_corrected <- readRDS(result_files[i])
    
    # identify corresponding genome-wide indices
    idx <- chr_start_idx[i]:chr_end_idx[i]
    
    # verify original p-value alignment
    stopifnot(
      identical(
        chr_corrected$results$p_value,
        genome_p_values[idx]
      ),
      all(chr_corrected$results$CHR == chr)
    )
    
    # assign Bonferroni-adjusted p-values
    chr_corrected$results$p_bonferroni <-
      bonferroni_p_values[idx]
    
    # assign BH-adjusted p-values
    chr_corrected$results$p_BH <-
      bh_p_values[idx]
    
    # save corrected results to temporary file
    temporary_file <- paste0(
      corrected_result_files[i],
      ".tmp"
    )
    
    saveRDS(
      chr_corrected,
      file = temporary_file
    )
    
    # rename after successful save
    stopifnot(
      file.rename(
        temporary_file,
        corrected_result_files[i]
      )
    )
    
    # report progress
    cat(
      "Chromosome", chr,
      ": Corrected results saved.\n"
    )
    
    # release memory
    rm(chr_corrected, idx)
    gc()
  }
})


# ------------------------------------ 11d ------------------------------------
# Inspect and validate saved corrected results


# inspect computation time
correction_time

# inspect number of saved corrected chromosomes
sum(file.exists(corrected_result_files))

# verify all corrected results were saved
stopifnot(
  all(file.exists(corrected_result_files))
)

# inspect total storage occupied by corrected results (GiB)
sum(
  file.info(corrected_result_files)$size
) / 1024^3

# verify saved adjusted p-values across all chromosomes

for (i in seq_along(chromosomes)) {
  
  # load saved corrected association results
  chr_corrected <- readRDS(corrected_result_files[i])
  
  # identify corresponding genome-wide indices
  idx <- chr_start_idx[i]:chr_end_idx[i]
  
  # verify nominal and adjusted p-value alignment
  stopifnot(
    all(chr_corrected$results$CHR == chromosomes[i]),
    
    identical(
      chr_corrected$results$p_value,
      genome_p_values[idx]
    ),
    
    identical(
      chr_corrected$results$p_bonferroni,
      bonferroni_p_values[idx]
    ),
    
    identical(
      chr_corrected$results$p_BH,
      bh_p_values[idx]
    )
  )
  
  # report successful validation
  cat("Chromosome", chromosomes[i], ": Validation passed.\n")
  
  # release chromosome-specific objects
  rm(chr_corrected, idx)
  gc()
}


# ==========================================================
# Step 12: Construct chromosome-level summary
# ==========================================================


# ------------------------------------ 12a ------------------------------------
# Initialize chromosome-level summary


# initialize chromosome-level summary
chromosome_summary <- genome_mapping_summary

# initialize number of nominally significant associations
chromosome_summary$n_nominal <- 0L

# initialize number of Bonferroni-significant associations
chromosome_summary$n_bonferroni <- 0L

# initialize number of BH-significant associations
chromosome_summary$n_BH <- 0L

# inspect initialized chromosome-level summary
head(chromosome_summary)


# ------------------------------------ 12b ------------------------------------
# summarize statistical significance per chromosome


for (i in seq_along(chromosomes)) {
  
  # identify current chromosome
  chr <- chromosomes[i]
  
  # load corrected chromosome-specific results
  chr_corrected <- readRDS(corrected_result_files[i])
  
  # extract association results
  chr_results <- chr_corrected$results
  
  # verify chromosome and number of associations
  stopifnot(
    chromosome_summary$CHR[i] == chr,
    all(chr_results$CHR == chr),
    nrow(chr_results) ==
      chromosome_summary$total_associations[i]
  )
  
  # count nominally significant associations
  chromosome_summary$n_nominal[i] <- sum(
    chr_results$p_value <= alpha
  )
  
  # count Bonferroni-significant associations
  chromosome_summary$n_bonferroni[i] <- sum(
    chr_results$p_bonferroni <= alpha
  )
  
  # count BH-significant associations
  chromosome_summary$n_BH[i] <- sum(
    chr_results$p_BH <= alpha
  )
  
  # report progress
  cat("Chromosome", chr, ": Summary completed.\n")
  
  # release memory
  rm(chr_corrected, chr_results)
  gc()
}


# ------------------------------------ 12c ------------------------------------
# Inspect and validate association-level summary


# inspect dimensions
dim(chromosome_summary)

# inspect chromosome-level summary
chromosome_summary

# inspect total number of nominally significant associations
sum(chromosome_summary$n_nominal)

# inspect total number of Bonferroni-significant associations
sum(chromosome_summary$n_bonferroni)

# inspect total number of BH-significant associations
sum(chromosome_summary$n_BH)

# verify chromosome-level summary reproduces genome-wide counts
stopifnot(
  sum(chromosome_summary$n_nominal) ==
    sum(genome_p_values <= alpha),
  
  sum(chromosome_summary$n_bonferroni) ==
    sum(bonferroni_p_values <= alpha),
  
  sum(chromosome_summary$n_BH) ==
    sum(bh_p_values <= alpha)
)


# ------------------------------------ 12d ------------------------------------
# initialize unique significant SNP and gene counts


# initialize number of unique tested SNPs
chromosome_summary$n_tested_snps <- 0L

# initialize number of unique significant SNPs
chromosome_summary$n_snps_nominal <- 0L
chromosome_summary$n_snps_bonferroni <- 0L
chromosome_summary$n_snps_BH <- 0L

# initialize number of unique significant genes
chromosome_summary$n_genes_nominal <- 0L
chromosome_summary$n_genes_bonferroni <- 0L
chromosome_summary$n_genes_BH <- 0L


# ------------------------------------ 12e ------------------------------------
# summarize unique significant SNPs and genes per chr


for (i in seq_along(chromosomes)) {
  
  # identify current chromosome
  chr <- chromosomes[i]
  
  # load corrected chromosome-specific results
  chr_corrected <- readRDS(corrected_result_files[i])
  
  # extract association results
  chr_results <- chr_corrected$results
  
  # identify significant associations
  nominal_idx <- chr_results$p_value <= alpha
  bonferroni_idx <- chr_results$p_bonferroni <= alpha
  bh_idx <- chr_results$p_BH <= alpha
  
  # count unique tested SNPs
  chromosome_summary$n_tested_snps[i] <- length(
    unique(chr_results$SNP)
  )
  
  # count unique nominally significant SNPs
  chromosome_summary$n_snps_nominal[i] <- length(
    unique(chr_results$SNP[nominal_idx])
  )
  
  # count unique Bonferroni-significant SNPs
  chromosome_summary$n_snps_bonferroni[i] <- length(
    unique(chr_results$SNP[bonferroni_idx])
  )
  
  # count unique BH-significant SNPs
  chromosome_summary$n_snps_BH[i] <- length(
    unique(chr_results$SNP[bh_idx])
  )
  
  # count unique nominally significant genes
  chromosome_summary$n_genes_nominal[i] <- length(
    unique(chr_results$gene_ID[nominal_idx])
  )
  
  # count unique Bonferroni-significant genes
  chromosome_summary$n_genes_bonferroni[i] <- length(
    unique(chr_results$gene_ID[bonferroni_idx])
  )
  
  # count unique BH-significant genes
  chromosome_summary$n_genes_BH[i] <- length(
    unique(chr_results$gene_ID[bh_idx])
  )
  
  # report progress
  cat("Chromosome", chr, ": Summary expanded.\n")
  
  # release memory
  rm(chr_corrected, chr_results,
     nominal_idx, bonferroni_idx, bh_idx)
  gc()
}


# ------------------------------------ 12f ------------------------------------
# Inspect and validate expanded chromosome-level summary


# inspect dimensions
dim(chromosome_summary)

# inspect expanded summary
chromosome_summary

# inspect total number of unique tested SNPs
sum(chromosome_summary$n_tested_snps)

# inspect significant SNP counts
sum(chromosome_summary$n_snps_nominal)
sum(chromosome_summary$n_snps_bonferroni)
sum(chromosome_summary$n_snps_BH)

# inspect significant gene counts
sum(chromosome_summary$n_genes_nominal)
sum(chromosome_summary$n_genes_bonferroni)
sum(chromosome_summary$n_genes_BH)

# verify unique SNP and gene counts
stopifnot(
  
  all(chromosome_summary$n_snps_bonferroni <=
        chromosome_summary$n_snps_BH),
  
  all(chromosome_summary$n_snps_BH <=
        chromosome_summary$n_snps_nominal),
  
  all(chromosome_summary$n_snps_nominal <=
        chromosome_summary$n_tested_snps),
  
  all(chromosome_summary$n_genes_bonferroni <=
        chromosome_summary$n_genes_BH),
  
  all(chromosome_summary$n_genes_BH <=
        chromosome_summary$n_genes_nominal),
  
  all(chromosome_summary$n_genes_nominal <=
        chromosome_summary$n_tested_genes)
)


# ==========================================================
# Step 13: Construct gene-level summary
# ==========================================================


# ------------------------------------ 13a ------------------------------------
# Define generalized gene-level summary function


summarize_gene_eqtl <- function(gene_results, alpha = 0.05) {
  
  # construct gene-level summary
  gene_summary <- data.frame(
    
    gene_ID = gene_results$gene_ID[1],
    
    CHR = gene_results$CHR[1],
    
    n_tested_snps = nrow(gene_results),
    
    n_nominal = sum(
      gene_results$p_value <= alpha
    ),
    
    n_bonferroni = sum(
      gene_results$p_bonferroni <= alpha
    ),
    
    n_BH = sum(
      gene_results$p_BH <= alpha
    ),
    
    min_p_value = min(
      gene_results$p_value
    ),
    
    min_p_bonferroni = min(
      gene_results$p_bonferroni
    ),
    
    min_p_BH = min(
      gene_results$p_BH
    )
  )
  
  return(gene_summary)
}


# ------------------------------------ 13b ------------------------------------
# generalize gene-level summarization across all chromosomes


# initialize chromosome-specific gene summary list
chromosome_gene_summaries <- vector(
  "list",
  length(chromosomes)
)

# assign chromosome identifiers
names(chromosome_gene_summaries) <- chromosomes

# summarize genes across all chromosomes
gene_summary_time <- system.time({
  
  for (i in seq_along(chromosomes)) {
    
    # identify current chromosome
    chr <- chromosomes[i]
    
    # load corrected chromosome-specific results
    chr_corrected <- readRDS(
      corrected_result_files[i]
    )
    
    # extract association results
    chr_results <- chr_corrected$results
    
    # group association results by gene
    chr_grouped_results <- split(
      chr_results,
      chr_results$gene_ID
    )
    
    # summarize all tested genes
    chr_gene_summary_list <- lapply(
      chr_grouped_results,
      summarize_gene_eqtl,
      alpha = alpha
    )
    
    # combine gene-specific summaries
    chr_gene_summary <- do.call(
      rbind,
      chr_gene_summary_list
    )
    
    # reset row names
    rownames(chr_gene_summary) <- NULL
    
    # verify number of summarized genes
    stopifnot(
      nrow(chr_gene_summary) ==
        chromosome_summary$n_tested_genes[
          chromosome_summary$CHR == chr
        ]
    )
    
    # retain chromosome-specific gene summary
    chromosome_gene_summaries[[i]] <- chr_gene_summary
    
    # report progress
    cat(
      "Chromosome", chr,
      ": Gene summary completed.\n"
    )
    
    # release memory
    rm(
      chr_corrected,
      chr_results,
      chr_grouped_results,
      chr_gene_summary_list,
      chr_gene_summary
    )
    
    gc()
  }
})


# ------------------------------------ 13c ------------------------------------
# construct genome-wide gene-level summary


# inspect computation time
gene_summary_time

# inspect number of chromosome-specific summaries
length(chromosome_gene_summaries)

# combine chromosome-specific gene summaries
genome_gene_summary <- do.call(
  rbind,
  chromosome_gene_summaries
)

# reset row names
rownames(genome_gene_summary) <- NULL

# inspect dimensions
dim(genome_gene_summary) # [14522 genes, 9]

# inspect first few gene summaries
head(genome_gene_summary)

# inspect last few gene summaries
tail(genome_gene_summary)

# inspect memory occupied by gene-level summary (MiB)
as.numeric(object.size(genome_gene_summary)) / 1024^2


# ------------------------------------ 13d ------------------------------------
# validate genome-wide gene-level summary


# inspect number of unique summarized genes
length(unique(genome_gene_summary$gene_ID))

# inspect total tested associations
sum(genome_gene_summary$n_tested_snps)

# inspect significant association counts
sum(genome_gene_summary$n_nominal)
sum(genome_gene_summary$n_bonferroni)
sum(genome_gene_summary$n_BH)

# inspect significant gene counts
sum(genome_gene_summary$n_nominal > 0)
sum(genome_gene_summary$n_bonferroni > 0)
sum(genome_gene_summary$n_BH > 0)

# verify genome-wide gene-level summary
stopifnot(
  
  nrow(genome_gene_summary) ==
    sum(chromosome_summary$n_tested_genes),
  
  anyDuplicated(genome_gene_summary$gene_ID) == 0,
  
  sum(genome_gene_summary$n_tested_snps) ==
    sum(chromosome_summary$total_associations),
  
  sum(genome_gene_summary$n_nominal) ==
    sum(chromosome_summary$n_nominal),
  
  sum(genome_gene_summary$n_bonferroni) ==
    sum(chromosome_summary$n_bonferroni),
  
  sum(genome_gene_summary$n_BH) ==
    sum(chromosome_summary$n_BH),
  
  sum(genome_gene_summary$n_nominal > 0) ==
    sum(chromosome_summary$n_genes_nominal),
  
  sum(genome_gene_summary$n_bonferroni > 0) ==
    sum(chromosome_summary$n_genes_bonferroni),
  
  sum(genome_gene_summary$n_BH > 0) ==
    sum(chromosome_summary$n_genes_BH)
)


# ==========================================================
# Step 14: Construct overall genome-wide summary
# ==========================================================


# ------------------------------------ 14a ------------------------------------
# Construct summary of genome-wide mapping outcomes


# construct summary of genome-wide mapping outcomes
genome_summary <- data.frame(
  
  significance_method = c(
    "Nominal",
    "Bonferroni",
    "Benjamini-Hochberg"
  ),
  
  n_associations = c(
    sum(chromosome_summary$n_nominal),
    sum(chromosome_summary$n_bonferroni),
    sum(chromosome_summary$n_BH)
  ),
  
  n_snps = c(
    sum(chromosome_summary$n_snps_nominal),
    sum(chromosome_summary$n_snps_bonferroni),
    sum(chromosome_summary$n_snps_BH)
  ),
  
  n_genes = c(
    sum(chromosome_summary$n_genes_nominal),
    sum(chromosome_summary$n_genes_bonferroni),
    sum(chromosome_summary$n_genes_BH)
  )
)

# inspect genome-wide summary
genome_summary


# ------------------------------------ 14b ------------------------------------
# calculate genome-wide significance percentages


# determine total number of tested associations
total_tested_associations <- sum(
  chromosome_summary$total_associations
)

# determine total number of unique tested SNPs
total_tested_snps <- sum(
  chromosome_summary$n_tested_snps
)

# determine total number of tested genes
total_tested_genes <- sum(
  chromosome_summary$n_tested_genes
)

# calculate percentage of significant associations
genome_summary$pct_associations <-
  100 * genome_summary$n_associations /
  total_tested_associations

# calculate percentage of SNPs with significant associations
genome_summary$pct_snps <-
  100 * genome_summary$n_snps /
  total_tested_snps

# calculate percentage of genes with significant associations
genome_summary$pct_genes <-
  100 * genome_summary$n_genes /
  total_tested_genes

# inspect expanded genome-wide summary
genome_summary


# ==========================================================
# Step 15: Save and verify final summary tables
# ==========================================================


# ------------------------------------ 15a ------------------------------------
# Prepare summary results directory

# specify summary results directory
summary_results_dir <- file.path(
  results_dir,
  "summaries"
)

# create output directory
dir.create(
  summary_results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# verify output directory exists
dir.exists(summary_results_dir)


# ------------------------------------ 15b ------------------------------------
# Save summary tables as RDS files


# save chromosome-level summary
saveRDS(
  chromosome_summary,
  file = file.path(
    summary_results_dir,
    "chromosome_summary.rds"
  )
)

# save genome-wide gene-level summary
saveRDS(
  genome_gene_summary,
  file = file.path(
    summary_results_dir,
    "genome_gene_summary.rds"
  )
)

# save overall genome-wide summary
saveRDS(
  genome_summary,
  file = file.path(
    summary_results_dir,
    "genome_summary.rds"
  )
)


# ------------------------------------ 15c ------------------------------------
# Export summary tables as CSV files


# export chromosome-level summary
write.csv(
  chromosome_summary,
  file = file.path(
    summary_results_dir,
    "chromosome_summary.csv"
  ),
  row.names = FALSE
)

# export genome-wide gene-level summary
write.csv(
  genome_gene_summary,
  file = file.path(
    summary_results_dir,
    "genome_gene_summary.csv"
  ),
  row.names = FALSE
)

# export overall genome-wide summary
write.csv(
  genome_summary,
  file = file.path(
    summary_results_dir,
    "genome_summary.csv"
  ),
  row.names = FALSE
)


# ------------------------------------ 15d ------------------------------------
# Inspect and verify saved summary tables


# inspect saved summary files
list.files(summary_results_dir)

# verify saved chromosome-level summary
all.equal(
  readRDS(file.path(
    summary_results_dir,
    "chromosome_summary.rds"
  )),
  chromosome_summary
)

# verify saved gene-level summary
all.equal(
  readRDS(file.path(
    summary_results_dir,
    "genome_gene_summary.rds"
  )),
  genome_gene_summary
)

# verify saved genome-wide summary
all.equal(
  readRDS(file.path(
    summary_results_dir,
    "genome_summary.rds"
  )),
  genome_summary
)


# ==========================================================
# Step 16: Visualize genome-wide cis-eQTL results
# ==========================================================


# ------------------------------------ 16a ------------------------------------
# prepare visualization output directory


# specify visualization output directory
figures_dir <- file.path(
  results_dir,
  "figures"
)

# create output directory
dir.create(
  figures_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# verify output directory exists
dir.exists(figures_dir)


# ------------------------------------ 16b ------------------------------------
# Genome-wide p-value histogram


# specify number of histogram bins
n_bins <- 50

# construct equally spaced bin boundaries
p_value_breaks <- seq(
  from = 0,
  to = 1,
  length.out = n_bins + 1
)

# inspect bin boundaries
head(p_value_breaks)

# verify number of bins
length(p_value_breaks) - 1

# determine expected frequency under global null
expected_bin_count <- total_tested_associations / n_bins

# inspect expected frequency
expected_bin_count

# inspect observed histogram frequencies
p_value_histogram <- hist(
  genome_p_values,
  breaks = p_value_breaks,
  plot = FALSE
)

# inspect frequency of first bin
p_value_histogram$counts[1]

# inspect expected frequency under global null
expected_bin_count

# calculate observed-to-expected frequency ratio
p_value_histogram$counts[1] / expected_bin_count

# verify histogram accounts for all tested associations
stopifnot(
  sum(p_value_histogram$counts) ==
    total_tested_associations
)

# define genome-wide p-value histogram plotting function
plot_p_value_histogram <- function() {
  
  # preserve original graphical parameters
  original_par <- par(no.readonly = TRUE)
  on.exit(par(original_par))
  
  # configure plot margins and axis spacing
  par(
    mar = c(5, 8, 4, 2) + 0.1,
    mgp = c(3, 1, 0)
  )
  
  hist(
    genome_p_values,
    breaks = p_value_breaks,
    freq = TRUE,
    main = "Genome-wide cis-eQTL P-value Distribution",
    xlab = "Nominal p-value",
    ylab = "",
    col = "steelblue",
    border = "white",
    xlim = c(0, 1),
    yaxt = "n"
  )
  
  # determine y-axis tick positions
  y_ticks <- axTicks(2)
  
  # construct formatted y-axis
  axis(
    side = 2,
    at = y_ticks,
    labels = format(
      y_ticks,
      big.mark = ",",
      scientific = FALSE,
      trim = TRUE
    ),
    las = 1,
    cex.axis = 0.85
  )
  
  # add y-axis title with adjusted spacing
  mtext(
    "Number of associations",
    side = 2,
    line = 5.5
  )
  
  # add expected frequency under global null
  abline(
    h = expected_bin_count,
    col = "red",
    lty = 2,
    lwd = 2
  )
  
  # add legend
  legend(
    "topright",
    legend = "Expected under global null",
    col = "red",
    lty = 2,
    lwd = 2,
    bty = "n"
  )
}

# inspect finalized histogram
plot_p_value_histogram()

# save histogram as vector PDF
pdf(
  file.path(figures_dir, "genome_p_value_histogram.pdf"),
  width = 8,
  height = 6
)

plot_p_value_histogram()

dev.off()

# save histogram as high-resolution PNG
png(
  file.path(figures_dir, "genome_p_value_histogram.png"),
  width = 8,
  height = 6,
  units = "in",
  res = 300
)

plot_p_value_histogram()

dev.off()

# inspect saved visualization files
list.files(figures_dir)


# ------------------------------------ 16c ------------------------------------
# Genome-wide Q-Q plot


# inspect number of available p-values
length(genome_p_values)

# inspect missing p-values
sum(is.na(genome_p_values))

# inspect non-finite p-values
sum(!is.finite(genome_p_values))

# inspect p-values outside valid range
sum(
  genome_p_values < 0 |
    genome_p_values > 1,
  na.rm = TRUE
)

# inspect p-values equal to zero
sum(genome_p_values == 0, na.rm = TRUE)

# inspect range of observed p-values
range(genome_p_values)


# construct observed and expected p-values

# determine total number of tested associations
n_qq <- length(genome_p_values)

# sort observed p-values in ascending order
observed_p_values <- sort(genome_p_values)

# construct expected ordered p-values under global null
expected_p_values <- seq_len(n_qq) / (n_qq + 1)

# inspect first few observed p-values
head(observed_p_values)

# inspect first few expected p-values
head(expected_p_values)

# inspect last few observed p-values
tail(observed_p_values)

# inspect last few expected p-values
tail(expected_p_values)

# verify equal vector lengths
length(observed_p_values) == length(expected_p_values)


# transform observed and expected p-values

# transform observed p-values
observed_log_p <- -log10(observed_p_values)

# transform expected p-values
expected_log_p <- -log10(expected_p_values)

# inspect first few transformed observed p-values
head(observed_log_p)

# inspect first few transformed expected p-values
head(expected_log_p)

# inspect range of transformed observed p-values
range(observed_log_p)

# inspect range of transformed expected p-values
range(expected_log_p)

# verify all transformed values are finite
stopifnot(
  all(is.finite(observed_log_p)),
  all(is.finite(expected_log_p))
)


# select representative points for Q-Q visualization

# retain all of the first 10000 ranked associations
qq_tail_indices <- seq_len(10000)

# select evenly spaced ranks across remaining associations
qq_remaining_indices <- round(
  seq(
    from = 10001,
    to = n_qq,
    length.out = 20000
  )
)

# combine selected indices
qq_indices <- c(
  qq_tail_indices,
  qq_remaining_indices
)

# inspect number of selected points
length(qq_indices)

# verify selected indices are unique
anyDuplicated(qq_indices)

# extract selected observed values
qq_observed <- observed_log_p[qq_indices]

# extract selected expected values
qq_expected <- expected_log_p[qq_indices]

# calculate percentage of points retained for visualization
100 * length(qq_indices) / n_qq

# verify selected plotting vectors
stopifnot(
  length(qq_observed) == 30000,
  length(qq_expected) == 30000,
  anyDuplicated(qq_indices) == 0,
  all(qq_indices >= 1 & qq_indices <= n_qq),
  all(is.finite(qq_observed)),
  all(is.finite(qq_expected)),
  max(qq_observed) == max(observed_log_p),
  min(qq_observed) == min(observed_log_p)
)


# calculate genomic inflation factor

# convert nominal p-values to equivalent chi-square statistics
genome_chisq_statistics <- qchisq(
  genome_p_values,
  df = 1,
  lower.tail = FALSE
)

# calculate observed median chi-square statistic
observed_median_chisq <- median(
  genome_chisq_statistics
)

# calculate expected median chi-square statistic
expected_median_chisq <- qchisq(
  0.5,
  df = 1
)

# calculate genomic inflation factor
lambda_GC <- observed_median_chisq /
  expected_median_chisq

# inspect results
observed_median_chisq
expected_median_chisq
lambda_GC


# define finalized two-panel Q-Q plotting function

plot_genome_qq <- function() {

  # preserve original graphical parameters
  original_par <- par(no.readonly = TRUE)

  on.exit(par(original_par))

  # configure two-panel layout
  par(
    mfrow = c(1, 2),
    mar = c(5, 5, 4, 2) + 0.1,
    mgp = c(3, 1, 0),
    oma = c(0, 0, 2, 0)
  )

  # construct full genome-wide Q-Q plot
  plot(
    qq_expected,
    qq_observed,
    main = "A. Full distribution",
    xlab = expression(Expected ~ -log[10](p)),
    ylab = expression(Observed ~ -log[10](p)),
    pch = 16,
    cex = 0.5,
    col = "steelblue",
    xlim = c(0, 7),
    ylim = c(0, 140),
    xaxs = "i",
    yaxs = "i"
  )

  # add reference line under global null
  abline(
    a = 0,
    b = 1,
    col = "red",
    lty = 2,
    lwd = 2
  )

  # construct zoomed genome-wide Q-Q plot
  plot(
    qq_expected,
    qq_observed,
    main = "B. Zoomed distribution",
    xlab = expression(Expected ~ -log[10](p)),
    ylab = expression(Observed ~ -log[10](p)),
    pch = 16,
    cex = 0.5,
    col = "steelblue",
    xlim = c(0, 3),
    ylim = c(0, 10),
    xaxs = "i",
    yaxs = "i"
  )

  # add reference line under global null
  abline(
    a = 0,
    b = 1,
    col = "red",
    lty = 2,
    lwd = 2
  )

  # add overall figure title
  mtext(
    "Genome-wide cis-eQTL Q-Q Plots",
    side = 3,
    outer = TRUE,
    line = 0.5,
    font = 2,
    cex = 1.2
  )
}

# inspect finalized two-panel Q-Q plot
plot_genome_qq()

# verify number of expected and observed values
length(qq_expected)
length(qq_observed)

# verify absence of missing values
sum(is.na(qq_expected))
sum(is.na(qq_observed))

# verify absence of non-finite values
sum(!is.finite(qq_expected))
sum(!is.finite(qq_observed))


# export finalized genome-wide Q-Q plots

# save Q-Q plots as vector PDF
pdf(
  file.path(figures_dir, "genome_qq_plot.pdf"),
  width = 12,
  height = 6
)

plot_genome_qq()

dev.off()


# save Q-Q plots as high-resolution PNG
png(
  file.path(figures_dir, "genome_qq_plot.png"),
  width = 12,
  height = 6,
  units = "in",
  res = 300
)

plot_genome_qq()

dev.off()


# inspect saved visualization files
list.files(figures_dir)

# inspect storage occupied by visualization files (MiB)
file.info(
  list.files(figures_dir, full.names = TRUE)
)$size / 1024^2


# ----------------------------------------------------------
# 16d: Chromosome-level significance distribution
# ----------------------------------------------------------


# ----------------------------------------------------------
# prepare chromosome-level visualization data

# extract relevant chromosome-level summary columns
chr_plot_data <- chromosome_summary[, c(
  "CHR",
  "total_associations",
  "n_nominal",
  "n_bonferroni",
  "n_BH"
)]

# inspect dimensions
dim(chr_plot_data)

# inspect visualization data
head(chr_plot_data)

# verify chromosome ordering
identical(chr_plot_data$CHR, chromosomes)

# verify total number of tested associations
sum(chr_plot_data$total_associations) ==
  total_tested_associations


# ----------------------------------------------------------
# calculate chromosome-specific significance percentages

# percentage of nominally significant associations
chr_plot_data$pct_nominal <-
  100 * chr_plot_data$n_nominal /
  chr_plot_data$total_associations

# percentage of Bonferroni-significant associations
chr_plot_data$pct_bonferroni <-
  100 * chr_plot_data$n_bonferroni /
  chr_plot_data$total_associations

# percentage of BH-significant associations
chr_plot_data$pct_BH <-
  100 * chr_plot_data$n_BH /
  chr_plot_data$total_associations

# inspect expanded visualization data
head(chr_plot_data)

# inspect dimensions
dim(chr_plot_data)

# inspect chromosome-specific percentage distributions
summary(chr_plot_data[, c(
  "pct_nominal",
  "pct_bonferroni",
  "pct_BH"
)])


# ----------------------------------------------------------
# validate chromosome-level visualization data

# verify absence of missing values
sum(is.na(chr_plot_data))

# verify significance percentage ordering
all(
  chr_plot_data$pct_bonferroni <=
    chr_plot_data$pct_BH &
    chr_plot_data$pct_BH <=
    chr_plot_data$pct_nominal
)

# verify chromosome-specific percentages
stopifnot(
  nrow(chr_plot_data) == 22,
  
  identical(chr_plot_data$CHR, chromosomes),
  
  all(chr_plot_data$total_associations > 0),
  
  all(chr_plot_data$pct_bonferroni >= 0),
  
  all(chr_plot_data$pct_nominal <= 100),
  
  all(
    chr_plot_data$pct_bonferroni <=
      chr_plot_data$pct_BH
  ),
  
  all(
    chr_plot_data$pct_BH <=
      chr_plot_data$pct_nominal
  )
)


# ----------------------------------------------------------
# verify agreement with genome-wide significance percentages

# calculate weighted genome-wide percentages
weighted_chr_percentages <- c(
  weighted.mean(
    chr_plot_data$pct_nominal,
    chr_plot_data$total_associations
  ),
  
  weighted.mean(
    chr_plot_data$pct_bonferroni,
    chr_plot_data$total_associations
  ),
  
  weighted.mean(
    chr_plot_data$pct_BH,
    chr_plot_data$total_associations
  )
)

# inspect weighted percentages
weighted_chr_percentages

# verify agreement with genome-wide summary
all.equal(
  weighted_chr_percentages,
  genome_summary$pct_associations
)


# ----------------------------------------------------------
# prepare matrices for grouped bar plots

# construct matrix of significant association counts
chr_count_matrix <- rbind(
  Nominal = chr_plot_data$n_nominal,
  Bonferroni = chr_plot_data$n_bonferroni,
  BH = chr_plot_data$n_BH
)

# assign chromosome identifiers as column names
colnames(chr_count_matrix) <- chr_plot_data$CHR

# inspect dimensions
dim(chr_count_matrix)

# inspect first six chromosomes
chr_count_matrix[, 1:6]


# ----------------------------------------------------------
# construct matrix of significant association percentages

chr_pct_matrix <- rbind(
  Nominal = chr_plot_data$pct_nominal,
  Bonferroni = chr_plot_data$pct_bonferroni,
  BH = chr_plot_data$pct_BH
)

# assign chromosome identifiers as column names
colnames(chr_pct_matrix) <- chr_plot_data$CHR

# inspect dimensions
dim(chr_pct_matrix)

# inspect first six chromosomes
chr_pct_matrix[, 1:6]


# ----------------------------------------------------------
# validate plotting matrices

# verify matrix dimensions
stopifnot(
  all(dim(chr_count_matrix) == c(3, 22)),
  all(dim(chr_pct_matrix) == c(3, 22)),
  
  identical(
    colnames(chr_count_matrix),
    colnames(chr_pct_matrix)
  ),
  
  identical(
    rownames(chr_count_matrix),
    rownames(chr_pct_matrix)
  )
)

# verify genome-wide significant association counts
rowSums(chr_count_matrix)

# compare against genome-wide summary
all.equal(
  as.numeric(rowSums(chr_count_matrix)),
  genome_summary$n_associations
)


# ----------------------------------------------------------
# construct chromosome-level significance plots

# specify colors for significance criteria
significance_colors <- c(
  "steelblue",
  "darkorange2",
  "seagreen3"
)

# define chromosome-level significance plotting function
plot_chr_significance <- function() {
  
  # preserve original graphical parameters
  original_par <- par(no.readonly = TRUE)
  on.exit(par(original_par))
  
  # configure two-panel vertical layout
  par(
    mfrow = c(2, 1),
    mar = c(4, 7, 3, 2) + 0.1,
    mgp = c(3, 1, 0),
    oma = c(0, 0, 5, 0)
  )
  
  
  # Panel A: Number of significant associations
  
  barplot(
    chr_count_matrix,
    beside = TRUE,
    col = significance_colors,
    border = NA,
    main = "A. Number of significant associations",
    xlab = "Chromosome",
    ylab = "",
    yaxt = "n",
    ylim = c(0, max(chr_count_matrix) * 1.25),
    cex.names = 0.8
  )
  
  # configure y-axis labels
  count_ticks <- axTicks(2)
  
  axis(
    side = 2,
    at = count_ticks,
    labels = format(
      count_ticks,
      big.mark = ",",
      scientific = FALSE,
      trim = TRUE
    ),
    las = 1
  )
  
  # add y-axis title
  mtext(
    "Number of significant associations",
    side = 2,
    line = 5
  )
  
  
  # Panel B: Percentage of significant associations
  
  barplot(
    chr_pct_matrix,
    beside = TRUE,
    col = significance_colors,
    border = NA,
    main = "B. Percentage of significant associations",
    xlab = "Chromosome",
    ylab = "",
    yaxt = "n",
    ylim = c(0, max(chr_pct_matrix) * 1.25),
    cex.names = 0.8
  )
  
  # configure percentage y-axis labels
  pct_ticks <- axTicks(2)
  
  axis(
    side = 2,
    at = pct_ticks,
    labels = paste0(pct_ticks, "%"),
    las = 1
  )
  
  # add y-axis title
  mtext(
    "Percentage of significant associations",
    side = 2,
    line = 5
  )
  
  # add overall figure title
  mtext(
    "Chromosome-level cis-eQTL Significance",
    side = 3,
    outer = TRUE,
    line = 3,
    font = 2,
    cex = 1.2
  )
  
  # add shared significance criteria legend
  mtext(
    text = c("Nominal", "Bonferroni", "BH"),
    side = 3,
    outer = TRUE,
    line = 1,
    at = c(0.35, 0.50, 0.65),
    col = significance_colors,
    font = 2,
    cex = 0.9
  )
}

# inspect chromosome-level significance plots
plot_chr_significance()


# ----------------------------------------------------------
# Export finalized chromosome-level significance plots

# save chromosome-level significance plots as vector PDF
pdf(
  file.path(figures_dir, "chromosome_significance.pdf"),
  width = 12,
  height = 8
)

plot_chr_significance()

dev.off()

# save chromosome-level significance plots as high-resolution PNG
png(
  file.path(figures_dir, "chromosome_significance.png"),
  width = 12,
  height = 8,
  units = "in",
  res = 300
)

plot_chr_significance()

dev.off()

# inspect saved visualization files
list.files(figures_dir)

# inspect storage occupied by visualization files (MiB)
file.info(
  list.files(figures_dir, full.names = TRUE)
)$size / 1024^2


# ----------------------------------------------------------
# 16e: Impact of multiple testing correction
# ----------------------------------------------------------


# prepare genome-wide visualization data


# inspect existing genome-wide summary
genome_summary

# extract genome-wide significance percentages
correction_plot_data <- genome_summary[, c(
  "pct_associations",
  "pct_snps",
  "pct_genes"
)]

# assign significance criteria as row names
rownames(correction_plot_data) <- c(
  "Nominal",
  "Bonferroni",
  "BH"
)

# assign descriptive column names
colnames(correction_plot_data) <- c(
  "Associations",
  "SNPs",
  "Genes"
)

# inspect dimensions
dim(correction_plot_data)

# inspect visualization data
correction_plot_data


# ----------------------------------------------------------
# construct plotting matrix

# convert visualization data frame into matrix
correction_pct_matrix <- as.matrix(
  correction_plot_data
)

# inspect plotting matrix
correction_pct_matrix

# inspect dimensions
dim(correction_pct_matrix)

# verify numeric measurements
is.numeric(correction_pct_matrix)

# inspect number of missing values
sum(is.na(correction_pct_matrix))


# validate plotting matrix


stopifnot(
  all(dim(correction_pct_matrix) == c(3, 3)),
  
  all(is.finite(correction_pct_matrix)),
  
  all(correction_pct_matrix >= 0 &
        correction_pct_matrix <= 100),
  
  all(
    correction_pct_matrix["Bonferroni", ] <=
      correction_pct_matrix["BH", ]
  ),
  
  all(
    correction_pct_matrix["BH", ] <=
      correction_pct_matrix["Nominal", ]
  )
)


# ----------------------------------------------------------
# construct multiple testing correction plot

# define multiple testing correction plotting function
plot_correction_impact <- function() {
  
  # preserve original graphical parameters
  original_par <- par(no.readonly = TRUE)
  on.exit(par(original_par))
  
  # configure plot margins and axis spacing
  par(
    mar = c(5, 6, 3, 2) + 0.1,
    mgp = c(3, 1, 0),
    oma = c(0, 0, 5, 0)
  )
  
  # construct grouped bar plot
  bar_positions <- barplot(
    correction_pct_matrix,
    beside = TRUE,
    col = significance_colors,
    border = NA,
    xlab = "Level of analysis",
    ylab = "",
    yaxt = "n",
    ylim = c(0, 110),
    cex.names = 1
  )
  
  # configure percentage y-axis labels
  pct_ticks <- seq(0, 100, by = 20)
  
  axis(
    side = 2,
    at = pct_ticks,
    labels = paste0(pct_ticks, "%"),
    las = 1
  )
  
  # add y-axis title
  mtext(
    "Percentage significant",
    side = 2,
    line = 4
  )
  
  # add numerical percentage labels above bars
  text(
    x = as.vector(bar_positions),
    y = as.vector(correction_pct_matrix),
    labels = sprintf(
      "%.2f%%",
      as.vector(correction_pct_matrix)
    ),
    pos = 3,
    cex = 0.85
  )
  
  # add overall figure title
  mtext(
    "Genome-wide Impact of Multiple Testing Correction",
    side = 3,
    outer = TRUE,
    line = 3,
    font = 2,
    cex = 1.2
  )
  
  # add shared significance criteria legend
  mtext(
    text = c("Nominal", "Bonferroni", "BH"),
    side = 3,
    outer = TRUE,
    line = 1,
    at = c(0.30, 0.50, 0.70),
    col = significance_colors,
    font = 2,
    cex = 0.9
  )
}

# inspect multiple testing correction plot
plot_correction_impact()


# ----------------------------------------------------------
# export plots

# save multiple testing correction plot as vector PDF
pdf(
  file.path(figures_dir, "multiple_testing_impact.pdf"),
  width = 10,
  height = 6
)

plot_correction_impact()

dev.off()

# save multiple testing correction plot as high-resolution PNG
png(
  file.path(figures_dir, "multiple_testing_impact.png"),
  width = 10,
  height = 6,
  units = "in",
  res = 300
)

plot_correction_impact()

dev.off()

# inspect saved visualization files
list.files(figures_dir)

# inspect storage occupied by visualization files (MiB)
file.info(
  list.files(figures_dir, full.names = TRUE)
)$size / 1024^2


# ----------------------------------------------------------
# 16f: Gene-level significant association distribution
# ----------------------------------------------------------


# prepare gene-level visualization data

# extract relevant gene-level summary columns
gene_plot_data <- genome_gene_summary[, c(
  "gene_ID",
  "CHR",
  "n_tested_snps",
  "n_nominal",
  "n_bonferroni",
  "n_BH"
)]

# inspect dimensions
dim(gene_plot_data)

# inspect first few genes
head(gene_plot_data)

# inspect number of unique genes
length(unique(gene_plot_data$gene_ID))

# inspect number of missing values
sum(is.na(gene_plot_data))


# ----------------------------------------------------------
# examine gene-level significance distributions

# inspect distribution of tested SNPs per gene
summary(gene_plot_data$n_tested_snps)

# inspect distributions of significant associations per gene
summary(gene_plot_data[, c(
  "n_nominal",
  "n_bonferroni",
  "n_BH"
)])

# inspect additional distribution quantiles
gene_count_quantiles <- sapply(
  gene_plot_data[, c(
    "n_nominal",
    "n_bonferroni",
    "n_BH"
  )],
  quantile,
  probs = c(0, 0.25, 0.50, 0.75, 0.90,
            0.95, 0.99, 1)
)

# inspect quantiles
gene_count_quantiles


# ----------------------------------------------------------
# examine genes with zero significant associations

# count genes without significant associations
zero_significant_genes <- c(
  Nominal = sum(gene_plot_data$n_nominal == 0),
  Bonferroni = sum(gene_plot_data$n_bonferroni == 0),
  BH = sum(gene_plot_data$n_BH == 0)
)

# inspect zero counts
zero_significant_genes

# calculate corresponding percentages
zero_significant_pct <-
  100 * zero_significant_genes / nrow(gene_plot_data)

# inspect percentages
zero_significant_pct


# ----------------------------------------------------------
# validate gene-level visualization data

# verify dimensions and gene-level significance counts
stopifnot(
  nrow(gene_plot_data) == total_tested_genes,
  
  anyDuplicated(gene_plot_data$gene_ID) == 0,
  
  sum(is.na(gene_plot_data)) == 0,
  
  all(gene_plot_data$n_tested_snps > 0),
  
  all(gene_plot_data$n_bonferroni >= 0),
  
  all(
    gene_plot_data$n_bonferroni <=
      gene_plot_data$n_BH
  ),
  
  all(
    gene_plot_data$n_BH <=
      gene_plot_data$n_nominal
  ),
  
  all(
    gene_plot_data$n_nominal <=
      gene_plot_data$n_tested_snps
  )
)


# verify genome-wide significant association counts
gene_significant_counts <- colSums(
  gene_plot_data[, c(
    "n_nominal",
    "n_bonferroni",
    "n_BH"
  )]
)

# inspect counts
gene_significant_counts

# verify agreement with genome-wide summary
all.equal(
  as.numeric(gene_significant_counts),
  genome_summary$n_associations
)


# verify genome-wide significant gene counts
all.equal(
  as.numeric(
    nrow(gene_plot_data) - zero_significant_genes
  ),
  genome_summary$n_genes
)


# ----------------------------------------------------------
# construct common histogram bins

# specify maximum observed significant association count
max_gene_significant_count <- max(
  gene_plot_data[, c(
    "n_nominal",
    "n_bonferroni",
    "n_BH"
  )]
)

# inspect maximum count
max_gene_significant_count

# specify histogram bin width
gene_hist_bin_width <- 5

# construct common histogram breaks
gene_hist_breaks <- c(
  -0.5,
  seq(0.5, 500.5, by = gene_hist_bin_width)
)

# inspect histogram breaks
head(gene_hist_breaks, 10)
tail(gene_hist_breaks, 10)


# ----------------------------------------------------------
# construct gene-level histogram objects

# construct nominal significance histogram
gene_hist_nominal <- hist(
  gene_plot_data$n_nominal,
  breaks = gene_hist_breaks,
  plot = FALSE
)

# construct Bonferroni significance histogram
gene_hist_bonferroni <- hist(
  gene_plot_data$n_bonferroni,
  breaks = gene_hist_breaks,
  plot = FALSE
)

# construct BH significance histogram
gene_hist_BH <- hist(
  gene_plot_data$n_BH,
  breaks = gene_hist_breaks,
  plot = FALSE
)

# inspect histogram frequencies
head(gene_hist_nominal$counts, 10)
head(gene_hist_bonferroni$counts, 10)
head(gene_hist_BH$counts, 10)

# inspect histogram midpoints
head(gene_hist_nominal$mids, 10)


# ----------------------------------------------------------
# validate gene-level histogram objects

# verify total number of genes represented
gene_hist_totals <- c(
  Nominal = sum(gene_hist_nominal$counts),
  Bonferroni = sum(gene_hist_bonferroni$counts),
  BH = sum(gene_hist_BH$counts)
)

# inspect total histogram frequencies
gene_hist_totals

# verify first bin frequencies
gene_hist_zero_counts <- c(
  Nominal = gene_hist_nominal$counts[1],
  Bonferroni = gene_hist_bonferroni$counts[1],
  BH = gene_hist_BH$counts[1]
)

# inspect first bin frequencies
gene_hist_zero_counts

# verify agreement with previous zero counts
all.equal(
  gene_hist_zero_counts,
  zero_significant_genes
)

# enforce histogram consistency
stopifnot(
  all(gene_hist_totals == total_tested_genes),
  
  all(gene_hist_zero_counts ==
        zero_significant_genes),
  
  identical(
    gene_hist_nominal$breaks,
    gene_hist_bonferroni$breaks
  ),
  
  identical(
    gene_hist_nominal$breaks,
    gene_hist_BH$breaks
  )
)


# ----------------------------------------------------------
# prepare logarithmic histogram frequencies

# transform nominal histogram frequencies
gene_log_nominal <- log10(
  gene_hist_nominal$counts + 1
)

# transform Bonferroni histogram frequencies
gene_log_bonferroni <- log10(
  gene_hist_bonferroni$counts + 1
)

# transform BH histogram frequencies
gene_log_BH <- log10(
  gene_hist_BH$counts + 1
)

# inspect transformed frequencies
head(gene_log_nominal, 10)
head(gene_log_bonferroni, 10)
head(gene_log_BH, 10)

# verify all transformed frequencies are finite
all(is.finite(gene_log_nominal))
all(is.finite(gene_log_bonferroni))
all(is.finite(gene_log_BH))


# ----------------------------------------------------------
# determine common plotting limits

# determine maximum transformed frequency
max_gene_log_frequency <- max(
  gene_log_nominal,
  gene_log_bonferroni,
  gene_log_BH
)

# inspect maximum transformed frequency
max_gene_log_frequency

# specify common x-axis limits
gene_hist_xlim <- c(-0.5, 500.5)

# specify common y-axis limits
gene_hist_ylim <- c(0, 5)

# inspect plotting limits
gene_hist_xlim
gene_hist_ylim


# ----------------------------------------------------------
# define generalized histogram panel function

plot_gene_hist_panel <- function(
    hist_object,
    log_frequencies,
    bar_color,
    panel_title
) {
  
  # initialize empty plotting area
  plot(
    NA,
    xlim = gene_hist_xlim,
    ylim = gene_hist_ylim,
    xlab = "",
    ylab = "",
    main = panel_title,
    xaxt = "n",
    yaxt = "n",
    xaxs = "i",
    yaxs = "i",
    bty = "l"
  )
  
  # draw histogram rectangles
  rect(
    xleft = head(hist_object$breaks, -1),
    ybottom = 0,
    xright = tail(hist_object$breaks, -1),
    ytop = log_frequencies,
    col = bar_color,
    border = NA
  )
  
  # calculate zero-significance gene count
  zero_count <- hist_object$counts[1]
  
  # calculate percentage of genes with zero associations
  zero_pct <- 100 * zero_count / sum(hist_object$counts)
  
  # annotate number and percentage of genes
  text(
    x = 25,
    y = 4.35,
    labels = sprintf(
      "%s genes (%.2f%%)",
      format(zero_count, big.mark = ","),
      zero_pct
    ),
    adj = c(0, 0.5),
    cex = 1.2,
    font = 2
  )
  
  # describe what the annotated count represents
  text(
    x = 25,
    y = 3.65,
    labels = "Zero significant associations",
    adj = c(0, 0.5),
    cex = 1.1,
    font = 1
  )
  
  # configure x-axis
  axis(
    side = 1,
    at = seq(0, 500, by = 50)
  )
  
  # configure transformed frequency y-axis
  axis(
    side = 2,
    at = seq(0, 4, by = 1),
    las = 1
  )
  
}


# ----------------------------------------------------------
# construct gene-level significance distribution figure

# define gene-level distribution plotting function
plot_gene_significance_distribution <- function() {
  
  # preserve original graphical parameters
  original_par <- par(no.readonly = TRUE)
  on.exit(par(original_par))
  
  # configure three-panel vertical layout
  par(
    mfrow = c(3, 1),
    mar = c(2.5, 3.5, 3, 2) + 0.1,
    mgp = c(2.5, 0.8, 0),
    oma = c(3, 3, 3, 0)
  )
  
  # Panel A: Nominal significance
  plot_gene_hist_panel(
    hist_object = gene_hist_nominal,
    log_frequencies = gene_log_nominal,
    bar_color = significance_colors[1],
    panel_title = "A. Nominal significance"
  )
  
  # Panel B: Bonferroni significance
  plot_gene_hist_panel(
    hist_object = gene_hist_bonferroni,
    log_frequencies = gene_log_bonferroni,
    bar_color = significance_colors[2],
    panel_title = "B. Bonferroni significance"
  )
  
  # Panel C: BH significance
  plot_gene_hist_panel(
    hist_object = gene_hist_BH,
    log_frequencies = gene_log_BH,
    bar_color = significance_colors[3],
    panel_title = "C. Benjamini-Hochberg significance"
  )
  
  # add overall figure title
  mtext(
    "Distribution of Significant cis-eQTL Associations per Gene",
    side = 3,
    outer = TRUE,
    line = 1,
    font = 2,
    cex = 1.2
  )
  
  # add shared x-axis title
  mtext(
    "Significant associations per gene",
    side = 1,
    outer = TRUE,
    line = 1,
    cex = 1
  )
  
  # add shared y-axis title
  mtext(
    expression(log[10] * "(Number of genes + 1)"),
    side = 2,
    outer = TRUE,
    line = 1,
    cex = 1
  )
}

# inspect gene-level significance distribution figure
plot_gene_significance_distribution()


# ----------------------------------------------------------
# export finalized gene-level significance distribution

# save gene-level distribution as vector PDF
pdf(
  file.path(figures_dir, "gene_significance_distribution.pdf"),
  width = 12,
  height = 10
)

plot_gene_significance_distribution()

dev.off()

# save gene-level distribution as high-resolution PNG
png(
  file.path(figures_dir, "gene_significance_distribution.png"),
  width = 12,
  height = 10,
  units = "in",
  res = 300
)

plot_gene_significance_distribution()

dev.off()

# verify successful figure exports


# verify PDF exists
file.exists(
  file.path(figures_dir, "gene_significance_distribution.pdf")
)

# verify PNG exists
file.exists(
  file.path(figures_dir, "gene_significance_distribution.png")
)

# inspect exported file sizes in MB
file.info(
  file.path(
    figures_dir,
    c(
      "gene_significance_distribution.pdf",
      "gene_significance_distribution.png"
    )
  )
)$size / 1024^2