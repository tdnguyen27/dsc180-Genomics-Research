# ==========================================================
# GRCh37 Gene Annotation Diagnostics
# ==========================================================

# Goal:
  # Investigate genomic coordinate compatibility between
  # gene expression data and the original and GRCh37 annotations.


# ============================================================
# Step 1: Reconstruct original protein-coding gene dataset
# ============================================================

# load gene expression data
gene_exp <- read.table(
  "data/GD462.GeneQuantRPKM.50FN.samplename.resk10.txt",
  header = TRUE,
  check.names = FALSE
)

# retain autosomal genes
autosomal_gene_exp <- gene_exp[
  gene_exp$Chr %in% 1:22,
]

# remove version numbers from Ensembl gene identifiers
autosomal_gene_exp$gene_ID <- sub(
  "\\..*$", "", autosomal_gene_exp$TargetID
)

# load original gene annotation
gene_annot <- read.table(
  "data/gene_annot.txt.gz",
  header = TRUE
)

# match Ensembl gene identifiers
annot_idx <- match(
  autosomal_gene_exp$gene_ID,
  gene_annot$SYM
)

# retain successfully matched genes
annotated_gene_exp <- autosomal_gene_exp[!is.na(annot_idx), ]
annot_idx <- annot_idx[!is.na(annot_idx)]

# assign gene classifications
annotated_gene_exp$TYPE <- gene_annot$TYPE[annot_idx]

# retain protein-coding genes
protein_coding_gene_exp <- annotated_gene_exp[
  annotated_gene_exp$TYPE == "protein_coding",
]

annot_idx <- annot_idx[
  annotated_gene_exp$TYPE == "protein_coding"
]

# verify gene alignment
stopifnot(
  all(protein_coding_gene_exp$gene_ID ==
        gene_annot$SYM[annot_idx])
)

# assign original gene boundaries
protein_coding_gene_exp$START <- gene_annot$START[annot_idx]
protein_coding_gene_exp$STOP <- gene_annot$STOP[annot_idx]

# define original cis-region boundaries
protein_coding_gene_exp$cis_start <- pmax(
  1, protein_coding_gene_exp$START - 500000
)

protein_coding_gene_exp$cis_end <-
  protein_coding_gene_exp$STOP + 500000

# extract gene-level information
gene_info <- protein_coding_gene_exp[, c(
  "TargetID", "Gene_Symbol", "Chr", "Coord",
  "gene_ID", "TYPE", "START", "STOP",
  "cis_start", "cis_end"
)]

# verify reconstruction of original gene dataset
dim(gene_info)
stopifnot(nrow(gene_info) == 13536)

head(gene_info)


# ============================================================
# Step 2: Original annotation diagnostics
# ============================================================


# ------------------------------------ 2a ------------------------------------
# investigate genomic coordinate compatibility


# number of original gene coordinates within annotated gene body
sum(
  gene_info$Coord >= gene_info$START &
    gene_info$Coord <= gene_info$STOP
)

# proportion of original gene coordinates within annotated gene body
mean(
  gene_info$Coord >= gene_info$START &
    gene_info$Coord <= gene_info$STOP
)

# number of original gene coordinates outside defined cis-region
sum(
  gene_info$Coord < gene_info$cis_start |
    gene_info$Coord > gene_info$cis_end
)

# proportion of original gene coordinates outside defined cis-region
mean(
  gene_info$Coord < gene_info$cis_start |
    gene_info$Coord > gene_info$cis_end
)

# calculate distance from original coordinate to annotated gene body
coordinate_distance <- pmax(
  gene_info$START - gene_info$Coord,
  gene_info$Coord - gene_info$STOP,
  0
)

# inspect distribution of coordinate distances
summary(coordinate_distance)

# ------------------------------------ 
# inspect gene annotation structure
colnames(gene_annot)

head(gene_annot)

# inspect original compressed annotation file
head(readLines(
  gzfile("data/gene_annot.txt.gz"),
  n = 10
))
# ------------------------------------ 


# ============================================================
# Step 3: Prepare GRCh37 annotation
# ============================================================


# ------------------------------------ 3a ------------------------------------
# load and inspect GRCh37 gene annotation data


# load GRCh37 gene annotation
gene_annot_GRCh37 <- read.table(
  "data/gene_annot_GRCh37.txt",
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  quote = "",
  comment.char = ""
)

# inspect dimensions
dim(gene_annot_GRCh37) # 63,677 genes

# inspect column names
colnames(gene_annot_GRCh37)

# inspect first six rows
head(gene_annot_GRCh37)

# inspect data structure
str(gene_annot_GRCh37)


# ------------------------------------ 3b ------------------------------------
# standardize GRCh37 gene annotation file


# rename columns to match original annotation
colnames(gene_annot_GRCh37) <- c(
  "SYM", "ID", "CHR", "START", "STOP", "TYPE"
)

# reorder columns to match original annotation
gene_annot_GRCh37 <- gene_annot_GRCh37[, c(
  "ID", "CHR", "START", "STOP", "SYM", "TYPE"
)]

# inspect standardized annotation
head(gene_annot_GRCh37)

# verify column names and ordering
identical(
  colnames(gene_annot_GRCh37),
  colnames(gene_annot)
)


# ------------------------------------ 3c ------------------------------------
# restrict GRCh37 gene annotations to autosomal chr


# inspect chromosome/scaffold names
unique(gene_annot_GRCh37$CHR)

# retain autosomal chromosomes
gene_annot_GRCh37 <- gene_annot_GRCh37[
  gene_annot_GRCh37$CHR %in% as.character(1:22),
]

# convert chromosome identifiers to integers
gene_annot_GRCh37$CHR <- as.integer(
  gene_annot_GRCh37$CHR
)

# inspect dimensions
dim(gene_annot_GRCh37) # 54,849 genes from autosomal chr

# inspect number of annotations per chromosome
table(gene_annot_GRCh37$CHR)

# verify all 22 autosomal chromosomes are represented
identical(
  sort(unique(gene_annot_GRCh37$CHR)),
  1:22
)

# inspect duplicate Ensembl gene identifiers
sum(duplicated(gene_annot_GRCh37$SYM))

# verify valid gene boundaries
all(
  gene_annot_GRCh37$START >= 1 &
    gene_annot_GRCh37$STOP >= gene_annot_GRCh37$START
)


# ============================================================
# Step 4: Compare gene annot between original and GRCh37
# ============================================================


# match existing gene identifiers from gene exp to GRCh37 annotations
GRCh37_match <- match(
  gene_info$gene_ID,
  gene_annot_GRCh37$SYM
)

# number of successfully matched genes
sum(!is.na(GRCh37_match))

# number of unmatched genes
sum(is.na(GRCh37_match))

# proportion of successfully matched genes
mean(!is.na(GRCh37_match))

# construct gene coordinate comparison dataset
coordinate_comparison <- data.frame(
  gene_ID = gene_info$gene_ID,
  expression_CHR = gene_info$Chr,
  Coord = gene_info$Coord,
  original_START = gene_info$START,
  original_STOP = gene_info$STOP,
  GRCh37_CHR = gene_annot_GRCh37$CHR[GRCh37_match],
  GRCh37_START = gene_annot_GRCh37$START[GRCh37_match],
  GRCh37_STOP = gene_annot_GRCh37$STOP[GRCh37_match],
  GRCh37_TYPE = gene_annot_GRCh37$TYPE[GRCh37_match]
)

# inspect dimensions
dim(coordinate_comparison)

# inspect first six rows
head(coordinate_comparison)

# retain successfully matched genes
coordinate_comparison <- coordinate_comparison[
  !is.na(GRCh37_match),
]

# inspect dimensions after matching
dim(coordinate_comparison)

# verify chromosome agreement
sum(
  coordinate_comparison$expression_CHR !=
    coordinate_comparison$GRCh37_CHR
)

# inspect gene classifications under GRCh37 annotation
table(coordinate_comparison$GRCh37_TYPE)



# ============================================================
# Step 5: Reassess genomic coordinate compatibility
# ============================================================


# number of original gene coordinates within GRCh37 gene body
sum(
  coordinate_comparison$Coord >= coordinate_comparison$GRCh37_START &
    coordinate_comparison$Coord <= coordinate_comparison$GRCh37_STOP
)

# proportion of original gene coordinates within GRCh37 gene body
mean(
  coordinate_comparison$Coord >= coordinate_comparison$GRCh37_START &
    coordinate_comparison$Coord <= coordinate_comparison$GRCh37_STOP
)

# define GRCh37 cis-region boundaries
coordinate_comparison$GRCh37_cis_start <- pmax(
  coordinate_comparison$GRCh37_START - 500000,
  1
)

coordinate_comparison$GRCh37_cis_end <-
  coordinate_comparison$GRCh37_STOP + 500000

# number of original gene coordinates outside GRCh37 cis-region
sum(
  coordinate_comparison$Coord < coordinate_comparison$GRCh37_cis_start |
    coordinate_comparison$Coord > coordinate_comparison$GRCh37_cis_end
)

# proportion of original gene coordinates outside GRCh37 cis-region
mean(
  coordinate_comparison$Coord < coordinate_comparison$GRCh37_cis_start |
    coordinate_comparison$Coord > coordinate_comparison$GRCh37_cis_end
)

# calculate distance from original coordinate to GRCh37 gene body
coordinate_distance_GRCh37 <- pmax(
  coordinate_comparison$GRCh37_START - coordinate_comparison$Coord,
  coordinate_comparison$Coord - coordinate_comparison$GRCh37_STOP,
  0
)

# inspect distribution of coordinate distances
summary(coordinate_distance_GRCh37)

# number of exact matches to gene start
sum(
  coordinate_comparison$Coord == coordinate_comparison$GRCh37_START
)

# number of exact matches to gene end
sum(
  coordinate_comparison$Coord == coordinate_comparison$GRCh37_STOP
)

# proportion of exact matches to either gene boundary
mean(
  coordinate_comparison$Coord == coordinate_comparison$GRCh37_START |
    coordinate_comparison$Coord == coordinate_comparison$GRCh37_STOP
)



# ============================================================
# Step 6: Genotype genome build investigation
# ============================================================


# load chr 22 SNP information
chr22_bim <- read.table(
  "data/LDREF/1000G.EUR.22.bim",
  header = FALSE
)

# assign column names
colnames(chr22_bim) <- c(
  "CHR", "SNP", "CM", "BP", "A1", "A2"
)

# inspect dimensions
dim(chr22_bim)

# inspect first six rows
head(chr22_bim)

# compare genotype SNP coordinates against NCBI dbSNP
# reference coordinates manually retrieved on 2026-11-28
# https://www.ncbi.nlm.nih.gov/snp/rs9617528
# https://www.ncbi.nlm.nih.gov/snp/rs4911642
# https://www.ncbi.nlm.nih.gov/snp/rs7287144

dbsnp_coordinates <- data.frame(
  SNP = c("rs9617528", "rs4911642", "rs7287144"),
  CHR = c(22, 22, 22),
  GRCh37_BP = c(16061016, 16504399, 16886873),
  GRCh38_BP = c(15916941, 15473564, 16406147)
)

# match reference SNP identifiers to genotype data
snp_idx <- match(
  dbsnp_coordinates$SNP,
  chr22_bim$SNP
)

# verify successful matching
stopifnot(all(!is.na(snp_idx)))

# retrieve corresponding genotype coordinates
dbsnp_coordinates$genotype_BP <- chr22_bim$BP[snp_idx]

# verify chromosome agreement
stopifnot(all(
  dbsnp_coordinates$CHR == chr22_bim$CHR[snp_idx]
))

# compare genotype coordinates against both genome builds
dbsnp_coordinates$GRCh37_match <-
  dbsnp_coordinates$genotype_BP ==
  dbsnp_coordinates$GRCh37_BP

dbsnp_coordinates$GRCh38_match <-
  dbsnp_coordinates$genotype_BP ==
  dbsnp_coordinates$GRCh38_BP

# inspect coordinate comparison
dbsnp_coordinates

# proportion of exact matches to GRCh37
mean(dbsnp_coordinates$GRCh37_match)

# proportion of exact matches to GRCh38
mean(dbsnp_coordinates$GRCh38_match)