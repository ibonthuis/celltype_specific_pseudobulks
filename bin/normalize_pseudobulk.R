### Loading libraries
required_libraries <- c(
    "data.table",    
    "dplyr",
    "tidyr",
    "stringr",
   # "ggplot2",
   # "Seurat",
#   "limma",
    "rlang",
   "purrr",
    "optparse",
    "edgeR"
  #  "RColorBrewer"
  )

for (lib in required_libraries) {
  suppressPackageStartupMessages(library(lib, character.only = TRUE, quietly = TRUE))
}

### Options
options(stringsAsFactors = FALSE)

### Command line options
option_list <- list(
    optparse::make_option(
        c("-p", "--pseudobulks"),
        type = "character",
        default = NULL,
        help = "List of pseudobulks in RData fomrat",
        metavar = "character"),
    optparse::make_option(
        c("-m", "--metadata"),
        type = "character",
        default = NULL,
        help = "Path to the metadata file.",
        metavar = "character"),
    optparse::make_option(
        c("-d", "--output_file"),
        type = "character",
        default = NULL,
        help = "Path to the output file.",
        metavar = "character")#,
    # optparse::make_option(
    #     c("-c", "--celltypes"),
    #     type = "character",
    #     default = NULL,
    #     help = "Celltypes that the pseudobulk thing should be split into",
    #     metavar = "character")
)

opt_parser <- optparse::OptionParser(option_list = option_list)
opt <- optparse::parse_args(opt_parser)
#print(opt)

## Initialize variable
PSEUDOBULKS_LIST <- opt$pseudobulk
#GENESET_FILE <- opt$geneset
#DATA_TYPE <- opt$type
METADATA <- opt$metadata
OUTPUT_PATH <- opt$output_file
#CELLTYPE <- opt$celltypes
#class(CELLTYPE)
#CELLTYPE

## Debug
# PSEUDOBULKS_LIST <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/results_10122025/pseudobulks_list.RData"
# METADATA <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/results_10122025/pseudobulk_metadata.tsv"

## Functions
source("bin/pseudobulk_fn.R")

#print(OUTPUT_PATH)
# Split the string by slashes
parts <- strsplit(OUTPUT_PATH, "/")[[1]]
dir_path <- paste(parts[[1]], parts[[2]], sep = "/")
print(dir_path)
dir.create(dir_path, showWarnings = FALSE, recursive = TRUE)
# Extract the part between the last two slashes
celltype <- parts[length(parts) - 1]

# Print the result
print(celltype)


pseudo <- get(load(PSEUDOBULKS_LIST))
metadata <- fread(METADATA)
#head(metadata)
nrow(metadata)
#table(metadata$celltype)
#pseudo <- pseudobulks_filtered
#metadata <- new_metadata


metadata <- metadata %>%
    mutate(tt_matchingcolumns = case_when(tumor_type == "Metastasis" ~ "LymphNode",
    TRUE ~ tumor_type))


metadata$sample_name <- paste(metadata$patientID, metadata$tt_matchingcolumns, metadata$celltype, sep = "_")

# #for (i in 1:length(pseudo)) {
  ct_pseudobulk <- pseudo[[celltype]] 
  # length(colnames(ct_pseudobulk))
   colnames(ct_pseudobulk)
  metadata_sub <- metadata[metadata$sample_name %in% colnames(ct_pseudobulk), ]
  # nrow(metadata_sub)
  group_factor <- metadata_sub$tumor_type
  pseudo_norm <- edgeR::DGEList(counts = ct_pseudobulk, group = factor(group_factor))

  pseudo_norm <- normLibSizes(pseudo_norm)
 # pseudo_norm$samples
  pseudo_norm_cpm <- cpm(pseudo_norm)
  pseudo_norm_cpm <- round(pseudo_norm_cpm, 3)
  pseudo_norm_cpm <- as.data.table(pseudo_norm_cpm)
  pseudo_norm_cpm$genes <- pseudo_norm$genes
  head(pseudo_norm_cpm)

# Ensure the gene_column is first, followed by all other columns
  pseudo_norm_cpm <- pseudo_norm_cpm[, c("genes", setdiff(colnames(pseudo_norm_cpm), "genes")), with = FALSE]

  #CT <- names(pseudo[i])
 # print(paste0("Number of columns for celltype: ", CT, " is ", ncol(pseudo_norm_cpm)))
  #dir.create(OUTPUT_PATH, showWarnings = FALSE, recursive = TRUE)

# 20260120 Filter genes that are absent in the pseudobulk
pseudo_norm_cpm <- as.data.frame(pseudo_norm_cpm)
rownames(pseudo_norm_cpm) <- pseudo_norm_cpm$genes
pseudo_norm_cpm$genes <- NULL
pseudo_norm_cpm <- filter_genecount_zero(pseudo_norm_cpm)

  fwrite(pseudo_norm_cpm, 
  file.path(dir_path, "pseudobulk_normalized.tsv"), 
  sep = "\t", 
  col.names = TRUE, 
  row.names = TRUE
  )
  
  fwrite(metadata_sub,
  file.path(dir_path, "pseudobulk_metadata.tsv"),  
  sep = "\t", 
  col.names = TRUE
  )

#}

#  #head(pseudobulks[[1]])

