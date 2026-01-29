### Loading libraries
required_libraries <- c(
    "data.table",    
    "dplyr",
    "tidyr",
    "stringr",
   # "ggplot2",
   # "Seurat",
#   "limma",
 #   "rlang",
   "purrr",
    "optparse",
    "RColorBrewer"
  )

for (lib in required_libraries) {
  suppressPackageStartupMessages(library(lib, character.only = TRUE, quietly = TRUE))
}

### Options
options(stringsAsFactors = FALSE)

### Command line options
option_list <- list(

    optparse::make_option(
        c("-c", "--countmatrix"),
        type = "character",
        default = NULL,
        help = "Path to the seurat file in RData format.",
        metavar = "character"),
    optparse::make_option(
        c("-m", "--metadata"),
        type = "character",
        default = NULL,
        help = "Path to the metadata file.",
        metavar = "character"),
    optparse::make_option(
        c("-o", "--output_dir"),
        type = "character",
        default = NULL,
        help = "Path to the output directory.",
        metavar = "character")
)

opt_parser <- optparse::OptionParser(option_list = option_list)
opt <- optparse::parse_args(opt_parser)

## Initialize variable
COUNTMATRIX <- opt$countmatrix
METADATA <- opt$metadata
OUTPUT_PATH <- opt$output_dir


## Debug
#COUNTMATRIX <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/test/countmatrix_subsample.RData"
#  COUNTMATRIX <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/snakemake_results/countmatrix_filtered/countmatrix_filtered.RData"
#  METADATA <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/snakemake_results/countmatrix_filtered/metadata_single_cells_filtered.tsv"
# # #METADATA <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/test/metadata_single_cells.tsv"
#  setwd("/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks")
# # OUTPUT_DIR <- "subsamples"

## Functions
#setwd("/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks")
source("bin/run_subsampling_fn.R")

## Create output directory
#dir.create(OUTPUT_PATH, showWarnings = FALSE, recursive = TRUE)


count_matrix <- get(load(COUNTMATRIX))
metadata <- fread(METADATA)
unique(metadata$celltype)
# head(metadata)
# head(colnames(count_matrix))
# nrow(metadata)


# Important to have the correct list structure for celltypes_list:
celltypes_list <- as.list(unique(metadata$celltype)) 

# For making a count matrix per celltype, the following functions need to be run: meta_per_ct() and filter_count_matrix()
metadata_per_ct <- map(celltypes_list, ~ meta_per_ct(metadata = metadata, celltype_list = .x))
counts_per_ct <- filter_count_matrix(count_matrix = count_matrix, metadata_per_ct = metadata_per_ct, celltype_list = celltypes_list)
# ncol(counts_per_ct) # 97894
# counts_per_ct[1:5, 1:5]


patients <- unique(metadata_per_ct[[1]]$patient_ID)
tumor_type <- unique(metadata_per_ct[[1]]$GroupID)

# To prepare combination of patients tumor type (metastasis or primary) and cell type
data <- list(
  patients = patients,
  tumor_type = tumor_type,
  metadata_per_ct = metadata_per_ct
)

# Create a combination of all patients and tumor types
combos <- tidyr::expand_grid(
  patient = patients,
  tumor_type = tumor_type,
  cell_type_index = seq_along(metadata_per_ct) # This will allow me to reference the correct metadata
)


# Apply the function to sort metadata of single cells by patient and tumor type (tt) using pmap
results <- pmap(combos, ~ meta_per_patient_and_tt(..1, ..2, ..3))
# str(results)
 #length(results)


#metadata_filtered <- map(results, ~ filter_metadata_100(.x))
# filter the patient-tumor-celltype combinations for having more than 50 cells
metadata_filtered <- map(results, ~ filter_metadata_50(.x))
metadata_filtered_list <- Filter(Negate(is.null), metadata_filtered) # This filter is applied because it might leave the list empty when it doesn't pass 50 cells, with this function, the list removes the NULL entries
length(metadata_filtered_list)
# extract the wildcard "subsample_runi" Where i stands for the number
# the number I can extract from the OUTPUT_PATH

#OUTPUT_PATH <- "find_something/subsample_run1"
print(paste0(OUTPUT_PATH))
#the_number <- str_split_i(OUTPUT_PATH, "subsample_run", 2)

# # This is for running subsamples. But I don't need them anymore
# for (i in 1:10) {
#   subsampled_cm <- map(metadata_filtered_list, ~ make_subsample_count_matrix(filtered_metadata_ct_pp = .x, counts = counts_per_ct, nr_of_cells_to_sample = 100, seednr = the_number)) #, OUTPUT_DIR = OUTPUT_DIR

#   #subsampled_cm_ <- unlist(subsampled_cm)
#   flat_subsampled_cm <- purrr::flatten(subsampled_cm)
#   length(flat_subsampled_cm)

#   save(
#     flat_subsampled_cm,
#     file = file.path(OUTPUT_PATH, "subsamples.RData")
#   )
# }


head(metadata_filtered_list[[1]])
#OUTPUT_PATH <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/non_subsampled_pseudobulk_epithelial"
save(metadata_filtered_list, file = "metadata_per_celltype_with_morethan50cells.RData")

# For non subsampling:
patient_specific_cm_list <- map(metadata_filtered_list, ~ make_patient_specific_count_matrix(filtered_metadata_ct_pp = .x, counts = counts_per_ct))
str(patient_specific_cm_list)
  flat_specific_cm <- purrr::flatten(patient_specific_cm_list)
str(flat_specific_cm)


# OUTPUT_PATH <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/non_subsampled_pseudobulk_T"
# OUTPUT_PATH <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/non_subsampled_pseudobulk_myeloid"

# dir.create(OUTPUT_PATH)

save(flat_specific_cm,
file = "celltype_specific_count_matrix_over50cells.RData")
# I need to make a snakemake output folder per cell type. 



# Quick check if now orig.ident are kind of correct in the colnames of the subsamples
# col <- colnames(subsampled_cm[[1]])
# class(col)

# for(i in 1:length(col)) {
#   print(paste0(stringr::str_split_1(col[i], "_" )))
# }

# unique(stringr::str_split_1(, "_" ))
#unique(metadata_ct_pp[[3]]$celltype)




# When doing analysis on just one celltype: 
#metadata_per_ct <- meta_per_ct(metadata = metadata, celltype_list = celltypes_list)
#metadata_ct_pp <- map(patients, ~ meta_per_patient(.x, metadata_ct = metadata_per_ct))



# TO DO I need to check the order of the column names and metadata names
# Maybe they don't need to be in the same order, but they should have overlap, so that the right columns are selected for the count_matrix


# test1 <- get(load("/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/snakemake_results/subsampled/subsample_run2/subsample_run1.RData"))
# str(test1)
# head(test1[[1]])
# test1[[1]][1:5,1:5]
# names(test1)


# pseu1 <- get(load("/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/snakemake_results/subsampled/pseudobulks.RData"))

# str(pseu1)
