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
    "optparse"#,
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
        c("-c", "--list_celltype_countmatrix"),
        type = "character",
        default = NULL,
        help = "Path to the file in RData format, containing the cell type specific count matrices",
        metavar = "character"),
    optparse::make_option(
        c("-m", "--metadata"),
        type = "character",
        default = NULL,
        help = "Path to the metadata file.",
        metavar = "character"),
    # optparse::make_option(
    #     c("-c", "--celltypes"),
    #     type = "character",
    #     default = NULL,
    #     help = "A list of cell types.",
    #     metavar = "character"),
    optparse::make_option(
        c("-p", "--pseudobulk_output"),
        type = "character",
        default = NULL,
        help = "Path to the pseudobulk output tsv",
        metavar = "character"),
    optparse::make_option(
        c("-o", "--output_pseudo_metadata"),
        type = "character",
        default = NULL,
        help = "Path to the output file for pseudo_metadata",
        metavar = "character")
)

opt_parser <- optparse::OptionParser(option_list = option_list)
opt <- optparse::parse_args(opt_parser)

## Initialize variable
COUNTMATRIX_PER_CELLTYPE <- opt$list_celltype_countmatrix
METADATA <- opt$metadata
#CELLTYPES <- opt$celltypes
OUTPUT_PSEUDO_METADATA <- opt$output_pseudo_metadata
PSEUDOBULK_OUTPUT <- opt$pseudobulk_output


## Debug
# COUNTMATRIX_PER_CELLTYPE <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/snakemake_results_50cells/countmatrix_filtered/countmatrix_filtered.RData"
# # COUNTMATRIX_PER_CELLTYPE <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/results_04122025/count_matrix.RData"
# # METADATA <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/results_04122025/metadata_single_cells_filtered.tsv"
# setwd("/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks")
# # PSEUDOBULK_OUTPUT <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/results_10122025/pseudobulks_list.RData"
# PSEUDOBULK_OUTPUT <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/results_16122025/pseudobulks_list.RData"

# OUTPUT_PSEUDO_METADATA <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/results_10122025/pseudobulk_metadata.tsv"
# # SUBSAMPLES_LIST <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/snakemake_results/subsampled/subsamples.RData"
# SUBSAMPLES_LIST <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/non_subsampled_pseudobulk_T/not_subsampled_list_pp_tt.RData"
# CT <- "Epithelial"
# CT <- "T"
# CT <- "Myeloid"
# METADATA <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/snakemake_results/metadata_single_cells_filtered.tsv"
# #OUTPUT_PATH
# SUBSAMPLES_LIST <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/non_subsampled_pseudobulk_epithelial/not_subsampled_list_pp_tt_morethan50cells.RData"
# METADATA <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/non_subsampled_pseudobulk_epithelial/metadata_per_celltype_with_morethan50cells.RData"
# OUTPUT_PATH <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/more_than_50_cells"

# SUBSAMPLES_LIST <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/snakemake_results_myeloid/matrix_per_celltype/celltype_specific_count_matrix_over50cells.RData"
# METADATA <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/snakemake_results_myeloid/matrix_per_celltype/metadata_per_celltype_with_morethan50cells.RData"
## Functions
source("bin/pseudobulk_fn.R")


counts <- get(load(COUNTMATRIX_PER_CELLTYPE))

#head(counts)
#metadata <- get(load(METADATA))
metadata <- fread(METADATA)
# CT <- str_split_i(OUTPUT_PATH, "/", 4)
# print(paste0(CT))
# length(subsamples)
# names(subsamples)
# head(metadata)
# str(metadata)
# length(metadata)
# names(subsamples)

#metadata$patient_name <- NULL

#metadata$patient_name <- paste(metadata$patient_ID, metadata$GroupID, metadata$celltype, sep = "_")
 # print(unique(metadata$patient_name))
numberofcells <- as.data.frame(table(metadata$patient_name))

#numberofcells <- as.data.frame(table(filtered_metadata_cellcount$patient_name))

new_metadata <- numberofcells %>%
  tidyr::separate(
    Var1, 
    into = c("patientID", "celltype", "tumor_type"),
    sep = "-", 
    remove = FALSE)
# head(new_metadata)
different_celltypes <- unique(new_metadata$celltype)

# Sort the single cell metadata per patient and per cell type....
# This is per celltype:


metadata_per_ct <- purrr::map(different_celltypes, ~ meta_per_ct(metadata = metadata, celltype_list = .x))
#table(metadata$patient_ID == "unpaired", metadata$SampleID)



#unique(metadata$patient_ID)

patients <- unique(metadata_per_ct[[1]]$patient_ID)
tumor_type <- unique(metadata_per_ct[[1]]$GroupID)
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
results <- purrr::pmap(combos, ~ meta_per_patient_and_tt(..1, ..2, ..3))
#str(results)
length(results)

# This stuff below doesn't do filtering, it's just reporting
metadata_filtered <- map(results, ~ filter_metadata_50(.x))

metadata_filtered_list <- Filter(Negate(is.null), metadata_filtered) # This filter is applied because it might leave the list empty when it doesn't pass 50 cells, with this function, the list removes the NULL entries
length(metadata_filtered_list)
#names(metadata_filtered)
#head(metadata_filtered[[1]])
#names(metadata_filtered[[1]])



#map(metadata_filtered, function(x) head(x))

# Dec 4th, this one didn't really work.
# What I want is a count matrix for the different subsets (88) of patient-tumortype-celltype combinations.
# head(colnames(counts))
length(counts)
#names(counts)

metadata_combos <- c()

for(i in 1:length(metadata_filtered)) {
  to_add <- Filter(Negate(is.null), metadata_filtered[[i]])
  names(to_add)
  if(is.null(to_add)){
    break
  } else {
     metadata_combos <- append(metadata_combos, to_add)
  }
  
  # pat_ct_combo <- names(metadata_filtered_list[[i]])
  # print(pat_ct_combo)
}


#str(metadata_combos)
length(metadata_combos)
names(metadata_combos)

#class(pat_ct_combo)
#class(names(counts))
#head(metadata_combos[[1]])

#str(metadata_combos)

# patient_specific_cm_list <- purrr::map(counts, ~ make_patient_specific_count_matrix(filtered_metadata_ct_pp = metadata_combos, counts = .x))

#celltype_patient_specific_cm_list <- purrr::map2(counts, as.list(names(counts)) ~ divide_into_patient_specific_count_matrices(metadata_combos, .x, .y))

celltype_patient_specific_cm_list <- purrr::map2(
  counts,
  as.list(names(counts)),
  ~ divide_into_patient_specific_count_matrices(metadata_combos, .x, .y)
)

# save(
#   celltype_patient_specific_cm_list,
#   file = "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/results_10122025/pseudobulks_in_a_list.RData"
# )

# This results in kind of a list of lists of lists
length(celltype_patient_specific_cm_list[[1]][[1]]) #30 T cell
length(celltype_patient_specific_cm_list[[2]][[1]]) #28 Epithelial
length(celltype_patient_specific_cm_list[[3]][[1]]) #32 Myeloid
names(celltype_patient_specific_cm_list[[3]])

#result <- purrr::map(celltype_patient_specific_cm_list, ~ purrr::map(.x, sum_gene_expression))
# That is why the pseuo
result <- purrr::map(celltype_patient_specific_cm_list, ~ purrr::map(.x, ~ purrr::map(.x, pseudobulking)))

reduced_inner <- map(result, ~ reduce(.x, full_join, by = "gene"))
#str(reduced_inner)
length(reduced_inner)
# Step 2: reduce the outer list
final_result <- purrr::map(reduced_inner, ~ purrr::map(.x, ~ reduce(.x, full_join, by = "gene")))
#str(final_result)
length(final_result)
#str(result)

#str(celltype_patient_specific_cm_list)

# pseudobulk_t <- map(final_result[1], ~ reduce(.x, full_join, by = "gene"))
# str(pseudobulk_t)

# str(final_result[[1]])

pseudobulks <- purrr::map(final_result, ~ reduce(.x, full_join, by = "gene"))
#str(pseudobulks)

pseudobulks_filtered <- purrr::map(pseudobulks, function(pseudo_df) {
  columns_patient <- grep("patient", colnames(pseudo_df))
  pseudo_df[, c(2, columns_patient)] # Keep the gene column (2) and patient columns
})

#head(pseudobulks_filtered[[1]])

save(
  pseudobulks_filtered,
  file = PSEUDOBULK_OUTPUT
)


fwrite(
  new_metadata, 
  file = OUTPUT_PSEUDO_METADATA,
  sep = "\t",
  col.names = TRUE
)

# The list is still structured per cell type. Now alter the pseudobulking function.

#ct_pat_tt_combos <- unlist(celltype_patient_specific_cm_list)
#length(ct_pat_tt_combos)
#newer_metadata <- merge(new_metadata, numberofcells, by.x = 1, by.y = 1)
#head(newer_metadata)

# celltype_specific_count_matrices <- gather_celltypes(celltype_ind = "T", count_matrices_list = subsampled_cm_, metadata = new_metadata)


# pseudo_per_celltype <- purrr::map(ct_pat_tt_combos, ~ gather_and_sum(.x, counts, new_metadata))
# pseudo_per_celltype_dfs <- purrr::map(pseudo_per_celltype, function(inner_list){
#    reduce(inner_list, function(x, y) full_join(x, y, by = "gene"))
# })

# pseudo_per_celltype_dfs <- purrr::map(pseudo_per_celltype_dfs, function(df) {
#   df <- df[, c(2, 1, 3:ncol(df))]
# })
# str(pseudo_per_celltype)


# # For when the output comes from subsampling but is not actually subsampled
# pseudo_per_patient_per_celltype <- pseudobulking(CT, counts)
# pseudo_per_patient_per_celltype

# head(pseudo_per_patient_per_celltype[[1]])
# pseudo_per_celltype_df <- reduce(pseudo_per_patient_per_celltype, function(x, y) full_join(x, y, by = "gene"))
# head(pseudo_per_celltype_df)

# columns_myeloid <- grep("Myeloid", colnames(pseudo_per_celltype_df))
# myeloid_pseudobulks <- pseudo_per_celltype_df[, c(2, columns_myeloid) ] # nr 2 for the gene column
# head(myeloid_pseudobulks)

# fwrite(myeloid_pseudobulks, "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/snakemake_results_myeloid/myeloid/pseudobulk.tsv", sep = "\t")

# metadata_to_go <- data.frame(patient_name = c(colnames(myeloid_pseudobulks[2:ncol(myeloid_pseudobulks)])))
# metadata_to_go <- metadata_to_go %>%
#     tidyr::separate(patient_name, into = c("patientID", "tumor_type", "celltype"), sep = "_", remove = FALSE)

# number_of_cells <- map(subsamples, function(x) ncol(x))
# my_df <- data.frame(number_of_cells = unlist(number_of_cells))


# View the data frame
# print(my_df)

# head(metadata_to_go)
# metadata_to_go <- as.data.frame(metadata_to_go)
# my_df <- as.data.frame(my_df)
# metadata_to_go <-  merge(metadata_to_go, my_df, by.x = 1, by.y = 0)
# head(metadata_to_go)
# fwrite(metadata_to_go, "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/snakemake_results_myeloid/myeloid/pseudobulk_metadata.tsv", sep = "\t" )

# # # For a single celltype:
# pseudo_per_celltype <- gather_and_sum(CT, subsamples, new_metadata)
# pseudo_per_celltype_df <- reduce(pseudo_per_celltype, function(x, y) full_join(x, y, by = "gene"))
# pseudo_per_celltype_df <- pseudo_per_celltype_df[, c(2, 1, 3:ncol(pseudo_per_celltype_df))]
# str(pseudo_per_celltype_df)
## End for a single celltype

# # save(
# #     pseudo_per_celltype_df,
# #     file = file.path(OUTPUT_PATH, "pseudobulk.RData") # It should be pseudobulks per cell type of a single subsampling run in one file
# # )

# #pseudo_per_celltype_df[1:5,1:5]

## For filtering:
# idx_genes_count_zero <- which(rowSums(pseudo_per_celltype_df[, 2:ncol(pseudo_per_celltype_df)]) == 0)
# genes_count_zero <- pseudo_per_celltype_df$gene[idx_genes_count_zero]

# path_subsamples_base_dir <- str_split_i(OUTPUT_PATH, "/subsample_run", 1)
# print(path_subsamples_base_dir)
# #path_subsamples_base_dir <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/snakemake_results/subsampled"
# file_to_genes <- file.path(path_subsamples_base_dir, paste0("genes_to_filter_", CT, ".txt"))

# if(file.exists(file_to_genes)){
#   genes_to_filter <- fread(file_to_genes, header = FALSE)
#   genes_to_filter <- c(genes_to_filter$V1)
#   genes_to_filter <- append(genes_to_filter, genes_count_zero)
#   genes_to_filter <- unique(genes_to_filter)
#   genes_to_filter <- as.list(genes_to_filter)
#   fwrite(genes_to_filter, file = file_to_genes)
#   print(paste0("rewriting ", file_to_genes))
# } else {
#   genes_count_zero <- as.list(genes_count_zero)
#   fwrite(genes_count_zero, file = file_to_genes)
#   print(paste0("writing ", file_to_genes))
# }

#dir.create(file.path(OUTPUT_PATH, CT))

# fwrite(
#   pseudo_per_celltype_df, 
#   file = file.path(OUTPUT_PATH, CT, "pseudobulk.tsv"),
#   sep = "\t",
#   col.names = TRUE#,
# #  row.names = TRUE
# )

# fwrite(
#   new_metadata, 
#   file = file.path(OUTPUT_PATH, CT, "pseudobulk_metadata.tsv"),
#   sep = "\t",
#   col.names = TRUE#,
# #  row.names = TRUE
# )

# # Then for the separate subsample runs, I have separate files, which can function be run in parallel


# # # For not subsampled pseudobulk
# # OUTPUT_PATH <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/non_subsampled_pseudobulk"

# #  save(pseudo_per_celltype_df, file = file.path(OUTPUT_PATH, "pseudobulk.RData"))

# # celltype specific metadata 
# colnames(newer_metadata) <- c("sample_name", "patient", "sample_type", "celltype", "number_of_cells")

# newer_metadata_e <- newer_metadata %>%
#   filter(celltype == "Epithelial")
# nrow(newer_metadata_e)

# newer_metadata_t <- newer_metadata %>%
#   filter(celltype == "T")
# head(newer_metadata)
# nrow(newer_metadata_t)

# fwrite(newer_metadata_t, file.path(OUTPUT_PATH, "T", "celltype_pseudobulk.csv"))
# fwrite(newer_metadata_e, file.path(OUTPUT_PATH, "Epithelial", "celltype_pseudobulk.csv"))

# # celltype specific metadata per pair
# ct_metadata_count <- newer_metadata_t %>%
#   group_by(patient) %>%
#   tally() %>%
#   filter(n == 2)

# filtered_data <- newer_metadata_t %>%
#   filter(patient %in% ct_metadata_count$patient)

# fwrite(filtered_data, "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/non_subsampled_pseudobulk_T/celltype_pseudobulk_pairs_only.csv")


# ct_metadata_count <- newer_metadata_e %>%
#   group_by(patient) %>%
#   tally() %>%
#   filter(n == 2)

# filtered_data <- newer_metadata_e %>%
#   filter(patient %in% ct_metadata_count$patient)
# fwrite(filtered_data, "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/non_subsampled_pseudobulk_epithelial/network_pairs_only/celltype_pseudobulk_pairs_only.csv")
