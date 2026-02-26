### Loading libraries
required_libraries <- c(
    "data.table",    
    "dplyr",
    "Seurat",
    "stringr",
    "ggplot2",
#   "limma",
 #  "rlang",
  # "purrr"
    "optparse"
  )

for (lib in required_libraries) {
  suppressPackageStartupMessages(library(lib, character.only = TRUE, quietly = TRUE))
}

### Options
options(stringsAsFactors = FALSE)

### Command line options
option_list <- list(

    optparse::make_option(
        c("-s", "--seuratobject"),
        type = "character",
        default = NULL,
        help = "Path to the seurat file in RData format.",
        metavar = "character"),
    optparse::make_option(
        c("-d", "--discoverydata"),
        type = "character",
        default = NULL,
        help = "Path to the discovery data file.",
        metavar = "character"),
    optparse::make_option(
        c("-c", "--celltypes"),
        type = "character",
        default = NULL,
        help = "A list of cell types. In the format of",
        metavar = "character"),
    optparse::make_option(
        c("-o", "--filtered_metadata"),
        type = "character",
        default = NULL,
        help = "Path to the output of filtered metadata",
        metavar = "character"),
    optparse::make_option(
        c("-r", "--filtered_counts"),
        type = "character",
        default = NULL,
        help = "Path to the output of filtered counts",
        metavar = "character"
    )

)

opt_parser <- optparse::OptionParser(option_list = option_list)
opt <- optparse::parse_args(opt_parser)

## Initialize variable
SEURAT <- opt$seuratobject
#OUTPUT_PATH <- opt$output_dir
CELLTYPES <- opt$celltypes
OUTPUT_FILT_METADATA <- opt$filtered_metadata
OUTPUT_FILT_COUNTS <- opt$filtered_counts
DISCOVERY_DATA <- opt$discoverydata

## Debug
# SEURAT <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/data/input_data/singlecell.RData"
# CELLTYPES <- list("T", "Epithelial", "Myeloid")
# # OUTPUT_FILT_COUNTS <- "count_matrix.RData"
# # OUTPUT_FILT_METADATA <- "metadata_single_cells_filtered.tsv"
# DISCOVERY_DATA <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/data/input_data/discovery_indegrees.csv"
# When running it outside of snakemake RUN THIS line, and comment out line 101 list_of_celltypes <- str_split_1(CELLTYPES, ",")
# OUTPUT_PATH <- "test"
# setwd("/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks")
# dir.create(OUTPUT_PATH, showWarnings = FALSE, recursive = TRUE)

## Functions
source("bin/create_count_matrix_fn.R")
#setwd("celltype_specific_pseudobulks")
## Create output directory
#dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

## Setting theme for plots
standard_colors <- RColorBrewer::brewer.pal(8, "Set1")
the_theme <- ggplot2::theme_set(
    theme_bw() +
        theme(
            plot.title = element_text(size = 28),
            text = element_text(size = 26, colour = "black"),
            axis.title = element_text(size = 28, colour = "black"),
            axis.text = element_text(size = 18, colour = "black"),
            legend.title = element_text(size = 28, colour = "black"),
            legend.text = element_text(size = 26, colour = "black"),
            
        )
)

## Computing
discovery_data <- fread(DISCOVERY_DATA)
print(colnames(discovery_data)[1:5])
genes_to_filter <- discovery_data$V1
ALL <- get(load(SEURAT))
count_matrix <- LayerData(ALL, assay = "RNA", layer = "counts")
nrow(count_matrix)
ALL@meta.data$celltype_old <- ALL@meta.data$celltype # Just to make sure to keep a copy of the cell type annotation including CD8NK, PlasmaB etc.

ALL@meta.data$celltype <- gsub("CD8NK", "T", ALL@meta.data$celltype)
ALL@meta.data$celltype <- gsub("PlasmaB", "B", ALL@meta.data$celltype)
ALL@meta.data$celltype <- gsub("Plasmablast", "B", ALL@meta.data$celltype)

ALL@meta.data$celltype <- gsub("PlasmacytoidDendritic", "Myeloid", ALL@meta.data$celltype)
metadata <- ALL@meta.data

# metadata <- metadata %>%
#   mutate(celltype_new = case_when(
#     celltype == "PlasmacytoidDendritic" ~ "Myeloid",
#     celltype == "PlasmaB" ~ "B",
#     celltype == "Plasmablast" ~ "B",
#     celltype == "CD8NK" ~ "T",
#     TRUE ~ celltype  # Keep the original value for other cell types
#   ))

metadata <- metadata %>%
  mutate(groupid_new = case_when(
    GroupID == "LymphNode" ~ "Metastasis",
    TRUE ~ GroupID  # Keep Primary as Primary 
  )) #%>%
  # mutate(patient_ID = case_when(
  #   SampleID == "GSM5457202" ~ "patient21_unpaired",
  #   SampleID == "GSM5457211" ~ "patient22_unpaired",
  #   TRUE ~ patient_ID  # Keep Primary as Primary
  # ))

unique(metadata$patient_ID)
#metadata$patient_metprim <- paste(metadata$patient_ID, metadata$groupid_new, sep = "_") # This I didn't use down there

# I could include the unpaired samples just for network building....
#metadata <- metadata %>% 
#  filter(patient_ID != "unpaired")
metadata$patient_name <- paste(metadata$patient_ID, metadata$celltype, metadata$groupid_new, sep = "-")

# Run str_split_1 

#list_of_celltypes <- CELLTYPES
#CELLTYPES <- "T,Epithelial,Myeloid"
# # When running it outside of snakemake RUN THIS line, and comment out line 101 list_of_celltypes <- str_split_1(CELLTYPES, ",")
# TO DO: Can make an if statement....
if(class(CELLTYPES) == "character"){
  list_of_celltypes <- str_split(CELLTYPES, ",")
  list_of_celltypes <- list_of_celltypes[[1]]
} else {
   list_of_celltypes <- CELLTYPES
}
# print(paste0(class(list_of_celltypes)))
# print(paste0(list_of_celltypes))

count_matrix <- count_matrix[rownames(count_matrix) %in% genes_to_filter, ]
nrow(count_matrix) # 15105

# Filter count_matrix for cell types of interest
#filtered_counts <- create_cell_counts_of_cell_types(metadata, list_of_celltypes, count_matrix)
filtered_counts <- purrr::map(list_of_celltypes, ~create_cell_counts_of_cell_types(metadata, .x, count_matrix))
#str(filtered_counts)
filtered_counts <- unlist(filtered_counts)
# Filter count matrix for more than 50 cells in the sample


# Filter count_matrix for genes expressed in more than 1% of cells
# Double check whether it is split between the celltypes

#filtered_counts_genes <- filter_counts_by_nonzero_geneentries(filtered_counts, 1)
#nrow(filtered_counts_genes)
# ncol(filtered_counts[[1]])
# filtered_by_sparsity <- purrr::map(filtered_counts, ~filter_counts_by_nonzero_geneentries(.x, 1))


filtered_metadata <- meta_per_ct(metadata, list_of_celltypes)
#str(filtered_metadata)

numberofcells <- as.data.frame(table(filtered_metadata$patient_name))


lessthan100 <- numberofcells[ numberofcells$Freq > 100, ]
#nrow(lessthan100)

filtered_metadata_cellcount <- filtered_metadata[filtered_metadata$patient_name %in% lessthan100$Var1, ]
nrow(filtered_metadata)
nrow(filtered_metadata_cellcount) # Filteres 730 rows in the metadata, and 35 patient-sample-ct combos (Epithelial, Myeloid and T cell)


#filtered_counts_by_cellcount <- filtered_counts[, colnames(filtered_counts) %in% rownames(filtered_metadata_cellcount)]

filtered_counts_by_cellcount <- purrr::map(
  filtered_counts,
  ~ .x[, colnames(.x) %in% rownames(filtered_metadata_cellcount)]
)



# dim(filtered_counts_by_cellcount[[1]])
# dim(filtered_counts[[1]])
# dim(filtered_counts_by_cellcount[[2]])
# dim(filtered_counts[[2]])

# dim(filtered_counts_by_cellcount[[3]])
# dim(filtered_counts[[3]])


# str(filtered_counts_by_cellcount)

# nrow(filtered_metadata_cellcount)
# ncol(filtered_counts)

# head( rownames(filtered_metadata_cellcount))

for (i in 1:length(filtered_counts_by_cellcount)) {
   print(paste0("celltype is ", names(filtered_counts_by_cellcount)[[i]], " and rownumber", nrow(filtered_counts_by_cellcount[[i]])))
}
#names(filtered_counts_by_cellcount)
# filtered_t <- filtered_counts_by_cellcount[1]
# str(filtered_t)

# filter_t_sparsity <-  purrr::map(filtered_t, ~filter_counts_by_nonzero_geneentries(.x, 0.05)) # min 50 cells: 18030 genes  # min 100 cells: 18011
# filter_t_sparsity <-  purrr::map(filtered_t, ~filter_counts_by_nonzero_geneentries(.x, 1)) # min 50 cells: 10591 genes  # min 100 cells: 10589
# filter_t_sparsity <-  purrr::map(filtered_t, ~filter_counts_by_nonzero_geneentries(.x, 0.5)) # # min 50 cells: 12136  # min 100 cells: 12136


# TO DO: instead of filtering by sparsity in this step, filter by protein-coding genes
# Only later filter for non-zero genes.

#filter_sparsity <-  purrr::map(filtered_counts_by_cellcount, ~filter_counts_by_nonzero_geneentries(.x, 0.5))
#ncol(filter_sparsity[[1]]) #incl myeloid cells 104030
#see_filtered <- purrr::map(filtered_counts, ~filter_counts_by_nonzero_geneentries(.x, 1))

for (i in 1:length(filtered_counts_by_cellcount)) {
   print(paste0(names(filtered_counts_by_cellcount[i]), nrow(filtered_counts_by_cellcount[[i]])))
}
# filtered_sparsity <- unlist(filter_sparsity)
# cm_all <- flatten(filtered_sparsity)
#cm_all <- do.call(cbind, filter_sparsity)

print(paste0("; This directory is the home directory:", getwd()))
#setwd("/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/results_04122025")


save(
    filtered_counts_by_cellcount,
    file = OUTPUT_FILT_COUNTS #301 MB for c("CD8NK", "T", "Epithelial")
)

# TO DO: implement the below in snakemake and make it possible to call them with the wildcard in the next script.
# # Assign each list element to a separate variable
# list_element_1 <- filter_sparsity[[1]]
# list_element_2 <- filter_sparsity[[2]]
# list_element_3 <- filter_sparsity[[3]]

# # Save all three variables in the same RData file
# save(
#   list_element_1,
#   list_element_2,
#   list_element_3,
#   file = OUTPUT_FILT_COUNTS
# )


fwrite(
  filtered_metadata_cellcount,
  file = OUTPUT_FILT_METADATA,
  sep = "\t",
  col.names = TRUE,
  row.names = TRUE
)

# table(metadata$celltype)
# unique(metadata$celltype)
# metadata$celltype_old <- metadata$celltype
# metadata$celltype <- gsub("CD8NK", "T", metadata$celltype)
# metadata$celltype <- gsub("PlasmaB", "B", metadata$celltype)
# metadata$celltype <- gsub("Plasmablast", "B", metadata$celltype)

# metadata$celltype <- gsub("PlasmacytoidDendritic", "Myeloid", metadata$celltype)


# ALL@meta.data$celltype_old <- ALL@meta.data$celltype

# ALL@meta.data$celltype <- gsub("CD8NK", "T", ALL@meta.data$celltype)
# ALL@meta.data$celltype <- gsub("PlasmaB", "B", ALL@meta.data$celltype)
# ALL@meta.data$celltype <- gsub("Plasmablast", "B", ALL@meta.data$celltype)

# ALL@meta.data$celltype <- gsub("PlasmacytoidDendritic", "Myeloid", ALL@meta.data$celltype)
# # umap of new cell annotations
# DimPlot(ALL, reduction = "umap", group.by = "celltype")

# head(metadata)

# unique(metadata$orig.ident)
# unique(Idents(ALL))
# Idents(ALL) <- ALL$orig.ident


# display.brewer.all()
# scales::show_col(scales::hue_pal()(42))

# specific_col_scheme <- scales::hue_pal()(42)
# specific_col_scheme[39] <- "black"
# specific_col_scheme[40] <- "blue"
# DimPlot(ALL, reduction = "umap", group.by = "orig.ident", cols = specific_col_scheme)


# paste(metadata$orig.ident, metadata$celltype, metadata$patient_ID, sep = "-")


# subset <- metadata %>%
#   filter(seurat_clusters == 16)

# table(subset$orig.ident)

# col_epithelial_cluster <- scales::hue_pal()(30)
# col_epithelial_cluster[17] <- "black"

# DimPlot(ALL, reduction = "umap", group.by = "seurat_clusters", cols = col_epithelial_cluster)

# pdf("/storage/kuijjerarea/ine/breast_met/single_cell/Figures/merged_LN_MET_shows_weird_epithlial_clusters.pdf", w = 12) 
# DimPlot(ALL, reduction = "umap", group.by = "orig.ident", cols = specific_col_scheme)
# dev.off()

# newID <- rep(NA, 30)
# newID[c(4)] <- "Endothelial"
# newID[c(2, 8, 19, 21, 28)] <- "B"
# newID[c(5, 15, 20, 25, 22, 16)] <- "Epithelial"
# newID[c(9, 12, 26, 27, 29)] <- "Fibroblast"
# newID[c(11, 23)] <- "Myeloid"
# newID[c(14)] <- "B"
# newID[c(10)] <- "B"
# newID[c(0, 1, 3, 6, 7, 13, 17, 18)] <- "T"
# newID[c(24)] <- "Myeloid"
# unique(newID)
# newID <- c("T", newID)
# newID <- newID[c(1:30)]
# #newID[c(2)] <- "CD8/NK"
# unique(ALL$seurat_clusters)

# Idents(ALL) <- ALL$seurat_clusters
# levels(Idents(ALL)) <- newID
# ALL$new_id <- Idents(ALL)
# metadata <- ALL@meta.data
# list_of_celltypes <- unique(metadata$new_id)


# DimPlot(ALL, reduction = "umap", group.by = "new_id")#, cols = col_epithelial_cluster)
# DimPlot(ALL, reduction = "umap", group.by = "celltype")#, cols = col_epithelial_cluster)

# length(unique(ALL$orig.ident))

# pdf("/storage/kuijjerarea/ine/breast_met/single_cell/Figures/merged_LN_MET_umap_new_id_22092025.pdf") 
# DimPlot(ALL, reduction = "umap", group.by = "new_id", label = TRUE)
# dev.off()


# subset_epithelial <- ALL@meta.data %>%
#   filter(new_id == "Epithelial")
# nrow(subset_epithelial)

# subset_T <- ALL@meta.data %>%
#   filter(new_id == "T")
# nrow(subset_T)

# subset_mye <- ALL@meta.data %>%
#   filter(new_id == "Myeloid")

# head(subset_epithelial)

# length(unique(subset_epithelial$patient_sampleID))

# for_boxplot_epi <- as.data.frame(table(subset_epithelial$orig.ident))
# for_boxplot_epi$celltype <- "Epithelial"

# for_boxplot_t <- as.data.frame(table(subset_T$orig.ident))
# for_boxplot_t$celltype <- "T"

# data_cellnumber <- rbind(for_boxplot_epi, for_boxplot_t)

# jitterplot <- ggplot(data_cellnumber, aes(x = celltype, y = Freq))+
#                 geom_boxplot()+
#                 geom_jitter(width = 0.1, size = 3, alpha = 1)+
#                 scale_y_log10()+
#                 geom_hline(yintercept = 50, linetype = "dashed")+
#                 annotate("text", label= "50", y = 57, x = 0.5)+
#                 geom_hline(yintercept = 2000, linetype = "dashed")+
#                 annotate("text", label= "2000", y = 2300, x = 0.5)+  
#                 ylab("Log10 # cells")+
#                 theme(axis.title.x = element_blank())

# outpath <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/more_than_50_cells"
# pdf(file.path(outpath, "jitterplot_log10_labeledthresholds.pdf"))
# jitterplot
# dev.off()

# metadata <- fread("/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/test/metadata_single_cells.tsv")

# unique(metadata$celltype)

# subset_met <-  ALL@meta.data %>%
#   filter(GroupID == "LymphNode")
# nrow(subset_met)

# subset_prim <- ALL@meta.data %>%
#   filter(GroupID == "Primary")
# nrow(subset_prim)

# subset_met <-  metadata %>%
#   filter(GroupID == "LymphNode")
# nrow(subset_met)

# subset_prim <- metadata %>%
#   filter(GroupID == "Primary")
# nrow(subset_prim)

# for_barplot_met <- as.data.frame(table(subset_met$patient_ID, subset_met$FlatFormID))
# for_barplot_met <- for_barplot_met %>%
#   filter(Freq > 0) %>%
#   filter(Var1 != "unpaired")
# head(for_barplot_met)
# colnames(for_barplot_met) <- c("patient", "dataset", "cellnumber")
# for_barplot_met$Sample <- "Metastasis"

# for_barplot_prim <- as.data.frame(table(subset_prim$patient_ID, subset_prim$FlatFormID))
# for_barplot_prim <- for_barplot_prim %>%
#   filter(Freq > 0)  %>%
#   filter(Var1 != "unpaired")

# colnames(for_barplot_prim) <- c("patient", "dataset", "cellnumber")
# for_barplot_prim$Sample <- "Primary"

# #for_barplot_primmet <- merge(for_barplot_met, for_barplot_prim, by.x = 1, by.y =1)
# for_barplot_primmet <- rbind(for_barplot_met, for_barplot_prim)

# for_barplot_primmet <- for_barplot_primmet %>%
#   filter(patient != "unpaired")
# head(for_barplot_primmet)
# class(for_barplot_primmet$patient)
# # remove unpaired from the factor

# for_barplot_primmet$patient <- as.character(for_barplot_primmet$patient)
# for_barplot_primmet$patient <- as.factor(for_barplot_primmet$patient)
# for_barplot_primmet$patient



# patients_plot <- ggplot(for_barplot_primmet, aes(patient, cellnumber, fill = Sample, label = dataset)) + 
#     geom_bar(stat="identity") + 
#     facet_wrap(~dataset, scales="free")+
#     labs(x = "Patient", y = "# cells") +
#     theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.title.x = element_blank())+
#     scale_fill_manual(values = c("#ff69b4", "lightsteelblue2"))

# patients_plot


# pdf(file.path(outpath, "thewholeoverview_diff_color_notjust_over50.pdf"), h = 10, w = 10)
# patients_plot
# dev.off()


# getwd()
# cibersort_input <- "/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks/cibersort_input"
# #setwd("/storage/kuijjerarea/ine/projects/BRCA_SINGLECELL_TO_PSEUDOBULK/celltype_specific_pseudobulks")
# dir.create(cibersort_input, showWarnings = FALSE, recursive = TRUE)

# setdiff(colnames(filtered_counts_genes), rownames(filtered_metadata))
# head(Idents(ALL))

# save(
#     filtered_counts_genes,
#     file = file.path(cibersort_input, "countmatrix_filtered_new_anno.RData") #301 MB for c("CD8NK", "T", "Epithelial")
# )

# # the headers need to become the celltypes. I can get them from the filtered_metadata, but need to make sure that the headers of the count_matrix match the rownames. 
# metadata_ordered <- filtered_metadata[match(colnames(filtered_counts_genes), rownames(filtered_metadata)), ]
# head(metadata_ordered)
# head(colnames(filtered_counts_genes))

# head(filtered_counts_genes)
# head(filtered_metadata)

# genes <- rownames(filtered_counts_genes)
# count_matrix_for_saving <- as_tibble(filtered_counts_genes)
# # double check the order of the colnames 
# metadata_ordered <- filtered_metadata[match(colnames(count_matrix_for_saving), rownames(filtered_metadata)), ]

# colnames(count_matrix_for_saving) <- filtered_metadata$new_id
# count_matrix_for_saving$genes <- genes
# head(count_matrix_for_saving)

# ncol(count_matrix_for_saving)
# count_matrix_for_saving <- count_matrix_for_saving[, c(130311, 1:130310)]


# fwrite(
#   filtered_metadata, 
#   file = file.path(cibersort_input, "metadata_single_cells_filtered_new_anno.tsv"),
#   sep = "\t",
#   col.names = TRUE,
#   row.names = TRUE
# )


# save(
#     count_matrix_for_saving,
#     file = file.path(cibersort_input, "countmatrix_filtered_new_anno.RData") #301 MB for c("CD8NK", "T", "Epithelial")
# )


# fwrite(
#   count_matrix_for_saving,
#   file = file.path(cibersort_input, "for_signature_matrix.txt"),
#   sep = "\t",
#   col.names = TRUE,
#   row.names = FALSE
# )
