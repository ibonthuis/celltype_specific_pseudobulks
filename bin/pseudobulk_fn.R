# make_pseudobulk <- function(count_matrix){
#     samples <- unique(colnames(count_matrix))
#     list_of_pseudo_counts <- map(samples, ~sum_gene_expression(.x, count_matrix)) %>%
#         set_names(samples[samples %in% colnames(count_matrix)]) %>%
#         discard(is.null)
#     return(list_of_pseudo_counts)
# }

meta_per_ct <- function(metadata, celltype_list){
    metadata_ct <- metadata %>%
      dplyr::filter(celltype %in% celltype_list) #%>%
      #dplyr::filter(patient_ID != "unpaired")
    return(metadata_ct)
}

sum_gene_expression <- function( count_matrix){ 
    if (is.null(ncol(count_matrix))) {
       print("No columns found so not calculated, make sure count_matrix is not NULL")
       return(NULL)
    } else {
        pseudo_counts <- rowSums(count_matrix)
        return(pseudo_counts)
    }
}


gather_celltypes <- function(celltype_ind, count_matrices_list, metadata) {
    # This function "gather_celltypes" filters metadata, and then takes the cell identifiers of the individual celltype specified by celltype_ind 
    metadata <- metadata %>%
        dplyr::filter(celltype == celltype_ind) 
    print(paste0(unique(metadata$celltype)))
    
    count_matrices_ct <- count_matrices_list[names(count_matrices_list) %in% metadata$patient_name]
    return(count_matrices_ct)
}


gather_and_sum <- function(celltype_ind, count_matrices_list, metadata) {
    celltype_specific_count_matrices <- gather_celltypes(celltype_ind, count_matrices_list, metadata)
    # Put the rownames, which are the genenames, into an extra column so that they can later function as column to be merged with other pseudo_counts
    ct_spec_pseudos <- purrr::map(celltype_specific_count_matrices, ~ sum_gene_expression(.x)) 
    # length(names(ct_spec_pseudos))
    ct_spec_pseudos <- purrr::imap(ct_spec_pseudos, function(x, name) {
        x <- as.data.frame(x)
        x$gene <- rownames(x)
        colnames(x) <- c(name, "gene")  # add the name as a new column
        return(x)
    })
    return(ct_spec_pseudos)

}


pseudobulking <- function(count_matrices_list){
    ct_spec_pseudos <- purrr::map(count_matrices_list, ~ sum_gene_expression(.x)) 
    # length(names(ct_spec_pseudos))
    ct_spec_pseudos <- purrr::imap(ct_spec_pseudos, function(x, name) {
        x <- as.data.frame(x)
        x$gene <- rownames(x)
        colnames(x) <- c(name, "gene")  # add the name as a new column
        return(x)
    })
    return(ct_spec_pseudos)
}


#' Extract Patient-Specific Metadata for a Given Tumor Type
#'
#' This function retrieves metadata for a specific patient and tumor type (being primary or metastatic (Lymph Node
#' in this case)), based on the provided cell type index. The metadata is filtered to include only the records
#' corresponding to the specified patient ID and tumor type.
#'
#' It is easiest to accompany this function with the expand_grid function from tidyr package.
#' So that one automatically makes all the patient, tumor type, cell type combinations.
#' @param patient A character string representing the unique identifier of the patient.
#' @param tumor_type A character string representing the tumor type of interest.
#' @param cell_type_index An integer representing the index for the cell type in the metadata list.
#'
#' @return A data frame containing the filtered metadata for the specified patient and tumor type.
#'         The data frame will include all relevant metadata fields specific to the treatment conditions.
#'
#' @details The function accesses a global metadata list, `metadata_per_ct`, which should
#'          be defined in the environment prior to calling this function. Each index in this list
#'          corresponds to a different cell type's metadata. The function ensures that the output
#'          contains only records that match both the provided patient ID and tumor type.
#'
#' @examples
#' combos <- tidyr::expand_grid(
#'  patient = patients,
#'  tumor_type = tumor_type,
#'  cell_type_index = seq_along(metadata_per_ct) 
#' )
#' Apply it with a function from purrr package:
#' results <- pmap(combos, ~ meta_per_patient_and_tt(..1, ..2, ..3))
#' 
#' Or with just one combination of patient and celltype and tumor type:
#' Assuming patient ID is "P001", tumor type is "Primary", and the cell type index is 1
#' filtered_metadata <- meta_per_patient_and_tt("P001", "Primary", 1)
#'
#' @export
meta_per_patient_and_tt <- function(patient, tumor_type, cell_type_index) {
  metadata_ct <- metadata_per_ct[[cell_type_index]]  # Get the appropriate metadata for this index

  filtered_metadata_ct_pp <- metadata_ct %>%
    filter(patient_ID == patient) %>%
    filter(GroupID == tumor_type)
list_name <- paste0()

  return(filtered_metadata_ct_pp)
}

filter_metadata_50 <- function(metadata_per_subset) {
  # this function actually does nothing other than warn you if the number of rows of the metadata of the subset is smaller than 100. Then it returns null, in that case, the user can filter the returned df 
  # I used metadata_filtered <- map(results, ~ filter_metadata_100(.x))) followed by:
  # metadata_filtered_list <- Filter(Negate(is.null), metadata_filtered)
    #print(paste0(unique(metadata_per_subset$patient_ID)))
  print(nrow(metadata_per_subset))
  if (nrow(metadata_per_subset) < 50) {
     metadata_per_subset <- NULL
    print(paste0(unique(metadata_per_subset$patient_ID), " has less than 50 ", unique(metadata_per_subset$celltype), " cells" ))

   } 
   #else {
  #    print(paste0(unique(metadata_per_subset$patient_ID), " has more than 100 ", unique(metadata_per_subset$celltype), " cells" ))
  # }
  patient_id <- unique(metadata_per_subset$patient_name)
  return(setNames(list(metadata_per_subset), patient_id))
}

#setNames(list(sampled_df), patient_id)

make_patient_specific_count_matrix <- function(filtered_metadata_ct_pp, counts){ # , OUTPUT_DIR
  # metadata must be already filtered for celltype
  idents_to_keep <- filtered_metadata_ct_pp$V1
  patient_id <- paste(unique(filtered_metadata_ct_pp$patient_ID), unique(filtered_metadata_ct_pp$GroupID), unique(filtered_metadata_ct_pp$celltype), sep = "_")
  print(paste0(patient_id))

 # file_path <- file.path(OUTPUT_DIR, paste0(name, ".RData"))
 # print(file_path)

  print(paste0(idents_to_keep[1:5]))
  # print(paste0(head(colnames(counts))))
  counts <- as.matrix(counts)
  counts_ct_pp <- counts[, colnames(counts) %in% idents_to_keep] 

  return(setNames(list(counts_ct_pp), patient_id))
}


divide_into_patient_specific_count_matrices <- function(filtered_metadata_ct_pp, counts_divided_by_celltype, celltype){
    # retrieve celltype from names of list of count matrix 
    ct <- celltype
    print(paste0(ct))
    # Filter list of metadatas
    metadata_subset <- filtered_metadata_ct_pp[grep(ct, names(filtered_metadata_ct_pp))]
   #print(paste0(head(metadata_subset$V1)))
    counts_subset <- purrr::map(metadata_subset, ~ make_patient_specific_count_matrix(.x, counts_divided_by_celltype))

    return(setNames(list(counts_subset), ct))
}

filter_genecount_zero <- function(bulk) {
  bulk <- bulk[rowSums(bulk) != 0,]
  return(bulk)
}