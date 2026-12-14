# PIKMOM: Pathway-induced multi-omics integration

# Load packages
library(igraph)
library(SNFtool)
library(quadprog)
library(CIMLR)

source("R/combine_kernels2.R")
load("R/geneRegroup_pathway_igraph.RData")
load("data/TCGA_LGG.RData")

# Set parameters
tune <- 0.5
K <- 20
alpha <- 0.5
K_range <- 2:8

# Z-score normalization (samples x features)
SXmRNA <- standardNormalization(as.matrix(TCGA_LGGmRNA))
SXmethy <- standardNormalization(as.matrix(TCGA_LGGmethy))
SXmiRNA <- standardNormalization(as.matrix(TCGA_LGGmiRNA))

# Pathway-induced kernels

difker_list_mRNA <- list()
difker_list_methy <- list()

for (i in seq_along(filtered_graphs)) {
  
  # Clean pathway graph
  target_pathway <- filtered_graphs[[i]]
  node_names <- vertex_attr(target_pathway, "name")
  na_node_idx <- which(is.na(node_names))
  
  if (length(na_node_idx) > 0) {
    target_pathway_clean <- delete_vertices(target_pathway, na_node_idx)
  } else {
    target_pathway_clean <- target_pathway
  }
  
  clean_node_names <- vertex_attr(target_pathway_clean, "name")
  A_matrix <- as_adjacency_matrix(
    target_pathway_clean, sparse = FALSE
  )
  
  # mRNA pathway-induced kernel
  common_mRNA <- intersect(colnames(SXmRNA), clean_node_names)
  
  if (length(common_mRNA) < 2) next
  
  A_matrix_mRNA <- A_matrix[
    common_mRNA, common_mRNA, drop = FALSE
  ]
  SXmRNA_common <- SXmRNA[, common_mRNA, drop = FALSE]
  
  d_degree_mRNA <- colSums(A_matrix_mRNA)
  D_matrix_mRNA <- diag(d_degree_mRNA)
  L_matrix_mRNA <- D_matrix_mRNA - A_matrix_mRNA
  
  eigen_res_mRNA <- eigen(L_matrix_mRNA)
  R_mRNA <- eigen_res_mRNA$vectors
  Lamda_mRNA <- eigen_res_mRNA$values
  
  dif_mRNA <- R_mRNA %*%
    diag(exp(-tune * Lamda_mRNA)) %*%
    t(R_mRNA)
  
  difker_mRNA <- SXmRNA_common %*%
    dif_mRNA %*%
    t(SXmRNA_common)
  
  difker_list_mRNA[[i]] <- difker_mRNA
  
  # Methylation pathway-induced kernel
  common_methy <- intersect(colnames(SXmethy), clean_node_names)
  
  if (length(common_methy) < 2) next
  
  A_matrix_methy <- A_matrix[
    common_methy, common_methy, drop = FALSE
  ]
  SXmethy_common <- SXmethy[, common_methy, drop = FALSE]
  
  d_degree_methy <- colSums(A_matrix_methy)
  D_matrix_methy <- diag(d_degree_methy)
  L_matrix_methy <- D_matrix_methy - A_matrix_methy
  
  eigen_res_methy <- eigen(L_matrix_methy)
  R_methy <- eigen_res_methy$vectors
  Lamda_methy <- eigen_res_methy$values
  
  dif_methy <- R_methy %*%
    diag(exp(-tune * Lamda_methy)) %*%
    t(R_methy)
  
  difker_methy <- SXmethy_common %*%
    dif_methy %*%
    t(SXmethy_common)
  
  difker_list_methy[[i]] <- difker_methy
}

# Remove empty entries
difker_list_mRNA <- Filter(Negate(is.null), difker_list_mRNA)
difker_list_methy <- Filter(Negate(is.null), difker_list_methy)

# miRNA affinity kernel

Dist_miRNA <- sqrt(
  dist2(as.matrix(SXmiRNA), as.matrix(SXmiRNA))
)

W_miRNA <- affinityMatrix(Dist_miRNA, K, alpha)

# Multi-omics kernel integration

combined_list <- c(
  difker_list_mRNA,
  difker_list_methy,
  list(miRNA = W_miRNA)
)

kernels_list <- lapply(combined_list, function(mat) {
  list(kernel = mat)
})

PIKMOM_result <- combine.kernels2(
  X = kernels_list,
  method = "sparse-UMKL",
  scale = FALSE
)

W_fused <- PIKMOM_result$kernel

# Estimate the number of clusters

data <- list(
  t(SXmRNA),
  t(SXmethy),
  t(SXmiRNA)
)

cluster_estimate <- CIMLR_Estimate_Number_of_Clusters(
  all_data = data,
  NUMC = K_range,
  cores.ratio = 0
)

best_K <- K_range[which.min(cluster_estimate$K1)]

print(cluster_estimate)
print(best_K)

# Molecular subtyping

set.seed(886)

km_final <- kmeans(
  W_fused,
  centers = best_K,
  nstart = 25
)

group <- km_final$cluster
names(group) <- rownames(SXmRNA)

print(table(group))
