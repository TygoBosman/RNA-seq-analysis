library(DESeq2)
library(pheatmap)
library(stringr)
library(NbClust)
library(mclust)
library(dendextend)

contrasts <- readRDS(str_glue("../Data/PDAMP/contrasts_against_mock.rds"))
heatmap_dir <- "../Data/Heatmaps"

# - - - Starting values - - - - - - - - - - - - -
# grep("Pep1", names(contrasts$results_list), value = TRUE) # Checks how the treatments are named. Specified by Pep1 etc.

# - - - Define datapoints for plotting (reference_id and time_levels can be ignored for the most part) - - - - - - - -
reference_id <- contrasts$ref_label  # e.g. "mock"
time_levels <- c("t0.5", "t2", "t6", "t24")
temperature_id <- "T21"

treatment_id <- "SCOOP10" # Change the treatment tested here to one of the tested treatments (flg22, Pep1, nlp24, SCOOP10)
optimal_k <- 4 # as determined by NbCLust, can be any number



# - - - Define names for calculations and file saving - - - - -
keys <- paste(temperature_id, treatment_id, time_levels, sep = "__")
contrast_name <- paste(treatment_id, "vs", reference_id, "at", temperature_id)


# - - - Extract the results for the specified treatment and temperature - - - - - - - -
res_by_time <- contrasts$results_list[keys]
names(res_by_time) <- time_levels

# Assemble log2 fold changes and adjusted p-values into genes x time matrices
lfc_mat <- do.call(
  cbind,
  lapply(res_by_time, function(res) res$log2FoldChange)
)
padj_mat <- do.call(
  cbind,
  lapply(res_by_time, function(res) res$padj)
)

rownames(lfc_mat) <- rownames(res_by_time[[1]])
rownames(padj_mat) <- rownames(res_by_time[[1]])



# Keep genes with finite LFCs at every timepoint
complete_lfc <- rowSums(is.finite(lfc_mat)) == ncol(lfc_mat)

if (!any(complete_lfc)) {
  stop("No genes have finite LFCs at all timepoints.")
}

lfc_eligible <- lfc_mat[complete_lfc, , drop = FALSE]

# Limit the input size for faster EM fitting
gene_means <- rowMeans(lfc_eligible)

gene_var <- rowSums(sweep(lfc_eligible, 1, gene_means, FUN = "-")^2) / (ncol(lfc_eligible) - 1)
names(gene_var) <- rownames(lfc_eligible)

selected_genes <- names(sort(gene_var, decreasing = TRUE))[
  seq_len(min(24003, length(gene_var))) # can edit the amount of genes tested (total = 24,003)
  ]

# Keep the actual log2 fold changes: positive = higher in treatment than mock, negative = reverse
cluster_input <- as.data.frame(lfc_eligible[selected_genes, , drop = FALSE], check.names = FALSE)




# - - - Check the number of clusters that is optimal - - - - - - -
x_all <- as.matrix(lfc_eligible)
finite_rows <- apply(x_all, 1, function(x) all(is.finite(x)))
x_all <- x_all[finite_rows, , drop = FALSE]

# Use the top 2,000 variable genes as a pool
gene_var_all <- apply(x_all, 1, var)
names(gene_var_all) <- rownames(x_all)

pool_size <- min(2000L, nrow(x_all))
gene_pool <- names(sort(gene_var_all, decreasing = TRUE))[seq_len(pool_size)]

# Draw a random subset of genes from the pool for testing the optimal clustering number
set.seed(101)  # controls which genes are sampled
genes_subset <- sample(gene_pool, min(500L, length(gene_pool))) # able to change test pool size by editing the 500L number here
x_test <- as.data.frame(x_all[genes_subset, , drop = FALSE])


# - - - Run NbClust - - - - - - - - - - - - -
# # # Important to note is that NbClust takes a long time to run. Only run it for the first time to determine the optimal number of clusters. After that, you can set the optimal number of clusters and skip this step. # # #
set.seed(1)
nb_subset <- NbClust(
  data = x_test,
  distance = "euclidean",
  min.nc = 2,
  max.nc = min(75, nrow(x_test) - 1), # able to change the max amount of clusters checked here 
  method = "kmeans"
)

print(nb_subset$Best.nc)



# - - - Hierarchical clustering - - - - - - - - - - - - - -

# cluster_input: genes in rows, timepoints in columns
x <- as.matrix(cluster_input)
stopifnot(all(is.finite(x)))

gene_dist <- dist(x, method = "euclidean")
hc <- hclust(gene_dist, method = "ward.D2")

gene_clusters <- cutree(hc, k = optimal_k)
names(gene_clusters) <- rownames(x)

cluster_id <- gene_clusters[rownames(x)]

# - - - Calculate each cluster's direction - - - - - - - - -
cluster_profiles <- aggregate(
  as.data.frame(x),
  by = list(cluster = as.integer(cluster_id)),
  FUN = median
)

profile_matrix <- as.matrix(
  cluster_profiles[, colnames(x), drop = FALSE]
)

cluster_profiles$direction <- apply(profile_matrix, 1, function(profile) {
  if (all(profile > 0)) {
    "always upregulated"
  } else if (all(profile < 0)) {
    "always downregulated"
  } else {
    "mixed"
  }
})



# - - - Assign directions (expression relative to the mock) to the clusters - - - - -
direction_levels <- c(
  "always upregulated",
  "mixed",
  "always downregulated"
)

cluster_profiles$direction <- factor(
  cluster_profiles$direction,
  levels = direction_levels
)


# - - - Order clusters by direction, then by their cluster number - - - - -
cluster_profiles <- cluster_profiles[
  order(cluster_profiles$direction, cluster_profiles$cluster),
  ,
  drop = FALSE
]

cluster_order <- cluster_profiles$cluster


# - - - Builds tree with order from before - - - - -
tree_gene_order <- rownames(x)[hc$order] # Preserve the hierarchical tree order within each cluster

ordered_genes <- unlist(
  lapply(cluster_order, function(cl) {
    tree_gene_order[cluster_id[tree_gene_order] == cl]
  }),
  use.names = FALSE
)

# - - - Rotate dendrogram branches to follow the specified order - - - -
dend <- as.dendrogram(hc)

dend_ordered <- dendextend::rotate(
  dend,
  order = ordered_genes
)


# - - - Function to swap the order of branches at a specified path in the dendrogram - - - -
swap_at_path <- function(dend, path) { 
  if (length(path) == 0L) {
    if (length(dend) < 2L) stop("Path points to a leaf, not a branch.")
    tmp <- dend[[1]]
    dend[[1]] <- dend[[2]]
    dend[[2]] <- tmp
    return(dend)
  }

  i <- path[1]
  dend[[i]] <- swap_at_path(dend[[i]], path[-1])
  dend
}

# dend_ordered <- swap_at_path(dend_ordered, path = c(2L)) # rotate the root of the branch at path specified (integer(0) gives the root)



hc_ordered <- as.hclust(dend_ordered)

# - - - Print the cluster and assigned direction - - - - - -
print(
  cluster_profiles[
    order(cluster_profiles$cluster),
    c("cluster", "direction")
  ]
)

# - - - Check the dendrogram's leaf order - - - - - - 
tree_gene_order <- hc_ordered$labels[hc_ordered$order]
head(data.frame(
  gene = tree_gene_order,
  cluster = cluster_id[tree_gene_order]
))



# - - - annotate genes to their cluster - - - - - - - - -
annotation_row <- data.frame(
  cluster = factor(
    cluster_id[rownames(x)],
    levels = cluster_order
  ),
  row.names = rownames(x)
)


# - - - Set heatmap colour limits - - - - - - - - - - - - -
lims <- quantile(
  as.vector(x),
  probs = c(0.02, 0.98),
  na.rm = TRUE
)

lim <- max(abs(lims))
if (!is.finite(lim) || lim == 0) lim <- 1



# - - - Plot and save the heatmap - - - - - - - - - - - - -
hclust_heatmap <- pheatmap::pheatmap(
  x,
  cluster_rows = hc_ordered,  # show the reordered dendrogram
  cluster_cols = FALSE,
  annotation_row = annotation_row,
  show_rownames = FALSE,
  scale = "none",
  color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  breaks = seq(-lim, lim, length.out = 101),
  main = paste0(paste(treatment_id, "vs", reference_id, "at", temperature_id), "; k = ", optimal_k),
  filename = file.path(
    heatmap_dir,
    paste0("hclust_", gsub("[^A-Za-z0-9_-]+", "_", contrast_name), "_k", optimal_k, ".png")
  )
)


# - - - Create a data frame with gene names and their assigned clusters for further analyses - - - - -
cluster_assignments <- data.frame(
  gene = names(gene_clusters),
  cluster = unname(gene_clusters)
)
assignment_file <- str_glue("../Data/Heatmaps/gene_cluster_assignments_{contrast_name}_k{optimal_k}.rds")
saveRDS(cluster_assignments, file = assignment_file)
