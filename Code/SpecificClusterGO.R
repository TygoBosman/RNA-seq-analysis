library(DESeq2)
library(pheatmap)
library(stringr)
library(NbClust)
library(mclust)
library(dendextend)
library(ggplot2)

source("./group_analysis.R")

# - - - Load the contrasts - - - - - - - - - - - - - - - -
contrasts <- readRDS(str_glue("../Data/PDAMP/contrasts_against_mock.rds"))
dds       <- readRDS(str_glue("../Data/PDAMP/dds_object.rds"))

plot_dir <- str_glue("../Data/GO enrichment") # change this to your own directory for saving the plots


# - - - Load the cluster assignment files for each treatment/temp - - - - - - - -
# # 21C
ca_flg22_21 <- readRDS(str_glue("../Data/Heatmaps/flg22/gene_cluster_assignments_flg22 vs mock at T21_k8.rds"))
ca_nlp24_21 <- readRDS(str_glue("../Data/Heatmaps/nlp24/gene_cluster_assignments_nlp24 vs mock at T21_k7.rds"))
ca_Pep1_21 <- readRDS(str_glue("../Data/Heatmaps/Pep1/gene_cluster_assignments_Pep1 vs mock at T21_k6.rds"))
ca_SCOOP10_21 <- readRDS(str_glue("../Data/Heatmaps/SCOOP10/gene_cluster_assignments_SCOOP10 vs mock at T21_k4.rds"))

# # 28C
ca_flg22_28 <- readRDS(str_glue("../Data/Heatmaps/flg22/gene_cluster_assignments_flg22 vs mock at T28_k5.rds"))
ca_nlp24_28 <- readRDS(str_glue("../Data/Heatmaps/nlp24/gene_cluster_assignments_nlp24 vs mock at T28_k6.rds"))
ca_Pep1_28 <- readRDS(str_glue("../Data/Heatmaps/Pep1/gene_cluster_assignments_Pep1 vs mock at T28_k14.rds"))
ca_SCOOP10_28 <- readRDS(str_glue("../Data/Heatmaps/SCOOP10/gene_cluster_assignments_SCOOP10 vs mock at T28_k5.rds"))





# - - - Define the target cluster and time/temp for analysis - - - - - - - - - -
selected_treatment <- "flg22"
selected_temperature <- "21C"
selected_times <- c("0.5h", "2h", "6h", "24h")

target_cluster <- 4L

# Choose either:
# "combined"    = combine genes across the selected times
# "independent" = run one GO analysis per timepoint
time_mode <- "combined"





# - - - Ensures the file is read correctly - - - - - - - - - - - - - - - - - - -
selected_keys <- paste(
  selected_treatment,
  selected_temperature,
  selected_times,
  sep = "_"
)

# - - - Extracts the genes in the specified cluster - - - - - - - -
cluster_assignments <- ca_flg22_21

genes_in_cluster <- cluster_assignments$gene[
  cluster_assignments$cluster == target_cluster
]

cat("Genes in selected cluster:", length(genes_in_cluster), "\n")


# - - - Uses all genes across the timepoints combined for the GO analysis - - - - - - - -
if (time_mode == "combined") {

  selected_deg_sets <- list(
    up = unique(unlist(
      lapply(selected_keys, function(key) {
        deg_obj$sets[[key]]$up
      }),
      use.names = FALSE
    )),
    down = unique(unlist(
      lapply(selected_keys, function(key) {
        deg_obj$sets[[key]]$down
      }),
      use.names = FALSE
    ))
  )

  # Restrict the DEG sets to genes in the selected cluster
  cluster_deg_sets <- lapply(selected_deg_sets, function(genes) {
    intersect(genes, genes_in_cluster)
  })

  print(lengths(cluster_deg_sets))

  go_results <- list()

  for (direction in c("up", "down")) {

    genes <- cluster_deg_sets[[direction]]

    if (length(genes) == 0) {
      message(
        "Skipping combined ", direction,
        ": no genes in cluster ", target_cluster
      )
      next
    }

    go <- run_arabidopsis_go(
      gene_list = genes,
      ont = "BP"
    )

    go_results[[direction]] <- go

    safe_name <- paste(
      selected_treatment,
      selected_temperature,
      "combined",
      direction,
      sep = "_"
    )


    if (!is.null(go$plot)) {
      ggsave(
        filename = file.path(
          plot_dir,
          paste0(
            "cluster", target_cluster, "_",
            safe_name, "_BP.png"
          )
        ),
        plot = go$plot,
        width = 9,
        height = 6,
        dpi = 300
      )
    }
  }

  saveRDS(
    go_results,
    file.path(
      plot_dir,
      paste0(
        "cluster", target_cluster, "_",
        selected_treatment, "_",
        selected_temperature, "_combined_GO_results.rds"
      )
    )
  )
}


# - - - Uses each timepoint independently for the GO analysis - - - - - - - -
if (time_mode == "independent") {

  go_results <- list()

  for (key in selected_keys) {

    direction_sets <- deg_obj$sets[[key]]
    go_results[[key]] <- list(up = NULL, down = NULL)

    for (direction in c("up", "down")) {

      genes <- intersect(
        direction_sets[[direction]],
        genes_in_cluster
      )

      cat(
        key, "/", direction,
        ": ", length(genes), " genes\n",
        sep = ""
      )

      if (length(genes) == 0) {
        message("Skipping ", key, " / ", direction)
        next
      }

      go <- run_arabidopsis_go(
        gene_list = genes,
        ont = "BP"
      )

      go_results[[key]][[direction]] <- go

      safe_key <- gsub(
        "[^A-Za-z0-9_-]+",
        "_",
        key
      )

      file_stub <- paste0(
        "cluster", target_cluster, "_",
        safe_key, "_", direction, "_BP"
      )


      if (!is.null(go$plot)) {
        ggsave(
          filename = file.path(
            plot_dir,
            paste0(file_stub, ".png")
          ),
          plot = go$plot,
          width = 9,
          height = 6,
          dpi = 300
        )
      }
    }
  }

  saveRDS(
    go_results,
    file.path(
      plot_dir,
      paste0(
        "cluster", target_cluster, "_",
        selected_treatment, "_",
        selected_temperature, "_independent_GO_results.rds"
      )
    )
  )
}
