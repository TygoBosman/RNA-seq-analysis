library(DESeq2)
library(stringr)
library(ggplot2)
library(VennDiagram)

# all directories have to be changed to your own directories
dds       <- readRDS(str_glue("../Data/PDAMP/dds_object.rds"))
contrasts <- readRDS(str_glue("../Data/PDAMP/contrasts_against_mock.rds"))

plot_dir <- "../Data/Venn_diagram"

# - - - Select four contrasts - - - - - - - - 
selected_keys <- c(
  "T21__flg22__t0.5",
  "T21__flg22__t2",
  "T21__flg22__t6",
  "T21__flg22__t24"
)

# - - - Later check the specific genes that overlap in the selected contrasts - - - - - - - -
keys_to_compare <- c(
  "T21__flg22__t0.5",
  "T21__flg22__t2",
  "T21__flg22__t6",
  "T21__flg22__t24"
) # Choose the keys whose overlap you want


# - - - Make a safe filename label for the group of contrasts
reference_id <- contrasts$ref_label
temperature_id <- "T21"
treatment_id <- "flg22"


contrast_name <- paste(
  temperature_id,
  treatment_id,
  "vs",
  reference_id,
  sep = "_"
)
safe_name <- gsub("[^A-Za-z0-9_-]", "_", contrast_name)


# - - - Stop early if one of the requested contrasts is missing - - - - - - - -
missing_keys <- setdiff(selected_keys, names(contrasts$results_list))
if (length(missing_keys) > 0) {
  stop("Missing contrast(s): ", paste(missing_keys, collapse = ", "))
}

# - - - Extract the results for the selected contrasts - - - - - - - -
res_by_time <- contrasts$results_list[selected_keys]

time_labels <- paste0(
  sub("^.*__t", "", selected_keys),
  " h"
)
names(res_by_time) <- time_labels


# - - - Shrink the LFC for each contrast - - - - - - - - - -
shrunken_res_by_time <- lapply(res_by_time, function(res) {
  lfcShrink(
    dds,
    res = res,
    type = "ashr", # ashr is used to shrink the coefficients
    quiet = TRUE
  )
})

names(shrunken_res_by_time) <- names(res_by_time)


# - - - Define function for checking the direction of DEGs - - - - - - - -
get_deg_direction <- function(
    res,
    direction = c("up", "down"),
    padj_cutoff = 1e-6,
    lfc_cutoff = 2
) {
  direction <- match.arg(direction)
  df <- as.data.frame(res)

  keep <- !is.na(df$padj) &
    !is.na(df$log2FoldChange) &
    df$padj < padj_cutoff

  if (direction == "up") {
    keep <- keep & df$log2FoldChange >= lfc_cutoff
  } else {
    keep <- keep & df$log2FoldChange <= -lfc_cutoff
  }

  rownames(df)[keep]
}


# - - - Create sets of upregulated and downregulated DEGs for each timepoint - - - - - -
up_sets <- lapply(
  shrunken_res_by_time,
  get_deg_direction,
  direction = "up",
)

down_sets <- lapply(
  shrunken_res_by_time,
  get_deg_direction,
  direction = "down",
)

# Set labels used in the diagram
names(up_sets) <- time_labels
names(down_sets) <- time_labels


# - - - Suppress INFO messages from VennDiagram - - - - - - -
futile.logger::flog.threshold(
  futile.logger::WARN,
  name = "VennDiagramLogger"
)


# - - - Function to create and save a Venn diagram for a given set of genes - - - - - - -
make_venn <- function(gene_sets, direction) {

  direction_title <- if (direction == "up") {
    "Upregulated"
  } else {
    "Downregulated"
  }

  old_level <- futile.logger::flog.threshold()
  futile.logger::flog.threshold(futile.logger::WARN)

  filename <- file.path(
    plot_dir,
    paste0("DEG_Venn_", safe_name, "_", direction, ".png")
  )

  tryCatch(
    VennDiagram::venn.diagram(
      x = gene_sets,
      filename = filename,

      # category.names = selected_keys, # Labels each circle with its selected contrast key, useful for treatment comparisons

      main = paste0(
        direction_title,
        " DEGs: ", treatment_id, " vs ", reference_id,
        " at ", temperature_id, "\n",
        "padj < 1e-6, shrunken |log2FC| >= 2"
      ),
      main.cex = 1.6,
      main.fontface = "bold",
      main.col = "#253247",
      main.fontfamily = "sans",
      main.pos = c(0.5, 0.93),

      fill = c("#228FF5", "#F4360B", "#1CE330", "#BB1CE3"), # colours of circles and their borders 
      col = c("#0B83F4", "#C82C09", "#17BA27", "#9917BA"),
      alpha = 0.4,
      lwd = 2,
      lty = "solid",

      cex = 1.2,
      fontface = "bold",
      fontfamily = "sans",
      label.col = "#253247",

      cat.col = c("#0B83F4", "#C82C09", "#17BA27", "#9917BA"), # colours of the labels (ensure they are the same as the circle borders/circles)
      cat.cex = 1.1,
      cat.fontface = "bold",
      cat.fontfamily = "sans",
      cat.default.pos = "outer",

      margin = 0.12,
      imagetype = "png",
      height = 2400,
      width = 2800,
      resolution = 300
    ),
    finally = futile.logger::flog.threshold(old_level)
  )

  message("Saved: ", filename)
}

# - - - Make your venn diagrams for upregulated and downregulated DEGs - - - - - - -
make_venn(up_sets, "up")
make_venn(down_sets, "down")



# - - - Get the overlapping genes for the selected contrasts (earlier specified) - - - - - - -
# Match list names to the contrast keys, in the same order
names(up_sets) <- selected_keys
names(down_sets) <- selected_keys

# Get genes common to all selected sets
common_up <- Reduce(intersect, up_sets[keys_to_compare])
common_down <- Reduce(intersect, down_sets[keys_to_compare])

# Print the counts and gene IDs
cat("Common upregulated genes:", length(common_up), "\n")
print(common_up)
cat("Common downregulated genes:", length(common_down), "\n")
print(common_down)
