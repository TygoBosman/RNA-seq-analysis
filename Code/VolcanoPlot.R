library(DESeq2)
library("apeglm")
library(EnhancedVolcano)
library(dplyr)

contrasts <- readRDS("../Data/PDAMP/contrasts_against_mock.rds")
outdir <- "./lfcShrink"
shrink_dir <- "./lfcShrink_contrasts"

# - - - Define the cutoffs for significance - - - - - - - -
p_cutoff <- 1e-6
fc_cutoff <- 2


# - - All coefficients - - - - - - - - - - - - - -
contrast_keys <- names(contrasts$results_list)

contrast_keys <- contrast_keys[
  vapply(
    contrast_keys,
    function(key) !is.null(contrasts$results_list[[key]]),
    logical(1)
  )
]

# - - - - Shrink the LFC - - - - - - - - - - - - - - - - - - - - -
lfc_trimmed_results <- setNames(
  vector("list", length(contrast_keys)),
  contrast_keys
)

for (nm in contrast_keys) {
  message("Shrinking contrast: ", nm)

  raw_res <- contrasts$results_list[[nm]]

  lfc_trimmed_results[[nm]] <- lfcShrink(
    dds,
    res = raw_res,
    type = "ashr", # ashr is used to shrink the coefficients
    quiet = TRUE
  )

  safe_name <- gsub("[^A-Za-z0-9_-]", "_", nm)

  saveRDS(
    lfc_trimmed_results[[nm]],
    file.path(shrink_dir, paste0(safe_name, ".rds"))
  )
}

saveRDS(
  lfc_trimmed_results,
  file.path(shrink_dir, "all_shrunken_contrast_results.rds")
)


# - - - - - Plot the things - - - - - - - - - - - - - - - -
volcano_plots <- list() # store in a list so they can also be reused in R

# Make an empty dictionary to append the sig hit under the name of compared treatment 
sig_hit_all <- list()

for (nm in names(lfc_trimmed_results)) {

  message("Creating volcano plot for: ", nm)

  # Extract the current lfcShrink result
  resLFC <- lfc_trimmed_results[[nm]]

  if (is.null(resLFC)) {
    warning("Skipping ", nm, ": result is NULL")
    next
  }
  # Keep genes passing both cutoffs
  sig_hit <- as.data.frame(resLFC)

  sig_hit <- sig_hit[
    !is.na(sig_hit$padj) &
      !is.na(sig_hit$log2FoldChange) &
      sig_hit$padj < p_cutoff &
      abs(sig_hit$log2FoldChange) >= fc_cutoff,
    ,
    drop = FALSE
  ]

  sig_hit_all[[nm]] <- sig_hit

  # Count significant genes
  n_sig <- nrow(sig_hit)

  # Select up to 10 significant genes with the smallest adjusted p-values
  top_genes <- rownames(sig_hit)[
    head(order(sig_hit$padj), min(10, n_sig))
  ]

  # Create the volcano plot
  volcano_plot <- EnhancedVolcano(
    toptable = resLFC,
    x = "log2FoldChange",
    y = "padj",
    xlim = c(-7.5, 7.5),
    lab = rownames(resLFC),
    selectLab = top_genes,
    pCutoff = p_cutoff,
    FCcutoff = fc_cutoff,
    pointSize = 2.0,
    colAlpha = 0.5,
    drawConnectors = TRUE,
    widthConnectors = 0.4,
    title = paste0(
      nm,
      "\n(fold-change cutoff = ", fc_cutoff,
      ", adjusted p-value cutoff = ", p_cutoff, ")"
    )
  ) +
    ggplot2::labs(
      caption = paste(
        "Number of genes with padj <", p_cutoff,
        "and |log2 FC| >=", fc_cutoff, ":", n_sig
      )
    ) +
    ggplot2::theme(
      plot.caption.position = "plot",
      plot.caption = ggplot2::element_text(hjust = 0)
    )

  # Store the plot in the list
  volcano_plots[[nm]] <- volcano_plot

  # Make the coefficient name safe for use as a filename
  safe_name <- gsub("[^A-Za-z0-9_-]", "_", nm)

  # Save the plot
  ggplot2::ggsave(
    filename = file.path(plot_dir, paste0(safe_name, "_volcano.png")),
    plot = volcano_plot,
    width = 8,
    height = 6,
    units = "in",
    dpi = 300
  )
}


# - - print the TAIR gene names - - - - - - - - - - - - - - 
print(sig_hit_all[["treatment_flg22_vs_mock"]]) # for each of the compared coefficients 


# - - Save the significant genes to a CSV file - - - - - - - - 
keep <- vapply(
  sig_hit_all,
  function(x) !is.null(x) && nrow(x) > 0,
  logical(1)
)

nonempty_sig <- sig_hit_all[keep]

if (length(nonempty_sig) == 0) {
  stop("No significant genes to write.")
}

combined_sig <- do.call(rbind, lapply(names(nonempty_sig), function(nm) {
  df <- as.data.frame(nonempty_sig[[nm]])

  data.frame(
    coefficient = nm,
    gene = rownames(df),
    df,
    row.names = NULL,
    check.names = FALSE
  )
}))

write.csv(
  combined_sig,
  file = file.path(plot_dir, "significant_genes_all_coefficients.csv"),
  row.names = FALSE
)
