#!/usr/bin/env Rscript

# Example run code
#      Rscript /hpc/home/ql165/projects/gene_network/sclink_cor.R \
#       --input     /hpc/home/ql165/projects/gene_network/SEAcells/SEACell_soft_ad_cf.h5ad \
#       --rd_genes  /hpc/home/ql165/projects/gene_network/dataset/cystic_fibrosis/cystic_fibrosis_ensg.csv \
#       --disease   CysticFibrosis \
#       --output    /hpc/home/ql165/projects/gene_network/SEAcells/result/cf/cor/topn/500\
#       --cores     16 \
#       --topn      500

suppressPackageStartupMessages({
  library(optparse)
  library(anndata)
  library(Matrix)
  library(scLink)
})

stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                           "│", ..., "\n")

# ---------- CLI --------------------------------------------------------
opt <- parse_args(OptionParser(option_list = list(
  make_option(c("-i","--input"),    type="character", help=".h5ad file"),
  make_option(c("-r","--rd_genes"),  type="character", help="RD gene list"),
  make_option(c("-d","--disease"),   type="character", help="disease tag"),
  make_option(c("-o","--output"),    type="character", help="output dir"),
  make_option(c("-c","--cores"),     type="integer",   default=4),
  make_option(c("-n","--topn"),      type="integer",   default=2000)
)))
need <- c(opt$input, opt$rd_genes, opt$disease, opt$output)

if (is.null(need) | any(need == "")) {
  stop("Missing required: --input --rd_genes --disease --output")
}
dir.create(opt$output, recursive=TRUE, showWarnings=FALSE)
dtag <- gsub("[^A-Za-z0-9]+", "_", opt$disease)

# ---------- 1. load data ----------------------------------------------
stamp("Loading .h5ad")
ad  <- read_h5ad(opt$input)
mat <- if (inherits(ad$X, "dgRMatrix")) Matrix::as.matrix(ad$X) else ad$X
colnames(mat) <- sub("\\..*$", "", colnames(mat))
stamp("Matrix:", nrow(mat), "cells ×", ncol(mat), "genes")

# ---------- 2. RD list -------------------------------------------------
rd_df <- tryCatch(read.csv(opt$rd_genes, stringsAsFactors=FALSE),
                  error=function(e) read.table(opt$rd_genes, header=FALSE,
                                               stringsAsFactors=FALSE,
                                               col.names="Gene"))
rd_ids <- trimws(sub("^\\d+\\s+", "",
                     if ("Gene" %in% names(rd_df)) rd_df$Gene else rd_df[[1]]))
rd_ids <- rd_ids[rd_ids %in% colnames(mat)]
stamp(length(rd_ids), "RD genes present")

# ---------- 3. sclink_norm --------------------------------------------
filter_mean <- function(m, k) names(sort(colMeans(m), decr=TRUE))[seq_len(min(k, ncol(m)))]
sclink_norm_keep <- function(m, keep, topn) {
  lib <- rowSums(m); lib[lib == 0] <- 1
  m <- sweep(m, 1, 1e6 / lib, "*"); m <- log10(m + 1)
  genes <- union(filter_mean(m, topn), keep)
  m <- m[, intersect(genes, colnames(m)), drop=FALSE]
  bad <- is.na(m) | is.infinite(m); if (any(bad)) m[bad] <- 0
  m <- m[, apply(m, 2, sd) > 0, drop=FALSE]
  m
}
stamp("Normalising …")
norm <- sclink_norm_keep(mat, rd_ids, opt$topn)
stamp("Norm matrix:", nrow(norm), "cells ×", ncol(norm), "genes")

# ---------- 4. Calculate Correlation Matrices over dthre values -------
dthre_vals <- c(0.6, 0.7, 0.8, 0.9)
cor_results <- list()

for (dt in dthre_vals) {
  stamp("Running sclink_cor with dthre =", dt)
  cor_matrix <- sclink_cor(expr = norm, ncores = opt$cores, dthre = dt)
  cor_results[[as.character(dt)]] <- cor_matrix
}

stamp("Correlation calculations finished.")

# ---------- 5. Convert to Edge List and Export -----------------------
output_files <- c()
for (dt_char in names(cor_results)) {
  
  # Get the matrix for the current dthre value
  cor_matrix <- cor_results[[dt_char]]
  
  # Use the upper triangle to create a non-redundant edge list
  upper_tri_indices <- which(upper.tri(cor_matrix, diag = FALSE), arr.ind = TRUE)
  
  edge_list <- data.frame(
    Gene1 = rownames(cor_matrix)[upper_tri_indices[, 1]],
    Gene2 = colnames(cor_matrix)[upper_tri_indices[, 2]],
    Weight = cor_matrix[upper_tri_indices]
  )
  
  # Filter out any edges that were set to 0 by sclink_cor
  edge_list <- edge_list[edge_list$Weight != 0, ]
  
  # Define the output CSV filename
  csv_filename <- file.path(opt$output,
                            sprintf("correlation_edgelist_%s_dthre%s_raw.csv",
                                    dtag, dt_char))
  
  # Save the edge list to the CSV file
  write.csv(edge_list, csv_filename, row.names = FALSE)
  
  # Record the filename for the summary
  output_files <- c(output_files, csv_filename)
}

# ---------- 6. Final Summary -----------------------------------------
cat("\n===== scLink Correlation Edge List Summary =====\n")
cat("Disease Tag:", opt$disease, "\n")
cat("Normalized Matrix Dimensions:", nrow(norm), "cells ×", ncol(norm), "genes\n")
cat("\nOutput files created:\n")
for (file in output_files) {
  cat("-", file, "\n")
}
cat("==============================================\n")

stamp("Finished ✔")