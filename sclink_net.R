#!/usr/bin/env Rscript

# Example run code
#      Rscript /hpc/home/ql165/projects/gene_network/sclink_net.R \
#       --input     /hpc/home/ql165/projects/gene_network/SEAcells/SEACell_soft_ad_cf.h5ad \
#       --rd_genes  /hpc/home/ql165/projects/gene_network/dataset/cystic_fibrosis/cystic_fibrosis_ensg.csv \
#       --disease   CysticFibrosis \
#       --output    /hpc/home/ql165/projects/gene_network/SEAcells/result/cf/net/topn/500 \
#       --cores     16 \
#       --topn      500

suppressPackageStartupMessages({
  library(optparse)
  library(anndata)
  library(Matrix)
  library(scLink)
  library(igraph)
})

stamp <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                           "│", ..., "\n")

# ---------- CLI --------------------------------------------------------
opt <- parse_args(OptionParser(option_list = list(
  make_option(c("-i","--input"),     type="character", help=".h5ad file"),
  make_option(c("-r","--rd_genes"),  type="character", help="RD gene list"),
  make_option(c("-d","--disease"),   type="character", help="disease tag"),
  make_option(c("-o","--output"),    type="character", help="output dir"),
  make_option(c("-c","--cores"),     type="integer",  default=4),
  make_option(c("-n","--topn"),      type="integer",  default=2000)
)))
need <- c(opt$input,opt$rd_genes,opt$disease,opt$output)
if (any(is.null(need)|need==""))
  stop("Missing required: --input --rd_genes --disease --output")
dir.create(opt$output,recursive=TRUE,showWarnings=FALSE)
dtag <- gsub("[^A-Za-z0-9]+","_", opt$disease)
date <- format(Sys.Date(),"%Y%m%d")

# ---------- 1. load data ----------------------------------------------
stamp("Loading .h5ad")
ad  <- read_h5ad(opt$input)
mat <- if (inherits(ad$X,"dgRMatrix")) Matrix::as.matrix(ad$X) else ad$X
colnames(mat) <- sub("\\..*$","",colnames(mat))
stamp("Matrix:",nrow(mat),"cells ×",ncol(mat),"genes")

# ---------- 2. RD list -------------------------------------------------
rd_df <- tryCatch(read.csv(opt$rd_genes,stringsAsFactors=FALSE),
                  error=function(e) read.table(opt$rd_genes,header=FALSE,
                                               stringsAsFactors=FALSE,
                                               col.names="Gene"))
rd_ids <- trimws(sub("^\\d+\\s+","",
              if("Gene"%in%names(rd_df)) rd_df$Gene else rd_df[[1]]))
rd_ids <- rd_ids[rd_ids%in%colnames(mat)]
stamp(length(rd_ids),"RD genes present")

# ---------- 3. sclink_norm --------------------------------------------
filter_mean <- function(m,k) names(sort(colMeans(m),decr=TRUE))[seq_len(min(k,ncol(m)))]
sclink_norm_keep <- function(m,keep,topn){
  lib <- rowSums(m); lib[lib==0] <- 1
  m <- sweep(m,1,1e6/lib,"*"); m <- log10(m+1)
  genes <- union(filter_mean(m,topn),keep)
  m <- m[,intersect(genes,colnames(m)),drop=FALSE]
  bad <- is.na(m)|is.infinite(m); if(any(bad)) m[bad]<-0
  m <- m[,apply(m,2,sd)>0,drop=FALSE]
  m
}
stamp("Normalising …")
norm <- sclink_norm_keep(mat, rd_ids, opt$topn)
stamp("Norm matrix:",nrow(norm),"cells ×",ncol(norm),"genes")

# ---------- 4. scLink over dthre --------------------------------------
dthre_vals <- c(0.9, 0.8, 0.7, 0.6)
lda_grid   <- seq(1,0.1,by=-0.05)
results <- list()
for(dt in dthre_vals){
  stamp("scLink_net dthre",dt)
  results[[as.character(dt)]] <- sclink_net(norm, ncores=opt$cores,
                                            lda=lda_grid, dthre=dt)
}

# ---------- 5. post‑scLink stats --------------------------------------
post_stats <- lapply(results,function(net){
  bic <- sapply(net$summary,`[[`,"bic")
  idx <- if(all(is.infinite(bic))) 1 else which.min(bic)
  adj <- net$summary[[idx]]$adj
  list(genes_after = ncol(adj),
       rd_after    = sum(rd_ids%in%colnames(adj)),
       edges_after = net$summary[[idx]]$nedge)
})

# ---------- 6. summary file -------------------------------------------
sumfile <- file.path(opt$output,sprintf("summary_%s.txt",dtag))
sink(sumfile)
cat("===== Disease:",opt$disease,"| Date:",date,"=====\n\n")

global_tbl <- data.frame(
  Metric=c("# input RD genes",
           "genes into sclink_norm",
           "RD genes into sclink_norm",
           "genes into sclink_net",
           "RD genes into sclink_net"),
  Count=c(length(rd_ids),
          ncol(mat),
          length(rd_ids),
          ncol(norm),
          sum(rd_ids%in%colnames(norm))))
print(global_tbl,row.names=FALSE);cat("\n")

edge_tbl <- data.frame(
  dthre           = names(post_stats),
  genes_after_net = sapply(post_stats,`[[`,"genes_after"),
  rd_after_net    = sapply(post_stats,`[[`,"rd_after"),
  edges_after_net = sapply(post_stats,`[[`,"edges_after"))
cat("----- Post‑scLink best‑λ summary per dthre -----\n")
print(edge_tbl,row.names=FALSE);cat("\n")

for(dt in names(results)){
  cat("---- dthre",dt,"----\n")
  net <- results[[dt]]
  tbl <- data.frame(
    lambda = sapply(net$summary,`[[`,"lambda"),
    nedge  = sapply(net$summary,`[[`,"nedge"),
    bic    = sapply(net$summary,`[[`,"bic"))
  print(tbl,row.names=FALSE)
  best <- if(all(is.infinite(tbl$bic))) 1 else which.min(tbl$bic)
  cat(sprintf("   -> Best λ = %.2f  (BIC = %.0f)\n\n",
              tbl$lambda[best], tbl$bic[best]))
}
sink(); stamp("Summary →",sumfile)

# ---------- 7. export edge lists --------------------
for (dt in names(results)) {

  net  <- results[[dt]]
  bic  <- sapply(net$summary, `[[`, "bic")
  idx  <- if (all(is.infinite(bic))) 1 else which.min(bic)  # fallback
  adj  <- net$summary[[idx]]$adj
  Sigma<- net$summary[[idx]]$Sigma
  lam  <- net$summary[[idx]]$lambda

  g <- graph_from_adjacency_matrix(adj, mode = "max", diag = FALSE)

  ## edge list with weights
  edges <- as_data_frame(g, "edges")
  edges$weight <- mapply(function(a, b) abs(Sigma[a, b]),
                         edges$from, edges$to)

  csv <- file.path(opt$output,
           sprintf("edges_%s_dthre%s_bestLambda%.2f_raw.csv",
                   dtag, dt, lam))
  write.csv(edges, csv, row.names = FALSE)
  stamp("Wrote", csv, "(raw, no degree filter)")
}


stamp("Finished ✔")
