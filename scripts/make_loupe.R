#!/usr/bin/env Rscript
# Combined Loupe Browser file (.cloupe) for all samples, with the pipeline's own results:
# integrated UMAP, Leiden clusters, cell types (+ subclusters), sample and metadata columns.
# Counts are the raw UMI counts from each sample's Cell Ranger filtered matrix, for the cells
# that passed cell QC (those in cells_annotated.csv.gz). Uses 10x loupeR (needs its EULA accepted:
# the pipeline sets AUTO_ACCEPT_EULA=yes).
#
# Usage:
#   make_loupe.R --cells cells_annotated.csv.gz --metadata metadata.csv --meta_cols "Condition 1,Sample sex" \
#                --out_dir sc_loupe --out_name integrated --h5 <sample>/outs/filtered_feature_bc_matrix.h5 ...
# The sample name of each h5 is its <sample> folder (two levels up), as in the rest of the pipeline.

suppressPackageStartupMessages({
    library(Matrix)
    library(hdf5r)
    library(loupeR)
})

# ---- arguments ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opt <- list(meta_cols = "", out_name = "integrated")
h5_files <- character()
i <- 1
while (i <= length(args)) {
    key <- sub("^--", "", args[i])
    if (key == "h5") {
        j <- i + 1
        while (j <= length(args) && !startsWith(args[j], "--")) { h5_files <- c(h5_files, args[j]); j <- j + 1 }
        i <- j
    } else {
        opt[[key]] <- if (i + 1 <= length(args)) args[i + 1] else ""
        i <- i + 2
    }
}
for (k in c("cells", "metadata", "out_dir")) if (is.null(opt[[k]])) stop("missing --", k)
if (length(h5_files) == 0) stop("missing --h5")

# ---- cells kept by the pipeline -------------------------------------------------------------
cells <- read.csv(gzfile(opt$cells), check.names = FALSE, stringsAsFactors = FALSE,
                  colClasses = c(cell = "character", sample = "character"))
cat(sprintf("[INFO] %d annotated cells in %d samples\n", nrow(cells), length(unique(cells$sample))))

# ---- counts: one Cell Ranger matrix per sample, subset to the kept cells --------------------
read_h5 <- function(path) {
    f <- H5File$new(path, mode = "r")
    on.exit(f$close_all())
    m <- f[["matrix"]]
    shape <- m[["shape"]]$read()
    mat <- sparseMatrix(i = m[["indices"]]$read() + 1, p = m[["indptr"]]$read(),
                        x = as.numeric(m[["data"]]$read()), dims = shape)
    feats <- data.frame(id = m[["features/id"]]$read(), name = m[["features/name"]]$read(),
                        type = m[["features/feature_type"]]$read(), stringsAsFactors = FALSE)
    colnames(mat) <- m[["barcodes"]]$read()
    keep <- feats$type == "Gene Expression"
    list(mat = mat[keep, , drop = FALSE], feats = feats[keep, ])
}

mats <- list()
feats <- NULL
for (h5 in h5_files) {
    sample <- basename(dirname(dirname(h5)))
    want <- cells$cell[cells$sample == sample]
    if (length(want) == 0) { cat(sprintf("[INFO] %s: no cells kept, skipped\n", sample)); next }
    x <- read_h5(h5)
    if (is.null(feats)) feats <- x$feats
    else if (!identical(feats$id, x$feats$id)) stop("features differ between samples (", sample, "): same reference needed")
    colnames(x$mat) <- paste0(sample, "_", colnames(x$mat))       # same cell IDs as the pipeline
    missing <- setdiff(want, colnames(x$mat))
    if (length(missing)) stop(sprintf("%s: %d annotated cells not in %s", sample, length(missing), h5))
    mats[[sample]] <- x$mat[, want, drop = FALSE]
    cat(sprintf("[INFO] %s: %d cells\n", sample, length(want)))
    rm(x); invisible(gc())
}
count_mat <- do.call(cbind, mats)
rm(mats); invisible(gc())
rownames(count_mat) <- feats$name
cells <- cells[match(colnames(count_mat), cells$cell), ]
cat(sprintf("[INFO] count matrix: %d genes x %d cells, %.0f M non-zero\n",
            nrow(count_mat), ncol(count_mat), length(count_mat@x) / 1e6))

# ---- groupings shown in Loupe ---------------------------------------------------------------
as_groups <- function(v, missing = "NA") {
    v <- as.character(v)
    v[is.na(v) | trimws(v) == ""] <- missing
    factor(v, levels = unique(v[order(suppressWarnings(as.numeric(v)), v)]))
}
clusters <- list()
clusters[["Cell type"]] <- as_groups(cells$cell_type, "Unassigned")
leiden_cols <- grep("^leiden", names(cells), value = TRUE)
for (lc in leiden_cols) clusters[[sub("^leiden_", "Leiden ", lc)]] <- as_groups(cells[[lc]])
if ("subcluster" %in% names(cells) && any(nzchar(cells$subcluster) & !is.na(cells$subcluster))) {
    subc <- ifelse(is.na(cells$subcluster) | cells$subcluster == "", cells$cell_type, cells$subcluster)
    clusters[["Subcluster"]] <- as_groups(subc, "Unassigned")
}
clusters[["Sample"]] <- as_groups(cells$sample)

# metadata columns, joined on the sample (Barcode column of metadata.csv)
meta_cols <- trimws(strsplit(opt$meta_cols, ",")[[1]])
meta_cols <- meta_cols[nzchar(meta_cols)]
if (length(meta_cols)) {
    meta <- read.csv(opt$metadata, check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character")
    names(meta) <- trimws(names(meta))
    bc <- names(meta)[tolower(names(meta)) == "barcode"]
    if (!length(bc)) stop("metadata has no Barcode column")
    meta[[bc[1]]] <- trimws(meta[[bc[1]]])
    idx <- match(cells$sample, meta[[bc[1]]])
    for (mc in meta_cols) {
        col <- names(meta)[tolower(names(meta)) == tolower(mc)]
        if (!length(col)) { cat(sprintf("[WARN] metadata column '%s' not found, skipped\n", mc)); next }
        clusters[[col[1]]] <- as_groups(meta[[col[1]]][idx])
    }
}
for (n in names(clusters)) cat(sprintf("[INFO] grouping '%s': %d groups\n", n, nlevels(clusters[[n]])))

# ---- projection: the pipeline's integrated UMAP --------------------------------------------
umap <- as.matrix(cells[, c("UMAP1", "UMAP2")])
rownames(umap) <- cells$cell
projections <- list(UMAP = umap)

# ---- write -------------------------------------------------------------------------------
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
create_loupe(count_mat, clusters = clusters, projections = projections,
             output_dir = opt$out_dir, output_name = opt$out_name,
             feature_ids = feats$id, force = TRUE)
out <- file.path(opt$out_dir, paste0(opt$out_name, ".cloupe"))
if (!file.exists(out)) stop("loupeR did not write ", out)
cat(sprintf("[INFO] wrote %s (%.1f MB)\n", out, file.size(out) / 1e6))
