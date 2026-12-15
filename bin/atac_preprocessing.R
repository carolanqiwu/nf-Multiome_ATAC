#!/usr/bin/env Rscript

suppressMessages({
    library(ArchR)
    library(parallel)
    library(anndata)
    library(Rphenograph)
    library(optparse)
})

set.seed(1)

# Configure
addArchRThreads(threads = 12)
addArchRGenome('hg38')

# After doublet scoring, ArchR's parallel workers could not reopen the Arrow file
# ("H5Fopen: Unable to open file"). Only this job uses the file, so turn HDF5 locking off.
rhdf5::h5disableFileLocking()

get_overlaps <- function(peaks, motif_matches, tf) {
    # Input:
    #   peaks: GRanges object containing peak regions
    #   motif_matches: GRanges object containing motif match regions
    #   tf: character, name of the transcription factor

    # Assign input GRanges objects to variables
    gr1 <- motif_matches
    gr2 <- peaks

    # Find overlaps between peaks and motif matches
    hits <- findOverlaps(gr2, gr1, ignore.strand = TRUE)

    # Get indices of overlapping regions
    idx <- queryHits(hits)  # Indices of overlapping peaks
    idx2 <- subjectHits(hits)  # Indices of overlapping motif matches

    # Create a DataFrame with overlap information
    values <- unique(DataFrame(
        tf = tf,
        chr = seqnames(gr2)[idx],
        start = start(gr2)[idx],
        end = end(gr2)[idx],
        motifscore = gr1$score[idx2]
    ))

    # Convert DataFrame to data.frame
    values <- as.data.frame(values)

    return(values)
}

# Parse command line arguments
option_list <- list(
    make_option(c("-f", "--input_fragment"), type="character", default=NULL,
                help="Path to input fragment file", metavar="FILE"),
    make_option(c("-a", "--input_h5ad"), type="character", default=NULL,
                help="Path to input h5ad file", metavar="FILE"),
    make_option(c("-s", "--sample_name"), type="character", default=NULL,
                help="Sample name", metavar="STRING"),
    make_option(c("-o", "--output_dir"), type="character", default=".",
                help="Output directory", metavar="PATH"),
    make_option(c("-m", "--pathToMacs"), type="character", default=NULL,
                help="Path to Macs", metavar="PATH"),
    make_option("--min_tss", type="double", default=9,
                help="Minimum TSS enrichment [default %default]"),
    make_option("--min_frags", type="double", default=NULL,
                help="Minimum fragments [default 2000; 5000 for RU581_LN]"),
    make_option("--max_nucleosome_signal", type="double", default=Inf,
                help="Keep cells with nDiFrags / nMonoFrags below this (Signac definition) [default no filter]"),
    make_option("--remove_doublets", type="logical", default=FALSE,
                help="Run addDoubletScores and filterDoublets [default %default]"),
    make_option("--intersect_rna", type="logical", default=TRUE,
                help="Keep only cells present in the RNA h5ad [default %default]"),
    make_option("--cellranger_atac_h5ad", type="character", default=NULL,
                help="ATAC h5ad of Cell Ranger cells, used only to annotate the QC table", metavar="FILE")
)

opt_parser <- OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

# Validate required arguments
if (is.null(opt$input_fragment) || is.null(opt$input_h5ad) || is.null(opt$sample_name)) {
    print_help(opt_parser)
    stop("All arguments are required.", call.=FALSE)
}

# Set filtering parameters
filterTSS <- opt$min_tss
filterFrags <- if (!is.null(opt$min_frags)) opt$min_frags else ifelse(grepl('RU581_LN', opt$sample_name), 5000, 2000)

# Create Arrow files
print("Creating Arrow files...")
ArrowFiles <- createArrowFiles(
    inputFiles = opt$input_fragment,
    sampleNames = opt$sample_name,
    minTSS = filterTSS,
    minFrags = filterFrags,
    maxFrags = 1e+20,
    addTileMat = TRUE,
    addGeneScoreMat = FALSE,
    excludeChr = c('chrM')
)

# Doublet scores are written to the Arrow file, so this must precede ArchRProject()
if (opt$remove_doublets) {
    print("Adding doublet scores...")
    # ArchR 1.0.1 bug: .addDoubScores does `proj <- res[[1]]`, but addIterativeLSI returns
    # an ArchRProject, which has no [[ ]], so it always fails. Replace that line at run time.
    dbl_fun <- getFromNamespace(".addDoubScores", "ArchR")
    buggy <- which(vapply(as.list(body(dbl_fun)), identical, logical(1), quote(proj <- res[[1]])))
    if (length(buggy) == 1) {
        body(dbl_fun)[[buggy]] <- quote(proj <- if (is(res, "ArchRProject")) res else res[[1]])
        assignInNamespace(".addDoubScores", dbl_fun, ns = "ArchR")
    }
    doublet_dir <- paste0(opt$output_dir, "_doublets")
    dir.create(doublet_dir, showWarnings = FALSE, recursive = TRUE)   # must exist beforehand
    addDoubletScores(input = ArrowFiles, outDir = doublet_dir)
}

# Create ArchR project
print("Creating ArchR project...")
proj_name <- opt$output_dir
raw_dir <- paste0(proj_name, "_raw")
dir.create(proj_name, showWarnings = FALSE, recursive = TRUE)
dir.create(raw_dir, showWarnings = FALSE, recursive = TRUE)
proj <- ArchRProject(
    ArrowFiles = ArrowFiles,
    outputDirectory = raw_dir,
    copyArrows = TRUE
)

# Cell filters. Every cell passing the TSS and fragment cutoffs stays in the QC table.
print("Filtering cells...")
qc <- as.data.frame(getCellColData(proj))
qc$nucleosome_signal <- qc$nDiFrags / qc$nMonoFrags
qc$pass_nucleosome <- qc$nucleosome_signal < opt$max_nucleosome_signal
cells <- rownames(qc)[which(qc$pass_nucleosome)]
if (opt$remove_doublets) {
    cells <- getCellNames(filterDoublets(proj[cells, ]))
}
qc$pass_doublet <- ifelse(qc$pass_nucleosome, rownames(qc) %in% cells, NA)
if (opt$intersect_rna) {
    rna_cells <- paste0(opt$sample_name, "#", rownames(read_h5ad(opt$input_h5ad)))
    cells <- intersect(rna_cells, cells)
}
qc$pass_atac <- rownames(qc) %in% cells
if (!is.null(opt$cellranger_atac_h5ad)) {
    cr_cells <- paste0(opt$sample_name, "#", rownames(read_h5ad(opt$cellranger_atac_h5ad, backed = "r")))
    qc$cellranger_cell <- rownames(qc) %in% cr_cells
}
proj <- subsetArchRProject(proj, cells, proj_name, force=TRUE)

# Written after subsetting, which recreates the project directory
write.csv(cbind(cell = rownames(qc), qc), file.path(proj_name, "cell_qc.csv"), quote=FALSE, row.names=FALSE)
filter_summary <- data.frame(
    sample = opt$sample_name,
    min_tss = filterTSS,
    min_frags = filterFrags,
    pass_tss_frags = nrow(qc),
    pass_nucleosome = sum(qc$pass_nucleosome, na.rm = TRUE),
    pass_doublet = sum(qc$pass_doublet, na.rm = TRUE),
    pass_atac = sum(qc$pass_atac),
    pass_atac_frags_2000 = sum(qc$pass_atac & qc$nFrags >= 2000),
    pass_atac_frags_3000 = sum(qc$pass_atac & qc$nFrags >= 3000),
    pass_atac_not_cellranger_cell = if ("cellranger_cell" %in% names(qc)) sum(qc$pass_atac & !qc$cellranger_cell) else NA
)
write.csv(filter_summary, file.path(proj_name, "filter_summary.csv"), quote=FALSE, row.names=FALSE)
print(t(filter_summary))

# Perform dimensionality reduction and clustering
print("Performing dimensionality reduction and clustering...")
proj <- addIterativeLSI(ArchRProj = proj, useMatrix = "TileMatrix",
    name = "IterativeLSI", scaleDims=FALSE, force=TRUE, varFeatures=25000)
var_features <- proj@reducedDims[['IterativeLSI']]$LSIFeatures

# Add gene score matrices
print("Adding gene score matrices...")
chrs <- getChromSizes(proj)
var_features_gr <- GRanges(var_features$seqnames, IRanges(var_features$start, var_features$start + 500))
blacklist <- setdiff(chrs, var_features_gr)
proj <- addGeneScoreMatrix(proj, matrixName='GeneScoreMatrix', force=TRUE, blacklist=blacklist)
proj <- addGeneScoreMatrix(proj, matrixName='GeneScoreMatrixFull', force=TRUE)

# Perform clustering and peak calling
print("Performing clustering and peak calling...")
lsi <- getReducedDims(proj, reducedDims = 'IterativeLSI')
res_phenograph <- Rphenograph(lsi, k=15)
clusters_phenograph <- membership(res_phenograph[[2]])
proj$Clusters <- paste0('C', as.character(clusters_phenograph))
proj <- addGroupCoverages(proj, groupBy='Clusters', maxFragmentLength=147)
proj <- addReproduciblePeakSet(proj, groupBy='Clusters', pathToMacs2=opt$pathToMacs)
proj <- addPeakMatrix(proj, maxFragmentLength=147, ceiling=10^9)

# Add motif annotations
print("Adding motif annotations...")
proj <- addMotifAnnotations(ArchRProj = proj, motifSet = "cisbp", name = "Motif", force = TRUE)
peaks <- getPeakSet(proj)
motif_matches <- readRDS(proj@peakAnnotation[['Motif']]$Positions)
df <- data.frame(matrix(ncol = 5, nrow = 0))
for (tf in names(motif_matches)) {
    if (length(motif_matches[[tf]]) > 0) {
        df <- rbind(df, get_overlaps(peaks, motif_matches[[tf]], tf))
    }
}
df$tf_name <- sapply(df$tf, function(x) strsplit(x, '_')[[1]][1])
df$peak_name <- paste0(df$chr, ':', df$start, '-', df$end)
df <- df %>%
    dplyr::arrange(desc(motifscore)) %>%
    dplyr::distinct(tf, peak_name, .keep_all = TRUE)
motif_dir <- dirname(proj@peakAnnotation[['Motif']]$Positions)
ofile <- file.path(proj_name, 'PeaksOverlapMotifs.csv')
write.table(df, ofile, row.names=FALSE, quote=FALSE, sep='\t')

# Extract peak counts
print("Extracting peak counts...")
peak_counts_dir <- file.path(proj_name, "peak_counts")
dir.create(peak_counts_dir)
peak.counts <- getMatrixFromProject(proj, 'PeakMatrix')
chr_order <- sort(seqlevels(peaks))
reordered_features <- lapply(chr_order, function(chr) peaks[seqnames(peaks) == chr])
reordered_features <- Reduce("c", reordered_features)
names(reordered_features) <- sprintf("Peak%d", seq_along(reordered_features))
counts <- assays(peak.counts)[['PeakMatrix']]
# peaks.csv and the rows of counts.mtx must be in the same order
peak_id <- function(gr) paste0(seqnames(gr), ":", start(gr), "-", end(gr))
row_order <- match(peak_id(reordered_features), peak_id(rowRanges(peak.counts)))
stopifnot(length(row_order) == nrow(counts), !anyNA(row_order), !anyDuplicated(row_order))
print(paste("Peak matrix already in peaks.csv order:", identical(row_order, seq_len(nrow(counts)))))
counts <- counts[row_order, ]
writeMM(counts, file.path(peak_counts_dir, "counts.mtx"))
write.csv(colnames(peak.counts), file.path(peak_counts_dir, "cells.csv"), quote=FALSE, row.names=FALSE)
write.csv(as.data.frame(reordered_features), file.path(peak_counts_dir, "peaks.csv"), quote=FALSE, row.names=FALSE)

# Save ArchR project
print("Saving ArchR project...")
proj <- saveArchRProject(ArchRProj = proj)
