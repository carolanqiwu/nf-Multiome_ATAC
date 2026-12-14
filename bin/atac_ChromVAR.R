#!/usr/bin/env Rscript

suppressMessages({
    library(ArchR)
    library(stringr)
    library(dplyr)
    library(reticulate)
    library(parallel)
    library(optparse)
})

# Configure
addArchRThreads(threads = 80)
addArchRGenome('hg38')

# Set up command line options
option_list <- list(
    make_option(c("-a", "--atac_dir"), type="character", default=NULL,
                help="Input directory with atac-seq results", metavar="CHARACTER"),
    make_option(c("-i", "--insilicochip_pkl"), type="character", default=NULL,
                help="Pickle file with in silico chip results; omit to skip that peak set", metavar="CHARACTER"),
    make_option(c("-o", "--out_dir"), type="character", default=NULL,
                help="Output directory", metavar="CHARACTER"),
    make_option(c("-p", "--python_path"), type="character",default=NULL,
                help="Path to Python executable", metavar="CHARACTER"),
    make_option("--cisbp", type="logical", default=FALSE,
                help="Also score the CIS-BP motif matches stored in the project [default %default]")
)

# Parse command line arguments
opt_parser <- OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

# Validate required arguments
if (is.null(opt$atac_dir) || is.null(opt$out_dir)) {
    print_help(opt_parser)
    stop("atac_dir and out_dir are required", call.=FALSE)
}
if (is.null(opt$insilicochip_pkl) && !opt$cisbp) {
    stop("Nothing to score: give --insilicochip_pkl, --cisbp TRUE, or both", call.=FALSE)
}
if (!is.null(opt$insilicochip_pkl) && is.null(opt$python_path)) {
    stop("--python_path is required with --insilicochip_pkl", call.=FALSE)
}

set.seed(1)

# Load ArchR project
proj <- loadArchRProject(path = opt$atac_dir)

get_scores <- function(proj, matrix_name) {
    as.matrix(as(assay(getMatrixFromProject(proj, matrix_name)), 'dgTMatrix'))
}
scores <- list()

# In silico ChIP peak sets
if (!is.null(opt$insilicochip_pkl)) {
    Sys.setenv(RETICULATE_PYTHON = opt$python_path)
    pd <- import("pandas")
    tf_peaks_idx <- pd$read_pickle(opt$insilicochip_pkl)
    tf_peaks_df <- read.table(file.path(opt$atac_dir, 'peak_counts/peaks.csv'), sep=',', header=T)

    tf_peaks <- list()
    for (tf in names(tf_peaks_idx)) {
        ind <- tf_peaks_idx[[tf]] + 1
        select_df <- tf_peaks_df[ind,]
        tf_peaks[[tf]] <- GRanges(select_df$seqnames, IRanges(select_df$start, select_df$end))
    }

    proj <- addPeakAnnotations(proj, tf_peaks, name="TFs", force=TRUE)
    proj <- addDeviationsMatrix(ArchRProj = proj, peakAnnotation = "TFs", force = TRUE)
    scores[['tf_score.ChromVAR.tsv']] <- get_scores(proj, 'TFsMatrix')
}

# CIS-BP motif matches, added by atac_preprocessing.R as "Motif"
if (opt$cisbp) {
    proj <- addDeviationsMatrix(ArchRProj = proj, peakAnnotation = "Motif", force = TRUE)
    scores[['tf_score.ChromVAR.CISBP.tsv']] <- get_scores(proj, 'MotifMatrix')
}

# Save results
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)
proj <- saveArchRProject(ArchRProj = proj, outputDirectory = opt$out_dir, load = FALSE)
for (f in names(scores)) {
    write.table(scores[[f]], file.path(opt$out_dir, f), quote = FALSE, sep ='\t')
}
