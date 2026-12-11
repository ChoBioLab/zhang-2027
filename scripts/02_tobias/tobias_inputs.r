library(remotes)
library(BiocManager)

#remotes::install_github("aertslab/cisTopic")
#BiocManager::install(c('Rsubread', 'umap', 'Rtsne', 'ComplexHeatmap', 'fastcluster', 'data.table', 'rGREAT', 'ChIPseeker', 'TxDb.Hsapiens.UCSC.hg19.knownGene', 'org.Hs.eg.db'))
library(cisTopic)
library(Rsubread)
library(umap)
library(Rtsne)
library(ComplexHeatmap)
library(fastcluster)
library(data.table)
library(rGREAT)
library(ChIPseeker)
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library(org.Hs.eg.db)
library(Seurat)
library(Signac)
library(SeuratDisk)
library(GenomeInfoDb)
library(EnsDb.Hsapiens.v86)
library(dplyr)
library(ggplot2)
library(future)
library(chromVAR)
library(JASPAR2020)
library(TFBSTools)
library(motifmatchr)
library(BSgenome.Hsapiens.UCSC.hg38)
library(harmony)
library(limma)
library(DropletUtils)

plan(
  multicore,
  workers = 20
) # parallelization
options(future.globals.maxSize = 20000 * 1024^2 * 1000)
library(Seurat)
library(dplyr)

# read in the xect
int_obj <- readRDS("/mnt/data1/jzhang/projects/perianal-cd/analysis/coreSC/output/output_2025-08-08_00.07.07/integrated.RDS")
sample_info = read.table(file = "/mnt/data1/jzhang/projects/perianal-cd/analysis/coreSC/config/sample.txt", header = TRUE)
meta <- int_obj@meta.data

# extract sample_id 
samples = levels(as.factor(meta$object))

# Read in the corrected metadata
corrected_meta <- read.csv("/mnt/data1/jzhang/projects/perianal-cd/analysis/scenicplus/resources/PerianalCD_cellbender-MultiomeReRun_metadata_corrected.csv", 
                           row.names = 1, 
                           stringsAsFactors = FALSE)

# Get current metadata
current_meta <- int_obj@meta.data

# Find columns in corrected_meta that are not in current_meta
new_columns <- setdiff(colnames(corrected_meta), colnames(current_meta))

# If there are new columns, add them to the Seurat object
if (length(new_columns) > 0) {
  cat("Adding new columns:", paste(new_columns, collapse = ", "), "\n")
  
  # Match row names to ensure proper alignment
  matching_cells <- intersect(rownames(current_meta), rownames(corrected_meta))
  
  # Add new columns to the Seurat object
  for (col in new_columns) {
    int_obj@meta.data[matching_cells, col] <- corrected_meta[matching_cells, col]
  }
  
  # Update meta variable
  meta <- int_obj@meta.data
  
  cat("Successfully added", length(new_columns), "new column(s) to metadata\n")
} else {
  cat("No new columns to add\n")
}

# set the variable of interests
variables = levels(as.factor(meta$seurat_bin)) # example with Fibroblasts vs. Myeloid
# Replace / with _ and spaces with - in seurat_bin column
meta$seurat_bin <- gsub("/", "_", meta$seurat_bin)
meta$seurat_bin <- gsub(" ", "-", meta$seurat_bin)
path_out = "/mnt/data1/jzhang/tmp/"
# extract sample_id 
samples = levels(droplevels(as.factor(meta$object)))
for(j in 1:length(variables)){
    # make a dataframe to be input as pseudobulking commands
    df = data.frame(matrix(ncol = 6, nrow = 0))
    colnames(df) = c("file", "bam", "sam_body", "sam_header", "filtered_sam", "filtered_bam")

    for (i in 1:length(samples)){
        barcodes = meta[which(meta$object == samples[i] & meta$seurat_bin == variables[j]), "gex_barcode"]
        barcodes = paste("CB:Z:",barcodes, sep = "")
        file_name = paste0(path_out, paste(samples[i], variables[j], sep = "_"), ".txt")
        write.table(barcodes, file = file_name, quote = F, row.names = F, col.names = F)
        bam_loc = paste(sample_info[sample_info$name == samples[i], "dir"], "atac_possorted_bam.bam", sep = "/")
        sam_body = paste0(path_out, samples[i], "_", variables[j], "_filtered_SAM_body")
        sam_header = paste0(path_out, samples[i], "_", variables[j], "_SAM_header")
        filtered_sam = paste0(path_out, samples[i], "_", variables[j], "_filtered.sam")
        filtered_bam = paste0(path_out, samples[i], "_", variables[j], "_filtered.bam")
        row = c(file_name, bam_loc, sam_body, sam_header, filtered_sam, filtered_bam)
        df[nrow(df)+1,] = row
    }
    write.table(df, file = paste0(path_out, "Myeloid_", variables[j], "_bam_loc.txt"), quote = F, row.names = F, col.names = F)
}

# Subset to only Myeloid or Stromal cells
subset_cells <- meta$seurat_bin %in% c("Myeloid", "Stromal")
int_obj_subset <- int_obj[, subset_cells]

# Update meta to reflect the subset
meta <- int_obj_subset@meta.data

# set the variable of interests
variables = levels(as.factor(meta$seurat_annotation)) # example with Fibroblasts vs. Myeloid
# Replace / with _ and spaces with - in seurat_bin column
meta$seurat_annotation <- gsub("/", "_", meta$seurat_annotation)
meta$seurat_annotation <- gsub(" ", "-", meta$seurat_annotation)
path_out = "/mnt/data1/jzhang/tmp/ms-bam/"
# extract sample_id 
samples = levels(droplevels(as.factor(meta$object)))

for(j in 1:length(variables)){
    # make a dataframe to be input as pseudobulking commands
    df = data.frame(matrix(ncol = 6, nrow = 0))
    colnames(df) = c("file", "bam", "sam_body", "sam_header", "filtered_sam", "filtered_bam")

    for (i in 1:length(samples)){
        barcodes = meta[which(meta$object == samples[i] & meta$seurat_annotation == variables[j]), "gex_barcode"]
        barcodes = paste("CB:Z:",barcodes, sep = "")
        file_name = paste0(path_out, paste(samples[i], variables[j], sep = "_"), ".txt")
        write.table(barcodes, file = file_name, quote = F, row.names = F, col.names = F)
        bam_loc = paste(sample_info[sample_info$sample_id == samples[i], "atac_path"], "atac_possorted_bam.bam", sep = "/")
        sam_body = paste0(path_out, samples[i], "_", variables[j], "_filtered_SAM_body")
        sam_header = paste0(path_out, samples[i], "_", variables[j], "_SAM_header")
        filtered_sam = paste0(path_out, samples[i], "_", variables[j], "_filtered.sam")
        filtered_bam = paste0(path_out, samples[i], "_", variables[j], "_filtered.bam")
        row = c(file_name, bam_loc, sam_body, sam_header, filtered_sam, filtered_bam)
        df[nrow(df)+1,] = row
    }
    write.table(df, file = paste0(path_out, variables[j], "_bam_loc.txt"), quote = F, row.names = F, col.names = F)
}

library(Seurat)
library(SeuratObject)
library(rtracklayer)
library(GenomeInfoDb)
library(Signac)

DefaultAssay(int_obj_subset) = "ATAC"

# call peaks for the subsetted objects
# group by parameter

variables = levels(as.factor(meta$seurat_annotation))
celltype = levels(as.factor(int_obj_subset@meta.data$seurat_annotation))
for (i in 1:length(variables)){ 
  peaks <- CallPeaks(int_obj, assay = "ATAC", group.by = "seurat_annotation", idents = celltype[i]) # more accurate peak calling using MACS2
  peaks <- keepStandardChromosomes(
    peaks,
    pruning.mode = "coarse"
  ) # remove peaks on nonstandard chromosomes and in genomic blacklist regions
  peaks <- subsetByOverlaps(
    x = peaks,
    ranges = blacklist_hg38_unified,
    invert = TRUE
  )
rtracklayer::export.bed(peaks, paste0(path_out, variables[i], "_peaks.bed"))
}

