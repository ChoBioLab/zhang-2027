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

# read in the xect
x <- readRDS("/mnt/data1/jzhang/projects/perianal-cd/analysis/coreSC/output/output_2025-08-08_00.07.07/integrated.RDS")
atac_assay <- x@assays$ATAC@counts
meta <- x@meta.data
# write into tsv and csv file as inputs to python
write.csv(meta, file = paste0(out_path, "PerianalCD_cellbender-MultiomeReRun_metadata.csv"))
write.table(atac_assay, file = paste0(out_path, "PerianalCD_cellbender-MultiomeReRun_ATAC.tsv"), sep = "\t")

# RNA assay write 
count_mt <- x@assays$RNA@counts

DropletUtils::write10xCounts(path = paste0(out_path, "PerianalCD_cellbender-MultiomeReRun_RNA/"), count_mt, barcodes = colnames(count_mt), 
                            gene.id = rownames(count_mt), gene.symbol = rownames(count_mt), 
                            gene.type = "Gene Expression", type = "sparse", version = "3")
