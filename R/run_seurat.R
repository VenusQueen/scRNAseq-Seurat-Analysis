# New portable adaptation of the historical course workflow.
# Usage: Rscript R/run_seurat.R input.h5 output_directory [corrected|legacy]
args <- commandArgs(trailingOnly=TRUE)
if(length(args)<2) stop("Supply a 10x HDF5 matrix and output directory")
input <- args[1]; out <- args[2]
mode <- if(length(args)>=3) args[3] else "corrected"
stopifnot(mode %in% c("corrected","legacy"), file.exists(input))
legacy <- mode=="legacy"
source("R/qc.R")
suppressPackageStartupMessages({library(Seurat);library(ggplot2)})
dir.create(out,recursive=TRUE,showWarnings=FALSE)
set.seed(611)
counts <- Read10X_h5(input)
if(is.list(counts)) {
  if(!"Gene Expression" %in% names(counts)) stop("Gene Expression assay not found")
  counts <- counts[["Gene Expression"]]
}
obj <- CreateSeuratObject(counts=counts,project="PBMC",min.cells=3,min.features=200)
initial <- dim(obj)
if(!any(grepl("^MT-",rownames(obj)))) stop("No MT- gene symbols found; verify organism and feature identifiers")
obj[["percent.mt"]] <- PercentageFeatureSet(obj,pattern="^MT-")
meta <- obj[[]]
th <- qc_thresholds(meta$nFeature_RNA,meta$nCount_RNA,meta$percent.mt)
keep <- qc_keep(meta$nFeature_RNA,meta$nCount_RNA,meta$percent.mt,th,legacy)
obj <- subset(obj,cells=rownames(meta)[keep])
obj <- NormalizeData(obj,verbose=FALSE)
obj <- FindVariableFeatures(obj,selection.method="vst",nfeatures=2000,verbose=FALSE)
obj <- ScaleData(obj,features=if(legacy) rownames(obj) else VariableFeatures(obj),verbose=FALSE)
npcs <- min(50L,length(VariableFeatures(obj))-1L,ncol(obj)-1L)
stopifnot(npcs>=2)
obj <- RunPCA(obj,features=VariableFeatures(obj),npcs=npcs,seed.use=611,verbose=FALSE)
npc <- pc_choice(Stdev(obj,reduction="pca"),legacy)
obj <- FindNeighbors(obj,dims=seq_len(npc),verbose=FALSE)
obj <- FindClusters(obj,resolution=.2,random.seed=611,verbose=FALSE)
obj <- RunUMAP(obj,dims=seq_len(npc),seed.use=611,verbose=FALSE)
write.csv(data.frame(mode=mode,features_initial=initial[1],cells_initial=initial[2],
                     features_final=nrow(obj),cells_final=ncol(obj),pcs=npc,
                     clusters=length(unique(Idents(obj)))),file.path(out,"summary.csv"),row.names=FALSE)
write.csv(as.data.frame(table(Idents(obj))),file.path(out,"clusters.csv"),row.names=FALSE)
write.csv(as.data.frame(th),file.path(out,"qc_thresholds.csv"),row.names=FALSE)
ggsave(file.path(out,"umap.png"),DimPlot(obj,label=TRUE),width=8,height=6,dpi=160)
markers <- intersect(c("CST7","GZMA","GNLY","NKG7","FCGR3A","MS4A7","FCER1A","CST3"),rownames(obj))
if(length(markers)>0) ggsave(file.path(out,"marker_dotplot.png"),DotPlot(obj,features=markers)+RotatedAxis(),width=10,height=6,dpi=160)
saveRDS(obj,file.path(out,"seurat.rds"))
writeLines(capture.output(sessionInfo()),file.path(out,"session_info.txt"))
