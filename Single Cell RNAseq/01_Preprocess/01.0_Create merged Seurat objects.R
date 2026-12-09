####----------------------------------------------------
options(future.globals.maxSize = 8000 * 1024^2)
library(ggplot2)
library(Seurat)
library(patchwork)
library(readxl)
library(dplyr)
library(harmony)
####----------------------------------------------------


#### PROCESSING OF HEALTHY DONOR REFERENCE 1 from Wang et al 2020 ####

# Load CellRanger output from Wang et al. 2020, Healthy Donor 1 "hd1"

# Load Wang2020 PBMC dataset
pbmc.data <- Read10X(data.dir  = "/path/to/outs")
# Initialize the Seurat object with the raw (non-normalized data).
pbmc <- CreateSeuratObject(counts = pbmc.data, project = "wang2020.pbmc", min.cells = 3, min.features = 200)

# % MT reads
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
# Visualize QC metrics as a violin plot
vln = VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# subset according to QC results
pbmc = subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 3000 & percent.mt < 20)

## normalise data
pbmc = NormalizeData(pbmc)

## use SCTransform to preproc data
pbmc = SCTransform(pbmc, vars.to.regress = "percent.mt", verbose = FALSE)

## run dim reduct and cluster
pbmc = RunPCA(pbmc, verbose = FALSE)
pbmc = RunUMAP(pbmc, dims = 1:30, verbose = FALSE)

pbmc = FindNeighbors(pbmc, dims = 1:30, verbose = FALSE)
pbmc = FindClusters(pbmc, verbose = FALSE)
# visualise
umap = DimPlot(pbmc, label = TRUE)

## save object
saveRDS(pbmc, file="pbmcwang2020.rds")

## check celltype marker expression by cluster

## make featplots w/ markers

fplot = FeaturePlot(pbmc, features = c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP",
                                       "CD8A"))

## CD4 CD8 marks

# featplot
fplot2 = FeaturePlot(pbmc, features = c( "CD3E", "FCGR3A", "CD8A"))

# vlnplot

vln = VlnPlot(pbmc, features = c("CD3E",  "CD8A"))

## subset only CD4+ T-cells

## subset clusters corresponding to T cells

cd4 = subset(x = pbmc, idents = c(1,2,4,8,9,11,13,14,15,18,19,22))

saveRDS(object = cd4, file="pbmc20k_cd4.rds")



#### PROCESSING OF HEALTHY DONOR REFERENCE 2 from 10X 20K PBMC reference ####

# Load 10X 20k PBMC dataset
pbmc.data <- Read10X_h5(filename  = "/path/to/20k_PBMC_5pv2_HT_nextgem_Chromium_X_20k_PBMC_5pv2_HT_nextgem_Chromium_X_count_sample_feature_bc_matrix.h5")
# Initialize the Seurat object with the raw (non-normalized data).
pbmc <- CreateSeuratObject(counts = pbmc.data, project = "10X.pbmc20k", min.cells = 3, min.features = 200)

# % MT reads
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
# Visualize QC metrics as a violin plot
vln = VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
ggsave("qc/vln_qc.png", plot = vln)

# subset according to QC results
pbmc = subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 25)

## normalise data
pbmc = NormalizeData(pbmc)

## use SCTransform to preproc data
pbmc = SCTransform(pbmc, vars.to.regress = "percent.mt", verbose = FALSE)

## run dim reduct and cluster
pbmc = RunPCA(pbmc, verbose = FALSE)
pbmc = RunUMAP(pbmc, dims = 1:30, verbose = FALSE)

pbmc = FindNeighbors(pbmc, dims = 1:30, verbose = FALSE)
pbmc = FindClusters(pbmc, verbose = FALSE)
# visualise
umap = DimPlot(pbmc, label = TRUE)

## check celltype marker expression by cluster

## make featplots w/ markers

fplot = FeaturePlot(pbmc, features = c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP",
                                       "CD8A"))

## CD4 CD8 marks

# featplot
fplot2 = FeaturePlot(pbmc, features = c( "CD3E", "FCGR3A", "CD8A"))

# vlnplot

vln = VlnPlot(pbmc, features = c("CD3E",  "CD8A"))


## subset clusters corresponding to T cells

cd4 = subset(x = pbmc, idents = c(1,3,6))

saveRDS(object = cd4, file="pbmc20k_cd4.rds")

## Read in results from CellRanger run on CD4+ T cells from HIV+ participants and healthy control ####

cd4_hiv = Read10X_h5(file  = "/path/to/aggHIVpos/outs/count/filtered_feature_bc_matrix.h5")

cd4_hiv <- CreateSeuratObject(counts = cd4_hiv, project = "cd4.hiv", min.cells = 3, min.features = 200)

# % MT reads
cd4_hiv[["percent.mt"]] <- PercentageFeatureSet(cd4_hiv, pattern = "^MT-")
# Visualize QC metrics as a violin plot
vln = VlnPlot(cd4_hiv, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# subset according to QC results
cd4_hiv = subset(cd4_hiv, subset = nFeature_RNA > 200 & nFeature_RNA < 8000 & percent.mt < 20)


#### read in other independent datasets ####


## read Wang 2020 PBMC dataset - CD4 cells only and 10X PBMC - CD4 only

cd4_wang = readRDS("wang2020hd1/pbmcwang2020.rds")
cd4_10x = readRDS("pbmc20k_cd4.rds")


## subset processed data to counts only

# 10X dataset

DefaultAssay(cd4_10x) = "RNA"
cd4_10x_diet = DietSeurat(cd4_10x, layers =NULL, assays=c("RNA"), dimreducs = NULL, graphs = NULL, misc = FALSE)

## remove meta data columns not needed
cd4_10x_diet[["nCount_SCT"]] = NULL
cd4_10x_diet[["nFeature_SCT"]] = NULL
cd4_10x_diet[["SCT_snn_res.0.8"]] = NULL
cd4_10x_diet[["seurat_clusters"]] = NULL

# Wang 2020

DefaultAssay(cd4_wang) = "RNA"
cd4_wang_diet = DietSeurat(cd4_wang, layers =NULL, assays=c("RNA"), dimreducs = NULL, graphs = NULL, misc = FALSE)
## remove meta data columns not needed
cd4_wang_diet[["nCount_SCT"]] = NULL
cd4_wang_diet[["nFeature_SCT"]] = NULL
cd4_wang_diet[["SCT_snn_res.0.8"]] = NULL
cd4_wang_diet[["seurat_clusters"]] = NULL


#### MERGE ALL OBJECTS ####

cd4_all = merge(x = cd4_hiv, y = list(cd4_10x_diet, cd4_wang_diet))
cd4_all[["RNA"]] <- JoinLayers(cd4_all[["RNA"]])

## assign libraries 
cd4_all$bc = rownames(cd4_all@meta.data) 
cd4_all$lib = gsub(".*-(.*)", replacement = "\\1", x=cd4_all$bc)

## read in 
# library assign 
libassign = read.csv(file = "lib_assign.csv", sep=";")
# hiv barcode assign
hivassign = readxl::read_xlsx(path =  "hivassign.xlsx")

## pull out meta.data and assign lib information and hiv information

meta = cd4_all@meta.data

meta = meta %>%
  plyr::join(., libassign) %>%
  plyr::join(., hivassign) %>%
  mutate(hiv_counts = ifelse(is.na(hiv_counts), 0, hiv_counts)) %>%
  rownames(meta) = meta$bc


## join info to meta data
cd4_all@meta.data = plyr::join(cd4_all@meta.data, meta)
## correct rownames to cell barcodes 
rownames(cd4_all@meta.data) = cd4_all$bc


## save merged object

saveRDS(object = cd4_all, file="cd4_all.rds")
