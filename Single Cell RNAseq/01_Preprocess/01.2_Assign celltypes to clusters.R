library(Seurat)
library(ggplot2)
library(readxl)
######################################################

## read data
cd4 = readRDS("cd4_all.int.rpca.rds")

## assigned ct to clusters

ct_assign = readxl::read_excel("ct_assign.xlsx")

## pull meta.data
meta = cd4@meta.data

meta = plyr::join(meta, ct_assign)

cd4@meta.data$celltype = meta$celltype
cd4@meta.data$treat_celltype = paste0(cd4@meta.data$treatment, "_", cd4@meta.data$celltype)

## save RDS
saveRDS(object = cd4, file = "cd4_all.int.rpca2.ct.rds")

