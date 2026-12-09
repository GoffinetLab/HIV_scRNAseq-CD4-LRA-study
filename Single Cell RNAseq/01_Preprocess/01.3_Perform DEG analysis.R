library(Seurat)
library(ggplot2)
library(readxl)
library(magrittr)
library(dplyr)
library(DESeq2)
#----------------------------------------------------------------------------

## read data
cd4 = readRDS("cd4_all.int.rpca.ct.rds")

## create treat_celltype in meta.data
cd4@meta.data$treat_celltype = paste0(cd4@meta.data$treatment, "_", cd4@meta.data$celltype)

## subset to hiv+ donors only
Idents(cd4) = "donor"
cd4.hiv = subset(cd4, idents= c("d1", "d2", "d3"))
# save subsetted object with HIV+ donors only
saveRDS(object=cd4.hiv, file = "cd4_hiv.int.rpca2.ct.rds")

## create aggregate expression objects by

## donor_treat_celltype
cd4.hiv.pb_dtc <- AggregateExpression(cd4.hiv, assays = "RNA", return.seurat = T, group.by = c("donor", "treatment", "celltype"))
## save
saveRDS(object = cd4.hiv.pb_dtc, file= "pbulk_cd4.hiv_dtc.rds")

## donor_treat
cd4.hiv.pb_dt <- AggregateExpression(cd4.hiv, assays = "RNA", return.seurat = T, group.by = c("donor", "treatment"))
## save
saveRDS(object = cd4.hiv.pb_dt, file= "pbulk_cd4.hiv_dt.rds")

## treat_celltype
cd4.hiv.pb_tc <- AggregateExpression(cd4.hiv, assays = "RNA", return.seurat = T, group.by = c("treatment", "celltype"))
saveRDS(object = cd4.hiv.pb_tc, file= "pbulk_cd4.hiv_tc.rds")

#### Perform DEG analysis

cd4 = readRDS("pbulk_cd4.hiv_dtc.rds")
## add treatment celltype meta.data column

cd4$treatment_celltype = paste0(cd4$treatment, "_", cd4$celltype)


#### Perform DEG analysis using DESeq2 ####

Idents(cd4) = "treatment_celltype"

deg.list_dt = list()

for (treat in c("Panobinostat", "Vorinostat", "IL2/PHA")){
  for (ct in c("TN", "TCM", "TTM", "TREG", "TEM", "TPROLIF")){
    
    
    contrast.name = paste0(treat, ".", ct, "_v_Mock")
    
    print(contrast.name)
    
    id1 = paste0(treat, "_", ct)
    id2 = paste0("Mock", "_", ct)
    
    
    # id1 = "Panobinostat_TN"
    # id2 = "Mock_TN"
    
    
    deg <- FindMarkers(object = cd4, 
                       ident.1 = id1, 
                       ident.2 = id2,
                       test.use = "DESeq2")
    
    ## save gene name as column
    deg = deg %>%
      mutate(gene = rownames(.))%>%
      relocate(gene)
    
    
    deg.list_dt[[contrast.name]] = deg
    
  }
}

## export results
saveRDS(object = deg.list_dt, file = "deg.list_hivdonors_treat.celltype.rds")

names(deg.list_dt) = contrast.name = gsub(pattern = "/", replacement = ".", names(deg.list_dt))

writexl::write_xlsx(x = deg.list_dt, path = "deg.list_hivdonors_treat.celltype.xlsx")


