library(Seurat)
library(ggplot2)
library(writexl)
library(magrittr)
library(dplyr)
library(DESeq2)
#-------------------------------------------------------------------

# read data
cd4 = readRDS("cd4_all.int.rpca2.ct.rds")

# extract meta data
meta = cd4@meta.data

## make donor-treat-celltype column
meta$dtc = paste0(meta$donor, "_", meta$treatment, "_", meta$celltype)
## make treat-celltype column
meta$tc = paste0( meta$treatment, "_", meta$celltype)
## make donor-treat column
meta$dt = paste0(meta$donor, "_", meta$treatment)
## make treat-celltype column

## add hiv pos-neg
meta = meta %>%
  mutate(hiv_posneg = ifelse(hiv_counts > 0, "pos", "neg"))

## Make table 
### Celltype by donor/treatment

## counts
tbl.dtc = table(meta$dt, meta$celltype) %>%
  as.data.frame.matrix() %>%
  mutate(total = rowSums(across())) %>%
  mutate(donor_treatment = rownames(.)) %>%
  relocate(donor_treatment)


writexl::write_xlsx(x = tbl.dtc, 
                    path = paste0("counts_celltype_by_donor.treatment",
                                  ".xlsx"))

## proportion
tbl.dtc.prop = table(meta$dt, meta$celltype) %>%
  as.data.frame.matrix() %>%
  mutate(total = rowSums(across())) %>%
  mutate_all(~ ./total) %>% dplyr::select(-c(total)) %>%
  mutate(donor_treatment = rownames(.)) %>%
  relocate(donor_treatment)

writexl::write_xlsx(x = tbl.dtc.prop, 
                    path = paste0("proportion_celltype_by_donor.treatment",
                                  ".xlsx"))

### HIV counts

# HIV counts by donor/treatment/celltype
tbl.hiv = meta %>%
  filter(hiv_posneg == "pos") %>%
  dplyr::select(dtc, hiv_counts) %>%
  mutate(cell_barcode = rownames(.)) %>%
  relocate(cell_barcode) %>%
  mutate(dtc = gsub("/", ".", dtc)) %>%
  mutate(donor = gsub("(.*)_(.*)_(.*)", "\\1", dtc),
         treatment = gsub("(.*)_(.*)_(.*)", "\\2", dtc),
         celltype = gsub("(.*)_(.*)_(.*)", "\\3", dtc))

writexl::write_xlsx(x = tbl.hiv, 
                    path = paste0("hivcounts_by_donor.treatment.celltype",
                                  ".xlsx"))

## HIV+ cell proportion by donor/treatment/celltype
tbl.hiv_proportions = meta  %>%
  group_by(dtc) %>%
  summarise(total_cells_by.dtc = n(),
            total_hivposcells_by.dtc = sum(hiv_posneg == "pos")) %>%
  mutate(proportion_hivpos = total_hivposcells_by.dtc / total_cells_by.dtc) %>%
  mutate(dtc = gsub("/", ".", dtc)) %>%
  mutate(donor = gsub("(.*)_(.*)_(.*)", "\\1", dtc),
         treatment = gsub("(.*)_(.*)_(.*)", "\\2", dtc),
         celltype = gsub("(.*)_(.*)_(.*)", "\\3", dtc))

writexl::write_xlsx(x = tbl.hiv_proportions, 
                    path = paste0("hivcounts_proportions_by_donor.treatment.celltype",
                                  ".xlsx"))

## HIV+ cell proportion by donor/treatment
tbl.hiv_proportions2 = meta  %>%
  group_by(donor, treatment) %>%
  summarise(total_cells_by.dt = n(),
            total_hivposcells_by.dt = sum(hiv_posneg == "pos")) %>%
  mutate(proportion_hivpos = total_hivposcells_by.dt / total_cells_by.dt)

writexl::write_xlsx(x = tbl.hiv_proportions2, 
                    path = paste0("hivcounts_proportions_by_donor.treatment",
                                  ".xlsx"))


## HIV+ cell distribution across celltypes
tbl.hiv_prop_bytreat.celltype = meta %>%
  dplyr::filter(hiv_posneg == "pos") %>%
  group_by(treatment, celltype) %>%
  summarise(hivpos_cell_count = n()) %>%
  group_by(treatment) %>%
  mutate(total_hivpos_cells_by_treat = sum(hivpos_cell_count)) %>%
  mutate(proportion_hivpos_cells_by_treat.celltype = hivpos_cell_count / total_hivpos_cells_by_treat)

writexl::write_xlsx(x = tbl.hiv_prop_bytreat.celltype, 
                    path = paste0("hivcounts_proportions_by_treatment.celltype",
                                  ".xlsx"))


### cluster distribution by treatment

# counts
tbl.treat_cluster = table(meta$rpca.clusters_0.8, meta$treatment) %>%
  as.data.frame.matrix() %>%
  mutate(total = rowSums(across())) %>%
  mutate(cluster = rownames(.)) %>%
  relocate(cluster)

writexl::write_xlsx(x = tbl.treat_cluster, 
                    path = paste0("counts_cluster_by_donor.treatment",
                                  ".xlsx"))
# proportion
tbl.treat_cluster_prop = table(meta$rpca.clusters_0.8, meta$treatment) %>%
  as.data.frame.matrix() %>%
  mutate(total = rowSums(across())) %>%
  mutate(cluster = rownames(.)) %>%
  relocate(cluster) %>%
  mutate(across(where(is.numeric), ~ ./total))%>% dplyr::select(-c(total))

writexl::write_xlsx(x = tbl.treat_cluster_prop , 
                    path = paste0("cluster_proportions_by_treatment",
                                  ".xlsx"))

tbl.treat_cluster_prop2 = tbl.treat_cluster_prop %>%
  tidyr::pivot_longer(!cluster, names_to = "treatment", values_to = "proportion")
