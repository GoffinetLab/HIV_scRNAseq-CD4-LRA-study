library(Seurat)
library(tidyverse)
#-------------------------------------------------
## read data
cd4 = readRDS("cd4_all.int.rpca2.ct.rds")

#####Supplementary Figure 1C ##############

## cell subset marker dotplot
dotplot = DotPlot(
  scRNACD4,
  features = c("CD3D", "CD8A", "CD4", "CD6", "CD7", "CCR7", "SELL", "TCF7",
               "LEF1", "CD27", "CD28", "IL7R", "GZMK", "IFNG", "GZMA", "IFNG",
               "GZMA", "PRF1", "CCL4", "LAG3", "PDCD1", "GZMB", "CTLA4", "IL2RA",
               "MKI67", "TOP2A", "CD38", "FOXP3", "CD38", "FOXP3", "IKZF2", 
               "CD19", "CD14", "CD34"),
  dot.scale = 10,
  scale.min = 0,
  scale.max = 50,
  group.by = "seurat_clusters"
) + RotatedAxis()

#####Supplementary Figure 1B ##############

meta <- cd4@meta.data
ctrl <- "Mock"

## get proportion of clusters by treatment

df <- meta %>%
  count(treatment, cluster = seurat_clusters) %>%
  complete(treatment, cluster, fill = list(n = 0)) %>%
  group_by(treatment) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

mock <- df %>% filter(treatment == ctrl) %>% select(cluster, mock_prop = prop)

df <- df %>%
  filter(treatment != ctrl) %>%
  left_join(mock, by = "cluster") %>%
  mutate(log2FC = log2((prop + 1e-4) / (mock_prop + 1e-4)))

## plot cluster proportions by dotplot

clusterpprop_dotplot = ggplot(df, aes(treatment, cluster, color = log2FC, size = prop)) +
  geom_point() +
  scale_color_gradient2(low = "navy", mid = "white", high = "firebrick", midpoint = 0)
