library(Seurat)
library(CellChat)
library(patchwork)
library(ggplot2)
library(tidyr)
library(tidyverse)
library(Azimuth)
library(ggpubr)
library(dittoSeq)
library(ggrepel)
library(scCustomize)
library(viridis)

BiocManager::install("MAST")

set.seed(1234)
s1<-readRDS('integrated_2024_v5_cleaned.rds')
s1
DimPlot(s1,reduction="umap50.rpca",group.by="celltype")&coord_equal()

FeaturePlot(s1,features="XCR1",reduction="umap50.rpca",order=TRUE)
Idents(s1)<-s1$celltype
DotPlot(s1,features="XCR1")



Idents(s1)<-s1$celltype_experiment
DefaultAssay(s1)<-'RNA'
##Subset down to an equal number of cells
Idents(s1)<-s1$celltype

IDCsubset=subset(s1,idents=c("iDC_1","iDC_2","iDC_3","iDC_4"))
DimPlot(IDCsubset,reduction="umap50.rpca",group.by="celltype")&coord_equal()

Idents(IDCsubset)<-IDCsubset$experiment
table(IDCsubset$experiment)
#CART19-IDC-cont        CART19-IDC-Duv      CART19-Ramos-Duv CART19-Ramos-IDC-Cont 
#1655                  1703                     4                  3885 
#CART19-Ramos-IDC-Duv  CART19-Ramos-IDC-Rux 
#1214                  1214 
IDcomparator=subset(x = IDCsubset, downsample = 1200)
table(IDcomparator$experiment)

#Find DEGs between group 1 and group2 
df<-FindMarkers(IDcomparator,ident.1=c("CART19-Ramos-IDC-Duv"),
                ident.2=c("CART19-Ramos-IDC-Cont"),min.pct=0.1,test.use="MAST")

df$percentcells_diff<-abs(df$pct.1-df$pct.2)
dfSig = df[df$p_val_adj  <= 0.05,]
####Label for Volcano Plot##########
dfSig$diffexpressed <- "NO"
dfSig$diffexpressed[dfSig$avg_log2FC  >= 0.5 & dfSig$p_val_adj <= 0.05 & dfSig$percentcells_diff > 0.3] <- "UP"
dfSig$diffexpressed[dfSig$avg_log2FC  <= -0.5 & dfSig$p_val_adj <= 0.05 & dfSig$percentcells_diff > 0.3]  <- "DOWN"
dfSig$gene<-rownames(dfSig)
# Genes to annotate
label.df <- subset(
  dfSig,
  diffexpressed %in% c("UP", "DOWN") &
    grepl("^HLA|^CXC|^IL|^CD[0-9]|^CCL|^IT|^GZ|^IF", gene)
)

ggplot(dfSig, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
  
  # Background points
  geom_point(
    data = subset(dfSig, diffexpressed == "NO"),
    color = "lightgray",
    alpha = 0.5,
    size = 1
  ) +
  
  # Significant points on top
  geom_point(
    data = subset(dfSig, diffexpressed != "NO"),
    aes(color = diffexpressed),
    size = 1.5
  ) +
  
  geom_label_repel(
    data = label.df,
    aes(label = gene, fill = diffexpressed),
    color = "black",
    min.segment.length = 0,
    show.legend = FALSE,
    max.overlaps = Inf
  ) +
  
  scale_color_manual(values = c(
    "UP" = "red",
    "DOWN" = "blue"
  )) +
  scale_fill_manual(values = c(
    "UP" = "white",
    "DOWN" = "white"
  )) +
  theme_minimal()+
  scale_color_manual(values = c("DOWN" = "blue",
                                "NO" = "lightgray",
                                "UP" = "red")) +
  labs(x = "avg log2FC", y = "-log10(FDR)") +
  theme(legend.position = "none") +
  coord_cartesian(clip = "off") +
  ggtitle("Control vs. Duvelisib")

