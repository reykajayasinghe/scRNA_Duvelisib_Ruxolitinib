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


final_subset<-readRDS("integrated_2024_v5_cleaned.rds")

###Cell Cell Signaling
### Main Function to run CellChat
### Input is CellChat object

run_cellchat = function(seuratobj,name){
  CellChatDB <- CellChatDB.human
  seuratobj@meta.data$samples<-paste0(seuratobj@meta.data$orig.ident)
  obj <- createCellChat(object = seuratobj, group.by = "celltype2", assay = "SCT")
  # showDatabaseCategory(CellChatDB)
  obj@DB <- CellChatDB
  obj <- subsetData(obj)
  obj <- identifyOverExpressedGenes(obj)
  obj <- identifyOverExpressedInteractions(obj)
  obj <- computeCommunProb(obj,type="truncatedMean",trim=0.01)
  obj <- computeCommunProbPathway(obj)
  obj <- filterCommunication(obj, min.cells = 10)
  obj <- aggregateNet(obj)
  obj = netAnalysis_computeCentrality(obj)
  df.net <- subsetCommunication(obj)
  df.netp <- subsetCommunication(obj,slot.name="netP")
  write.table(df.net,paste0(name,"_LR_interactions.txt"),sep="\t",col.names=NA,quote=F)
  write.table(df.netp,paste0(name,"_pathway_interactions.txt"),sep="\t",col.names=NA,quote=F)
  return(obj)
}

Idents(final_subset)<-final_subset@meta.data$celltype
final_subset<-RenameIdents(final_subset,
                      "CD8.1_CART"="CART",
                      "CD8.2_CART"="CART",
                      "CD4_CART"="CART",
                      "iDC_1"="pMC",
                      "iDC_2"="pMC",
                      "iDC_3"="pMC",
                      "iDC_4"="pMC",
                      "Ramos"="Ramos")
final_subset@meta.data$broadcelltype<-Idents(final_subset)

Idents(final_subset)<-final_subset@meta.data$celltype
final_subset<-RenameIdents(final_subset,
                      "CD8.1_CART"="CD8.1_CART",
                      "CD8.2_CART"="CD8.2_CART",
                      "CD4_CART"="CD4_CART",
                      "iDC_1"="pMC1",
                      "iDC_2"="pMC2",
                      "iDC_3"="pMC3",
                      "iDC_4"="pMC4",
                      "Ramos"="Ramos")
final_subset@meta.data$celltype2<-Idents(final_subset)

Idents(final_subset)<-final_subset@meta.data$experiment
#CART19_IDC_cont=subset(final_subset,idents=c("CART19-IDC-cont"))
#CART19_IDC_Duv=subset(final_subset,idents=c("CART19-IDC-Duv"))
#CART19_Ramos_Duv=subset(final_subset,idents=c("CART19-Ramos-Duv"))
CART19_Ramos_IDC_Cont=subset(final_subset,idents=c("CART19-Ramos-IDC-Cont"))
CART19_Ramos_IDC_Duv=subset(final_subset,idents=c("CART19-Ramos-IDC-Duv"))
CART19_Ramos_IDC_Rux=subset(final_subset,idents=c("CART19-Ramos-IDC-Rux"))

DefaultAssay(CART19_Ramos_IDC_Cont)<-"SCT"
DefaultAssay(CART19_Ramos_IDC_Duv)<-"SCT"
DefaultAssay(CART19_Ramos_IDC_Rux)<-"SCT"

Idents(CART19_Ramos_IDC_Cont)<-CART19_Ramos_IDC_Cont@meta.data$celltype2
Idents(CART19_Ramos_IDC_Rux)<-CART19_Ramos_IDC_Rux@meta.data$celltype2
Idents(CART19_Ramos_IDC_Duv)<-CART19_Ramos_IDC_Duv@meta.data$celltype2

#CART19_Ramos_IDC_Cont<-subset(CART19_Ramos_IDC_Cont,idents=c("Ramos"),invert=TRUE)
#CART19_Ramos_IDC_Duv<-subset(CART19_Ramos_IDC_Duv,idents=c("Ramos"),invert=TRUE)
#CART19_Ramos_IDC_Rux<-subset(CART19_Ramos_IDC_Rux,idents=c("Ramos"),invert=TRUE)

###Removed Ramos since only Ramos identified in Duv experiment
CART19_Ramos_IDC_Cont@meta.data$celltype2 <- droplevels(CART19_Ramos_IDC_Cont@meta.data$celltype2)
CART19_Ramos_IDC_Duv@meta.data$celltype2 <- droplevels(CART19_Ramos_IDC_Duv@meta.data$celltype2)
CART19_Ramos_IDC_Rux@meta.data$celltype2 <- droplevels(CART19_Ramos_IDC_Rux@meta.data$celltype2)


##Run Cellchat
cellchat_CART19_Ramos_IDC_Cont = run_cellchat(CART19_Ramos_IDC_Cont,name="CART19_Ramos_IDC_Cont")
cellchat_CART19_Ramos_IDC_Duv = run_cellchat(CART19_Ramos_IDC_Duv,name="CART19_Ramos_IDC_Duv")
cellchat_CART19_Ramos_IDC_Rux = run_cellchat(CART19_Ramos_IDC_Rux,name="CART19_Ramos_IDC_Rux")

saveRDS(cellchat_CART19_Ramos_IDC_Cont, file = "cellchat_CART19_Ramos_IDC_Cont.rds")
saveRDS(cellchat_CART19_Ramos_IDC_Duv, file = "cellchat_CART19_Ramos_IDC_Duv.rds")
saveRDS(cellchat_CART19_Ramos_IDC_Rux, file = "cellchat_CART19_Ramos_IDC_Rux.rds")

#Merge Data
cellchat_control_rux_duv.object.list <- list(Control = cellchat_CART19_Ramos_IDC_Cont, 
                        Rux = cellchat_CART19_Ramos_IDC_Rux, 
                        Duv=cellchat_CART19_Ramos_IDC_Duv)

cellchat_control_rux_duv <- mergeCellChat(cellchat_control_rux_duv.object.list, 
                                          add.names = names(cellchat_control_rux_duv.object.list))

cellchat_control_duv.object.list <- list(Control = cellchat_CART19_Ramos_IDC_Cont, 
                                             Duv=cellchat_CART19_Ramos_IDC_Duv)

cellchat_control_duv <- mergeCellChat(cellchat_control_duv.object.list, 
                                          add.names = names(cellchat_control_duv.object.list))

cellchat_control_rux.object.list <- list(Control = cellchat_CART19_Ramos_IDC_Cont, 
                                             Rux = cellchat_CART19_Ramos_IDC_Rux)

cellchat_control_rux <- mergeCellChat(cellchat_control_rux.object.list, 
                                          add.names = names(cellchat_control_rux.object.list))


#Compare the total number of interactions and interaction strength
gg1 <- compareInteractions(cellchat_control_rux_duv, show.legend = F, group = c(1,2,3))
gg2 <- compareInteractions(cellchat_control_rux_duv, show.legend = F, group = c(1,2,3), measure = "weight")
gg1 + gg2


###Identify cell populations with significant changes in sending or receiving signals
 
gg1 <- netAnalysis_signalingChanges_scatter(cellchat_control_rux_duv, 
                                            idents.use = "CD8.2_CART", 
                                            signaling.exclude = c("MHC-II","MHC-I","MIF","GALECTIN"),
                                            comparison = c(1, 2))

#> Visualizing differential outgoing and incoming signaling changes from NL to LS
#> The following `from` values were not present in `x`: 0
#> The following `from` values were not present in `x`: 0, -1
gg2 <- netAnalysis_signalingChanges_scatter(cellchat_control_rux_duv, 
                                            idents.use = "CD8.2_CART", 
                                            signaling.exclude = c("MHC-II","MHC-I","MIF","GALECTIN"),
                                            comparison = c(1, 3))
#> Visualizing differential outgoing and incoming signaling changes from NL to LS
#> The following `from` values were not present in `x`: 0, 2
#> The following `from` values were not present in `x`: 0, -1
patchwork::wrap_plots(plots = list(gg1,gg2))

object.list=cellchat_control_rux_duv.object.list
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2],
                   edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list)[i]))
}


num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(object.list)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], 
                                               title = names(object.list)[i], 
                                               weight.MinMax = weight.MinMax)+ylim(0,)+xlim(0,5)
}
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
patchwork::wrap_plots(plots = gg)


gg1 <- rankNet(cellchat_control_rux_duv, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked
               = T, do.stat = TRUE,comparison = c(1, 2))
gg2 <- rankNet(cellchat_control_rux_duv, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked
               = F, do.stat = TRUE,comparison = c(1, 2))
gg1 + gg2


gg1 <- rankNet(cellchat_control_rux_duv, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked
               = T, do.stat = TRUE,comparison = c(1, 3))
gg2 <- rankNet(cellchat_control_rux_duv, mode = "comparison", measure = "weight", sources.use = NULL, targets.use = NULL, stacked
               = F, do.stat = TRUE,comparison = c(1, 3))
gg1 + gg2





library(ComplexHeatmap)
#> Loading required package: grid
#> ========================================
#> ComplexHeatmap version 2.10.0
#> Bioconductor page: http://bioconductor.org/packages/ComplexHeatmap/
#> Github page: https://github.com/jokergoo/ComplexHeatmap
#> Documentation: http://jokergoo.github.io/ComplexHeatmap-reference
#> 
#> If you use it in published research, please cite:
#> Gu, Z. Complex heatmaps reveal patterns and correlations in multidimensional 
#>   genomic data. Bioinformatics 2016.
#> 
#> The new InteractiveComplexHeatmap package can directly export static 
#> complex heatmaps into an interactive Shiny app with zero effort. Have a try!
#> 
#> This message can be suppressed by:
#>   suppressPackageStartupMessages(library(ComplexHeatmap))
#> ========================================
i = 1
# combining all the identified signaling pathways from different datasets 
pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i], width = 5, height = 6)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "outgoing", signaling = pathway.union, title = names(object.list)[i+1], width = 5, height = 6)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))

ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i], width = 5, height = 6, color.heatmap = "GnBu")
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "incoming", signaling = pathway.union, title = names(object.list)[i+1], width = 5, height = 6, color.heatmap = "GnBu")
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))

ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], pattern = "all", signaling = pathway.union, title = names(object.list)[i], width = 5, height = 6, color.heatmap = "OrRd")
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "all", signaling = pathway.union, title = names(object.list)[i+1], width = 5, height = 6, color.heatmap = "OrRd")
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))




#Identify dysfunctional signaling by using differential expression
pos.dataset = "Duv"
features.name = paste0(pos.dataset, ".merged")
cellchat <- identifyOverExpressedGenes(cellchat_control_duv, 
                                       group.dataset = "datasets", 
                                       pos.dataset = pos.dataset, 
                                       features.name = features.name, only.pos = FALSE, thresh.pc = 0.3, 
                                       thresh.fc = 0.3,thresh.p = 0.05, group.DE.combined = FALSE)



###Do DEG Analysis using Seurat and feed into pathway analysis
#final_subset@meta.data$celltype_experiment_2<-paste0(final_subset@meta.data$celltype2,"_",final_subset@meta.data$experiment)
#Idents(final_subset)<-final_subset@meta.data$celltype_experiment_2

#DefaultAssay(final_subset)<-"SCT"
#final_subset<-PrepSCTFindMarkers(final_subset)
#CD8_1_Duv_Control_DEG<-FindMarkers(final_subset,
#                                    ident.1="CD8.1_CART_CART19-Ramos-IDC-Duv",
#                                    ident.2="CD8.1_CART_CART19-Ramos-IDC-Cont", 
#                                    min.pct = 0.1,
#                                    logfc.threshold = 0.2,
#                                   max.cells.per.ident=1000)

#DEG_inputlist<- CD8_1_Duv_Control_DEG %>%
#  filter(p_val_adj < 0.05) %>% arrange(-avg_log2FC)



# map the results of differential expression analysis onto the 
#inferred cell-cell communications to easily manage/subset the 
#ligand-receptor pairs of interest
net <- netMappingDEG(cellchat, features.name = features.name, variable.all = TRUE)

#Identify pathways of interest
net %>% filter(source %in% c("pMC1")) %>% arrange(-prob) %>% head()

# extract the ligand-receptor pairs with upregulated ligands in LS
net.up <- subsetCommunication(cellchat, net = net, datasets = "Duv",ligand.logFC = 0.10, receptor.logFC = NULL)
# extract the ligand-receptor pairs with upregulated ligands and upregulated receptors in NL, i.e.,downregulated in LS
net.down <- subsetCommunication(cellchat, net = net, datasets = "Duv",ligand.logFC = -0.10, receptor.logFC = NULL)

gene.up <- extractGeneSubsetFromPair(net.up, cellchat)
gene.down <- extractGeneSubsetFromPair(net.down, cellchat)

###COMPARE SOURCE 1 by ONE
pairLR.use.up = net.up[, "interaction_name", drop = F]
gg1 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.up,  color.use=clustercols,
                        comparison= c(1, 2), 
                        sources.use=4, angle.x = 90, 
                        remove.isolate = T,
                        title.name = paste0("Up-regulated signaling in ", names(object.list)[3]))
#> Comparing communications on a merged object
pairLR.use.down = net.down[, "interaction_name", drop = F]
gg2 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.down, color.use=clustercols,
                        comparison = c(1, 2), 
                        sources.use=4,angle.x = 90, 
                        remove.isolate = T,title.name = paste0("Down-regulated signaling in ", names(object.list)[3]))
#> Comparing communications on a merged object
gg1 + gg2

clustercols=c("#063547",
              "#B9D29D",
              "#24917B",
              "#A6C0C9",
              "#105F7B",
              "#F6915F",
              "#FED376",
              "#973932")

clustercols=c("CD8.1_CART"="#063547",
              "CD8.2_CART"="#B9D29D",
              "CD4_CART"="#24917B",
              "pMC1"="#A6C0C9",
              "pMC2"="#105F7B",
              "pMC3"="#F6915F",
              "pMC4"="#FED376",
              "Ramos"="#973932")




object.list=cellchat_control_rux_duv.object.list
#Focused analysis


pathways.show <- c("CXCL") 
weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[i]))
}

#Focused analysis
pathways.show <- c("IL6") 
weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
par(mfrow = c(1,3), xpd=TRUE)   
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[i]))
}

gg1 <- netVisual_bubble(cellchat_control_rux_duv,  comparison = c(1, 2,3), 
                        angle.x = 90, remove.isolate = T,signaling=c("CCL"))

gg1$data %>% #filter(interaction_name %in% c("CD40LG_CD40")) %>% 
  ggplot(aes(x=source	,y=target,col=prob))+
  facet_grid(interaction_name~dataset)+#geom_text(aes(label=round(avg.exp.scaled, digits = 2),vjust = -0.8,),color="black")+
  #geom_point(aes(size=log(pval)))+theme_bw()+
  geom_point(size=10)+theme_bw()+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5),legend.position = "right")+
  scale_colour_viridis(option="magma",direction = -1)#+ggtitle("IFNG - (IFNGR1+IFNGR2)")


color.use = 

# Chord diagram
par(mfrow = c(1,2), xpd=TRUE)
object=3
netVisual_chord_gene(object.list[[object]], sources.use = c(5), color.use=clustercols,#targets.use = c(5:11), 
                     slot.name = 'net', net = net.up, lab.cex = 0.8, small.gap = 3.5, 
                     title.name = paste0("Up-regulated signaling in ", names(object.list)[object]))
netVisual_chord_gene(object.list[[object]], sources.use = c(5), color.use=clustercols,#targets.use = c(5:11), 
                     slot.name = 'net', 
                     net = net.down, lab.cex = 0.8, small.gap = 3.5, 
                     title.name = paste0("Down-regulated signaling in ", names(object.list)[object]))


groupsofinterest<-subset(final_subset,idents=c("CART19-Ramos-IDC-Cont","CART19-Ramos-IDC-Duv","CART19-Ramos-IDC-Rux"))

table(groupsofinterest@meta.data$celltype_experiment_2)


GOI<-c("CDH2","HLA-DMB","HLA-DRA","PRSS3","CD4","CCL22","CCL19","CXCL11","CXCR3","CCR7","CCR4","IFNG","F2R","IFNGR1","IFNGR2","CSF2","CSF2RA","CSF2RB","CSF1R","MIF","CD99")
Idents(groupsofinterest)<-groupsofinterest@meta.data$experiment
DotPlot(groupsofinterest,
  group.by=c("celltype_experiment_2"),features=GOI,cluster.idents=FALSE)+
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
  scale_colour_viridis(option="plasma") +
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white")))+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+scale_size(range = c(0,12))


GOI<-c("IFNG","CD40LG","CSF2","HLA-DMB","CCL5","CCL22","CCL19","CXCL11","CD99",
       "CDH2","PRSS3","ITGB1")
Idents(groupsofinterest)<-groupsofinterest@meta.data$experiment
a<-DotPlot(groupsofinterest,
        group.by=c("celltype_experiment_2"),features=GOI,cluster.idents=FALSE)+
  geom_point(aes(size=pct.exp), shape = 21, colour="black", stroke=0.5) +
  scale_colour_viridis(option="plasma") +
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill="white")))+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+scale_size(range = c(0,12))

datatoplot = a$data %>% extract(id, into = c("CellType", "Experiment"), "(^.*)_(.*)") 

datatoplot %>% mutate(Experiment=recode(Experiment,'CART19-Ramos-IDC-Cont'='Control','CART19-Ramos-IDC-Duv'='Duvelisib','CART19-Ramos-IDC-Rux'='Ruxolitinib'))%>% 
  ggplot(aes(x=Experiment,y=CellType,col=avg.exp.scaled))+
  facet_grid(.~features.plot)+#geom_text(aes(label=round(avg.exp.scaled, digits = 2),vjust = -0.8,),color="black")+
  geom_point(aes(size=pct.exp))+theme_bw()+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5),legend.position = "bottom")+
  scale_colour_viridis(option="magma",direction = -1)#+ggtitle("Trafficking Markers in T cell Subsets")


#Heatmap showing differential number of interactions or interaction strength
#among different cell populations across two datasets
gg1 <- netVisual_heatmap(cellchat_control_rux_duv,comparison = c(1, 2))+ggtitle("Control vs. Rux")
#> Do heatmap based on a merged object
gg2 <- netVisual_heatmap(cellchat_control_rux_duv, measure = "weight",comparison = c(1, 2))
#> Do heatmap based on a merged object
gg1 + gg2

gg1 <- netVisual_heatmap(cellchat_control_rux_duv,comparison = c(1, 3))+ggtitle("Control vs. Duv")
#> Do heatmap based on a merged object
gg2 <- netVisual_heatmap(cellchat_control_rux_duv, measure = "weight",comparison = c(1, 3))
#> Do heatmap based on a merged object
gg1 + gg2






gg1 <- netVisual_bubble(cellchat_control_rux_duv,  comparison = c(1, 2,3), 
                        angle.x = 90, remove.isolate = T,signaling=c("IFN-II"))

gg1$data %>% #filter(interaction_name %in% c("CD40LG_CD40")) %>% 
  ggplot(aes(x=source	,y=target,col=prob))+
  facet_grid(.~dataset)+#geom_text(aes(label=round(avg.exp.scaled, digits = 2),vjust = -0.8,),color="black")+
  #geom_point(aes(size=log(pval)))+theme_bw()+
  geom_point(size=10)+theme_bw()+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5),legend.position = "right")+
  scale_colour_viridis(option="magma",direction = -1)+ggtitle("IFNG - (IFNGR1+IFNGR2)")


pathways.show <- c("IFN-II") 
weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[i]))
}

pathways.show <- c("IL-6") 
weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], signaling = pathways.show, layout = "circle", edge.weight.max = weight.max[1], edge.width.max = 10, signaling.name = paste(pathways.show, names(object.list)[i]))
}
