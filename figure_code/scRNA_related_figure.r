### This code was used to generate the figures for single-cell transcriptome analyses.
#### The raw data can be downloaded from the GEO database(GSE190452)
rm(list = ls());gc()
library(Seurat)
library(tidyverse)
library(AUCell)
library(presto)
library(harmony)
library(ggsci)
library(ggpubr)
library(patchwork)
library(fromto)
library(RColorBrewer)
library(limma)
library(GSVA)
library(msigdbr)
library(GSEABase)
library(ggalluvial)

dir="input/input/"
samples=list.files( path = dir )
samples 
sceList = lapply(samples,function(pro){ 
  # pro=samples[1] 
  print(pro)  
  tmp = Read10X(file.path(dir,pro )) 
  sce =CreateSeuratObject(counts =  tmp ,
                          project =  pro  ,
                          min.cells = 3,
                          min.features = 200 )
  return(sce)
}) 
origin_cell_count <- do.call(rbind,lapply(sceList, dim))
sce.all <- merge(x=sceList[[1]],
                 y=sceList[ -1 ],
                 add.cell.ids = samples  ) 
names(sce.all@assays$RNA@layers)
sce.all <- JoinLayers(sce.all)
table(sce.all$orig.ident)
sce.all[["percent.mt"]] <- PercentageFeatureSet(sce.all,pattern = "^MT-")
p1 <- VlnPlot(sce.all,features = c("nFeature_RNA","nCount_RNA","percent.mt"),group.by = "orig.ident",pt.size = 0)
p2 <- FeatureScatter(sce.all,feature1 = "nCount_RNA",feature2 = "nFeature_RNA")
p3 <- FeatureScatter(sce.all,feature1 = "nCount_RNA",feature2 = "percent.mt")
p1 
p <- p2+p3
p
sce.all <- subset(sce.all,
                  subset = nFeature_RNA > 300 & nFeature_RNA < 7000 &
                    percent.mt < 10&
                    nCount_RNA <quantile(nCount_RNA,0.97)&
                    nCount_RNA >1000)
#### Fig S5A
p1 <- VlnPlot(sce.all,features = c("nFeature_RNA","nCount_RNA","percent.mt"),group.by = "orig.ident",pt.size = 0)
p1 
sce.all <- NormalizeData(sce.all) %>% 
  FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%
  ScaleData() %>% 
  RunPCA(npcs = 30, verbose = T) 
p <- DimPlot(sce.all,reduction = "pca",group.by = "orig.ident")  
p
ElbowPlot(sce.all,ndims = 30 ,reduction = "pca")
top20 <- head(VariableFeatures(sce.all), 20)
top20
#### Fig S5B
p1 <- VariableFeaturePlot(sce.all)
p2 <- LabelPoints(plot = p1, points = top20, repel = TRUE, size=3)
p2
sce.all  <- RunHarmony(sce.all, group.by.vars = "orig.ident")
sce.all@reductions[["harmony"]][[1:5,1:5]]
DimPlot(sce.all,reduction = "harmony",group.by = "orig.ident")
ElbowPlot(sce.all,reduction = "harmony",ndims = 30)
sce.all <- FindNeighbors(sce.all,reduction = "harmony",dims = 1:20)
sce.all <- FindClusters(sce.all ,resolution = 0.8)
sce.all <- RunUMAP(sce.all,dims = 1:20,reduction = "harmony")
DimPlot(sce.all,reduction = "umap",label = T)
markers <- FindAllMarkers(sce.all, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
top20 <- markers %>% group_by(cluster) %>% top_n(n = 20, wt = avg_log2FC)
celltype=data.frame(ClusterID=0:30,celltype='unkown')
celltype[celltype$ClusterID %in% c(2,4,9,10,12,17,18,24),2]='Excitatory neurons'
celltype[celltype$ClusterID %in% c(0,1),2]='Oligodendrocytes'
celltype[celltype$ClusterID %in% c(6,13,15,20,21,22,25,29,30),2]='Astrocytes'
celltype[celltype$ClusterID %in% c(7,8,11,14),2]='Inhibitory neurons'
celltype[celltype$ClusterID %in% c(3,16,23),2]='Microglial cells'
celltype[celltype$ClusterID %in% c(5,26,28),2]='Oligodendrocyte-progenitor cells'
celltype[celltype$ClusterID %in% c(27),2]='T cells'
celltype[celltype$ClusterID %in% c(19),2]='Endothelial cells'
celltype
table(celltype$celltype)
sce.all@meta.data$celltype = "NA"
for(i in 1:nrow(celltype)){sce.all@meta.data[which(sce.all@meta.data$seurat_clusters == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]}
DimPlot(sce.all,reduction = "umap",label = F,group.by = "celltype")
sce.all$group <- ifelse(str_detect(sce.all$orig.ident,"Normal"),"Normal","TLE")
sce.all$group_celltype <- paste(sce.all$group,sce.all$celltype,sep = "-")

#### Fig S5C
DimPlot(sce.all, group.by = c("celltype"),reduction = "umap",alpha = 1)
umap = sce.all@reductions$umap@cell.embeddings %>%  
  as.data.frame() %>% 
  cbind(cell_type = sce.all@meta.data$seurat_clusters) 
head(umap)
colors<-c('#4b6aa8','#3ca0cf','#c376a7','#ad98c3','#cea5c7',
          '#53738c','#a5a9b0','#a78982','#696a6c','#92699e',
          '#d69971','#df5734','#6c408e','#ac6894','#d4c2db',
          '#537eb7','#83ab8e','#ece399','#405993','#cc7f73',
          '#b95055','#d5bb72','#bc9a7f','#e0cfda','#d8a0c0',
          '#e6b884','#b05545','#d69a55','#64a776','#cbdaa9',
          '#efd2c9','#da6f6d','#ebb1a4','#a44e89','#a9c2cb',
          '#b85292','#6d6fa0','#8d689d','#c8c7e1','#d25774',
          '#c49abc','#927c9a','#3674a2','#9f8d89','#72567a',
          '#63a3b8','#c4daec','#61bada','#b7deea','#e29eaf',
          '#4490c4','#e6e2a3','#de8b36','#c4612f','#9a70a8',
          '#76a2be','#408444','#c6adb0','#9d3b62','#2d3462')

print(colors)
p <- ggplot(umap,aes(x= umap_1 , y = umap_2 ,color = cell_type)) +  geom_point(size = 0.1 , alpha =0.3 )  +  scale_color_manual(values = colors)
p2 <- p  +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.border = element_blank(), 
        axis.title = element_blank(), 
        axis.text = element_blank(), 
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'white'), 
        plot.background=element_rect(fill="white"))
p2
p3 <- p2 +         
  theme(
    legend.title = element_blank(),
    legend.key=element_rect(fill='white'), 
    legend.text = element_text(size=8),
    legend.key.size=unit(0.5,'cm') ) +
  guides(color = guide_legend(override.aes = list(size=3.5,alpha = 1)))
p3
p4 <- p3 + 
  geom_segment(aes(x = min(umap$umap_1) , y = min(umap$umap_2) ,
                   xend = min(umap$umap_1) +3, yend = min(umap$umap_2) ),
               colour = "black", size=1,arrow = arrow(length = unit(0.3,"cm")))+ 
  geom_segment(aes(x = min(umap$umap_1)  , y = min(umap$umap_2)  ,
                   xend = min(umap$umap_1) , yend = min(umap$umap_2) + 3),
               colour = "black", size=1,arrow = arrow(length = unit(0.3,"cm"))) +
  annotate("text", x = min(umap$umap_1) +1.5, y = min(umap$umap_2) -1, label = "UMAP_1",
           color="black",size = 4, fontface="bold" ) + 
  annotate("text", x = min(umap$umap_1) -1, y = min(umap$umap_2) + 1.5, label = "UMAP_2",
           color="black",size = 4, fontface="bold" ,angle=90) 
p4

#### Fig S5D
markers <- c("FLT1","VWF","CD96","SKAP1","AQP4","GFAP","P2RY12","CX3CR1","SLC17A7","CAMK2A","GAD1","GAD2","MOBP","MBP","VCAN","LHFPL3")
Idents(sce.all) <- sce.all$celltype
p <- DotPlot(sce.all,features = markers)+RotatedAxis()
dat <- p$data
p <- ggplot(dat, aes(features.plot, id,size=pct.exp, fill=avg.exp.scaled)) + 
  geom_point(shape = 21, colour="black", stroke=0.5) +
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill=NA))) + 
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(fill = NA),
    panel.grid.major.x = element_line(color = "grey80"),
    panel.grid.major.y = element_line(color = "grey80"),
    axis.title = element_blank(),
    axis.text.y = element_text(color='black',size=12),
    axis.text.x = element_text(color='black',size=12, angle = 90, hjust = 1, vjust = 0.5))+
  scale_fill_gradientn(colours = c('#5749a0', '#0f7ab0', '#00bbb1',
                                   '#bef0b0', '#fdf4af', '#f9b64b',
                                   '#ec840e', '#ca443d', '#a51a49'))
p

#### Fig 7A
DimPlot(sce.all, group.by = c("celltype"),reduction = "umap",alpha = 1)
umap = sce.all@reductions$umap@cell.embeddings %>%  
  as.data.frame() %>% 
  cbind(cell_type = sce.all@meta.data$celltype) 
head(umap)

colors<-c('#4b6aa8','#3ca0cf','#c376a7','#ad98c3','#cea5c7',
          '#53738c','#a5a9b0','#a78982','#696a6c','#92699e',
          '#d69971','#df5734','#6c408e','#ac6894','#d4c2db',
          '#537eb7','#83ab8e','#ece399','#405993','#cc7f73',
          '#b95055','#d5bb72','#bc9a7f','#e0cfda','#d8a0c0',
          '#e6b884','#b05545','#d69a55','#64a776','#cbdaa9',
          '#efd2c9','#da6f6d','#ebb1a4','#a44e89','#a9c2cb',
          '#b85292','#6d6fa0','#8d689d','#c8c7e1','#d25774',
          '#c49abc','#927c9a','#3674a2','#9f8d89','#72567a',
          '#63a3b8','#c4daec','#61bada','#b7deea','#e29eaf',
          '#4490c4','#e6e2a3','#de8b36','#c4612f','#9a70a8',
          '#76a2be','#408444','#c6adb0','#9d3b62','#2d3462')

print(colors)
p <- ggplot(umap,aes(x= umap_1 , y = umap_2 ,color = cell_type)) +  geom_point(size = 0.1 , alpha =0.3 )  +  scale_color_manual(values = colors)
p2 <- p  +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.border = element_blank(), 
        axis.title = element_blank(),  
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        panel.background = element_rect(fill = 'white'), 
        plot.background=element_rect(fill="white"))
p2
p3 <- p2 +         
  theme(
    legend.title = element_blank(), 
    legend.key=element_rect(fill='white'), #
    legend.text = element_text(size=10), 
    legend.key.size=unit(1,'cm') ) +  
  guides(color = guide_legend(override.aes = list(size=5,alpha = 1))) 
p3
p4 <- p3 + 
  geom_segment(aes(x = min(umap$umap_1) , y = min(umap$umap_2) ,
                   xend = min(umap$umap_1) +3, yend = min(umap$umap_2) ),
               colour = "black", size=1,arrow = arrow(length = unit(0.3,"cm")))+ 
  geom_segment(aes(x = min(umap$umap_1)  , y = min(umap$umap_2)  ,
                   xend = min(umap$umap_1) , yend = min(umap$umap_2) + 3),
               colour = "black", size=1,arrow = arrow(length = unit(0.3,"cm"))) +
  annotate("text", x = min(umap$umap_1) +1.5, y = min(umap$umap_2) -1, label = "UMAP_1",
           color="black",size = 4, fontface="bold" ) + 
  annotate("text", x = min(umap$umap_1) -1, y = min(umap$umap_2) + 1.5, label = "UMAP_2",
           color="black",size = 4, fontface="bold" ,angle=90) 
p4

#### Fig 7B
Idents(sce.all) <- sce.all$celltype
table(Idents(sce.all),sce.all$group)
colors <- c('#53738c','#a5a9b0','#ad98c3','#c376a7','#cea5c7','#4b6aa8','#a78982','#3ca0cf'
)
Cellratio<-prop.table(table(Idents(sce.all),sce.all$group),margin=2)
Cellratio<-as.data.frame(Cellratio)
colnames(Cellratio)<-c("celltype","group","ratio") 
Cellratio$sample<-factor(Cellratio$group,levels=c("Normal","TLE"))
library(ggplot2)
library(ggalluvial)
p<-ggplot(Cellratio,aes(x=group,y=ratio,fill=celltype,stratum=celltype,alluvium=celltype))+
  geom_col(width=0.4,color=NA)+
  geom_flow(width=0.4,alpha=0.2,knot.pos=0)+
  scale_fill_manual(values=colors)+
  theme_classic()+
  theme(panel.border=element_rect(fill=NA,color="black",size=0.5,linetype="solid"))
p

geneSets <- read.table("data_source/scRNA/gene.txt")
geneSets <- list(geneSets = geneSets$V1)
exprMatrix <-  sce.all@assays$RNA$data
cells_rankings <- AUCell_buildRankings(exprMatrix)
cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings)
set.seed(333)
cells_assignment <- AUCell_exploreThresholds(cells_AUC, plotHist=TRUE, assign=TRUE) 
auc_thr = cells_assignment$geneSets$aucThr$selected
auc_thr
a = as.numeric(getAUC(cells_AUC))
sce.all$auc_score = a
dat <- sce.all@meta.data
#### Fig 7C
p <- ggplot(dat, aes(x=celltype, y=auc_score,fill = celltype)) +
  geom_boxplot(aes(fill=celltype),outlier.shape = NA,
               alpha=0.8)+ 
  scale_fill_manual(values = brewer.pal(n = 12, name = "Blues"))+  
  labs(x = "celltype", y ="auc_score" ,size = 14)+
  scale_y_continuous(limits = c(0,0.2),
                     breaks = seq(0, 0.2, by = 0.05))+
  theme_bw()+  
  theme(panel.grid = element_blank(),
        axis.ticks.length.x = unit(0.2, "cm"),
        axis.ticks.length.y = unit(0.15, "cm"),
        axis.line = element_line(color = "black"),
        axis.text = element_text(size = 12,color = "black"),
        legend.position = "none")+
  RotatedAxis()
p
#### Fig 7D
p <- ggplot(dat, aes(x=celltype, y=auc_score,fill = group)) +
  geom_boxplot(aes(fill=group),outlier.shape = NA,
               alpha=0.8)+ 
  scale_fill_manual(values = c("#E6846D","#8DCDD5"))+  
  labs(x = "celltype", y ="auc_score" ,size = 14)+
  scale_y_continuous(limits = c(0,0.2),
                     breaks = seq(0, 0.2, by = 0.05))+
  stat_compare_means(aes(group = group),
                     label = "p.signif",
                     method="wilcox.test")+
  theme_bw()+  
  theme(panel.grid = element_blank(),
        axis.ticks.length.x = unit(0.2, "cm"),
        axis.ticks.length.y = unit(0.15, "cm"),
        axis.line = element_line(color = "black"),
        axis.text = element_text(size = 12,color = "black"),
        legend.position = "none")+
  RotatedAxis()
p

#### Fig 7E
DimPlot(sce.all)
DefaultAssay(sce.all)="RNA" 
p <- DotPlot(sce.all,features = c("TNF","ATF6B","IER3","GPANK1"))
dat <- p$data
p <- ggplot(dat, aes(features.plot, id,size=pct.exp, fill=avg.exp.scaled)) + 
  geom_point(shape = 21, colour="black", stroke=0.5) +
  guides(size=guide_legend(override.aes=list(shape=21, colour="black", fill=NA))) + 
  theme(
    panel.background = element_blank(),
    panel.border = element_rect(fill = NA),
    panel.grid.major.x = element_line(color = "grey80"),
    panel.grid.major.y = element_line(color = "grey80"),
    axis.title = element_blank(),
    axis.text.y = element_text(color='black',size=12),
    axis.text.x = element_text(color='black',size=12, angle = 90, hjust = 1, vjust = 0.5))+
  scale_fill_gradientn(colours = c('#5749a0', '#0f7ab0', '#00bbb1',
                                   '#bef0b0', '#fdf4af', '#f9b64b',
                                   '#ec840e', '#ca443d', '#a51a49'))
p

#### Fig 7F
rm(list = ls());gc()
library(tidyverse)
library(pheatmap)
p <- read.csv("data_source/scRNA/GSVA/p.csv",header = T,row.names = 1)
a <- read.csv("data_source/scRNA/GSVA/deg.csv",header = T,row.names = 1,check.names = F)
a <- a[,-3]

color = c("#CDDBDF", "#FF7B4D")
tmp = matrix(case_when(as.logical(p <= 1e-04) ~ "****", 
                       as.logical(p <= 0.001) ~ "***", as.logical(p <= 0.01) ~ 
                         "**", as.logical(p <= 0.05) ~ "*", T ~ ""), nrow = nrow(p))
tmp <- ifelse(a == "2",tmp," ")

annotation_col <- data.frame(CellType=c("Astrocytes","Endothelial cells","Excitatory neurons","Inhibitory neurons","Microglial cells","Oligodendrocyte-progenitor cells","Oligodenrocytes","T cells"))
rownames(annotation_col) <- colnames(a)
colnames(a)

p <- pheatmap(as.matrix(a),
              border_color="white",
              number_color="white",
              legend_breaks = c(-8,8),
              cluster_rows=T,
              cluster_cols=T,
              color= color,
              display_numbers= tmp,
              show_rownames=T,
              annotation_col = annotation_col,
              show_colnames = F,
              legend = F
)


