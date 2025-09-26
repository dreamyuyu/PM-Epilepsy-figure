### This code was used to generate the figures for the transcriptome-related analyses.
rm(list = ls());gc()
library(GEOquery)
library(GSEABase) 
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(msigdbr)
library(GSVA)
library(pheatmap)
library(tidyverse)
library(limma)
library(edgeR)
library(ggrepel)
library(FactoMineR)
library(ggvenn)
library(factoextra)
library(VennDiagram)
library(tinyarray)
library(GseaVis)
library(ggh4x)
library(ggsci)
library(ggfun)
library(Hmisc)

### Fig S5
exp <- read.delim("data_source/transcriptome/GSE202101_matrix_all_samples.txt.gz" , row.names = 1)
boxplot(exp)

### Fig 3A-D
#### Fig 3A
load("data_source/transcriptome/ep_deg.Rdata")
srgs <- read.csv("data_source/transcriptome/SRG.csv")
list_venne <- list(Epilepsy_up = ep_deg_up , Epilepsy_down = ep_deg_down, Polymyositis = srgs$GeneSymbol )
p1 <- ggvenn(
  data = list_venne,         
  columns = NULL,          
  show_elements = F,      
  label_sep = ",",         
  show_percentage = F,     
  digits = 1,             
  fill_color = c("#E41A1C", "#1E90FF", "#FF8C00" , "lightgreen"), 
  fill_alpha = 0.7,        
  stroke_color = "black",   
  stroke_alpha = 0.5,       
  stroke_size = 0.5,        
  stroke_linetype = "solid", 
  set_name_color = "black", 
  set_name_size = 6,       
  text_color = "black",     
  text_size = 4             
)
p1

#### Fig 3B
deg <- read.csv("data_source/transcriptome/deg.csv",row.names = 1)
p <- ggplot(data = deg , aes(x = logFC, y = -log10(P.Value))) +
  geom_point(aes(color = change), alpha = 0.6, shape = 16, size = 1) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = c(-0.585,0.585), linetype = "dashed") +
  scale_color_manual(values = c("UP" = "#ffad73", "DOWN" = "#26b3ff", "NOT" = "grey"),
                     labels = c('DOWN', 'NOT', "UP")) +
  scale_x_continuous(breaks = c(seq(-4, 4, 2)), limits = c(-4, 4)) +
  labs(x = "log2FoldChange", y = "-log10(padj)", colour = "Expression change") +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  theme_bw() +
  theme(panel.border = element_rect(colour = "black", fill = NA, size = 0.5),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        plot.background = element_blank(),
        axis.title = element_text(face = "bold", color = "black", size = 10),
        axis.text = element_text(color = "black", size = 9, face = "bold"),
        legend.background = element_blank(),
        legend.title = element_text(face = "bold", color = "black", size = 8),
        legend.text = element_text(face = "bold", color = "black", size = 7),
        legend.spacing.x = unit(0, "cm"),
        legend.position = c(0.88, 0.89) )
p
gene <- read.table("data_source/transcriptome/interact.csv" , header = T)
imgs <- gene$x
for_label <- deg %>% filter(deg$symbol %in% imgs)
p1 <- p +  geom_point(size = 2, shape = 21, data = for_label,fill = "red") +ggrepel::geom_label_repel(aes(label = symbol),data = for_label,    color="black"  )
p1

#### Fig 3C
KEGG_result <- read.csv("data_source/transcriptome/KEGG_result.csv",row.names = 1)
KEGG_top20 <- KEGG_result[1:20,]
KEGG_top20$pathway <- factor(KEGG_top20$Description, levels = rev(KEGG_top20$Description))
mytheme <- theme(axis.title = element_text(size = 13),
                 axis.text = element_text(size = 11),
                 plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
                 legend.title = element_text(size = 13),
                 legend.text = element_text(size = 11)) 
p <- ggplot(data = KEGG_top20,
            aes(x = -log10(p.adjust), y = pathway, fill = Count)) +
  geom_bar(stat = "identity",width = 0.8) +
  scale_fill_distiller(palette = "Blues", direction = 1) +
  labs(x = "-log10(p.adjust)",
       y = "pathway",
       title = "KEGG enrichment barplot") +
  theme_bw() +
  mytheme
p

#### Fig 3D
eG <- read.csv("data_source/transcriptome/GO_result.csv",row.names = 1)
GO_top10 <- eG %>%
  dplyr::group_by(ONTOLOGY) %>%
  dplyr::arrange(p.adjust) %>%
  dplyr::slice(1:10) %>%
  dplyr::ungroup()

GO_top10$Description <- str_wrap(GO_top10$Description,45)
plot_df <- rbind(GO_top10) %>%
  dplyr::mutate(ONTOLOGY = factor(ONTOLOGY, levels = rev(c("BP", "CC", "MF")), ordered = T)) %>%
  dplyr::arrange(ONTOLOGY, desc(Count)) %>%
  dplyr::mutate(Description = factor(Description, levels = rev(Description), ordered = T))

plot1 <- plot_df %>%
  ggplot() + 
  geom_point(data = plot_df %>% dplyr::filter(ONTOLOGY == "CC"),
             aes(x = Count, y = interaction(Description, ONTOLOGY), fill = p.adjust, size = Count), shape = 21) + 
  scale_fill_gradient(low = "#fdd49e", high = "#d7301f", name = "CC p.adjust") + 
  ggnewscale::new_scale_fill() +
  geom_point(data = plot_df %>% dplyr::filter(ONTOLOGY == "BP"),
             aes(x = Count, y = interaction(Description, ONTOLOGY), fill = p.adjust, size = Count), shape = 21) + 
  scale_fill_gradient(low = "#8c96c6", high = "#8c6bb1",  name = "BP p.adjust") + 
  ggnewscale::new_scale_fill() + 
  geom_point(data = plot_df %>% dplyr::filter(ONTOLOGY == "MF"),
             aes(x = Count, y = interaction(Description, ONTOLOGY), fill = p.adjust, size = Count), shape = 21) + 
  scale_fill_gradient(low = "#a6bddb", high = "#0570b0", name = "MF p.adjust") +
  guides(y = "axis_nested",
         y.sec = guide_axis_manual(breaks = 1:27,
                                   labels = plot_df$Description)
         ,size = guide_legend(order = 1)
  ) +
  ggtitle(label = "GO annotation") + 
  labs(x = "Count", y = "Description") + 
  scale_size(range = c(4,7),
             guide = guide_legend(override.aes = list(fill = "#000000"))) + 
  theme_bw() + 
  theme(
    ggh4x.axis.nestline.y = element_line(size = 3, color = c( "#f46d43","#9e9ac8", "#90AED3")),
    ggh4x.axis.nesttext.y = element_text(colour = c( "#f46d43","#9e9ac8", "#90AED3")),
    legend.background = element_roundrect(color = "#969696"),
    panel.border = element_rect(size = 0.5),
    plot.margin = margin(t = 1, r = 1, b = 1, l = 1, unit = "cm"),
    axis.text = element_text(color = "#000000", size = 11),
    axis.text.y = element_text(color = rep(c( "#fc4e2a","#88419d","#225ea8"  ), each = 10)),
    axis.text.y.left = element_blank(),
    axis.ticks.length.y.left = unit(10, "pt"),
    axis.ticks.y.left = element_line(color = NA),
    axis.title = element_text(color = "#000000", size = 15),
    plot.title = element_text(color = "#000000", size = 20, hjust = 0.5)
  ) + 
  coord_cartesian(clip = "off") + 
  annotation_custom(grob = roundrectGrob(r = unit(0.2, "snpc"),
                                         gp = gpar(col = "#969696", lwd = 1.5)),
                    xmin = unit(3, "native"),
                    xmax = unit(15, "native"),
                    ymin = unit(40.85, "native"),
                    ymax = unit(42.25, "native"))



plot1

#### Fig 4A-D
rm(list = ls())
library(tidyverse)
library(GEOquery)
library(edgeR)
library(ggpubr)

exp <- read.csv("data_source/transcriptome/GSE99577_exp.csv",row.names = 1)
dat <- log2(cpm(exp1)+1)
gene <- c("Ier3","Tnf","Gpank1","Atf6b")
table(gene %in% rownames(exp1))
exp2 <- dat[rownames(dat) %in% gene,]
exp2 <- t(exp2) %>% as.data.frame()
exp2$time <- pd$`time:ch1`
exp2$treatment <- pd$`treatment:ch1`
unique(exp2$time)
exp2$time <- factor(exp2$time,levels = c("6 hours","1 day","2 days" ,"4 days" ,"6 days" ,"12 days"))
p <- ggplot(exp2,aes(x = time,y = Ier3,fill = treatment))+
  geom_boxplot()+
  scale_fill_manual(values = c("#E6846D","#8DCDD5"))+ 
  stat_compare_means(aes(group = treatment),
                     method = "wilcox.test",label = "p.signif")+
  labs(y = "expression(log2(CPM + 1)",
       x = "time",
       title = "IER3")+
  theme_bw()+ 
  theme(panel.grid = element_blank(),
        axis.ticks.length.x = unit(0.2, "cm"),
        axis.ticks.length.y = unit(0.15, "cm"),
        axis.line = element_line(color = "black"),
        axis.text = element_text(size = 12,color = "black"),
        axis.title.x = element_text(size = 20, face = "bold", color = "black"),
        axis.title.y = element_text(size = 20, face = "bold", color = "black"),
        plot.title    = element_text(hjust = 0.5, size = 25, face = "bold", color = "black"))

p
p <- ggplot(exp2,aes(x = time,y = Tnf,fill = treatment))+
  geom_boxplot()+
  scale_fill_manual(values = c("#E6846D","#8DCDD5"))+ 
  stat_compare_means(aes(group = treatment),
                     method = "wilcox.test",label = "p.signif")+
  labs(y = "expression(log2(CPM + 1)",
       x = "time",
       title = "TNF")+
  theme_bw()+  
  theme(panel.grid = element_blank(),
        axis.ticks.length.x = unit(0.2, "cm"),
        axis.ticks.length.y = unit(0.15, "cm"),
        axis.line = element_line(color = "black"),
        axis.text = element_text(size = 12,color = "black"),
        axis.title.x = element_text(size = 20, face = "bold", color = "black"),
        axis.title.y = element_text(size = 20, face = "bold", color = "black"),
        plot.title    = element_text(hjust = 0.5, size = 25, face = "bold", color = "black"))

p
p <- ggplot(exp2,aes(x = time,y = Gpank1,fill = treatment))+
  geom_boxplot()+
  scale_fill_manual(values = c("#E6846D","#8DCDD5"))+ 
  stat_compare_means(aes(group = treatment),
                     method = "wilcox.test",label = "p.signif")+
  labs(y = "expression(log2(CPM + 1)",
       x = "time",
       title = "GPANK1")+
  theme_bw()+ 
  theme(panel.grid = element_blank(),
        axis.ticks.length.x = unit(0.2, "cm"),
        axis.ticks.length.y = unit(0.15, "cm"),
        axis.line = element_line(color = "black"),
        axis.text = element_text(size = 12,color = "black"),
        axis.title.x = element_text(size = 20, face = "bold", color = "black"),
        axis.title.y = element_text(size = 20, face = "bold", color = "black"),
        plot.title    = element_text(hjust = 0.5, size = 25, face = "bold", color = "black"))

p
p <- ggplot(exp2,aes(x = time,y = Atf6b,fill = treatment))+
  geom_boxplot()+
  scale_fill_manual(values = c("#E6846D","#8DCDD5"))+ 
  stat_compare_means(aes(group = treatment),
                     method = "wilcox.test",label = "p.signif")+
  labs(y = "expression(log2(CPM + 1)",
       x = "time",
       title = "ATF6B")+
  theme_bw()+ 
  theme(panel.grid = element_blank(),
        axis.ticks.length.x = unit(0.2, "cm"),
        axis.ticks.length.y = unit(0.15, "cm"),
        axis.line = element_line(color = "black"),
        axis.text = element_text(size = 12,color = "black"),
        axis.title.x = element_text(size = 20, face = "bold", color = "black"),
        axis.title.y = element_text(size = 20, face = "bold", color = "black"),
        plot.title    = element_text(hjust = 0.5, size = 25, face = "bold", color = "black"))

p

#### Fig 5A-D
##### IER3
deg <- read.csv("data_source/transcriptome/IER3_deg.csv",row.names = 1)
output <- bitr(rownames(deg),
               fromType = 'SYMBOL',
               toType = 'ENTREZID',
               OrgDb = 'org.Hs.eg.db')
deg = merge(deg,output,by.x = "row.names",by.y = "SYMBOL")
ge = deg$logFC 
names(ge) = deg$Row.names
ge = sort(ge,decreasing = T)
head(ge)
msigdbr_show_species()
a <- msigdbr_collections()
geneset <- msigdbr(species = "Homo sapiens",category = "H") %>%
  dplyr::select(gs_name,gene_symbol)
geneset[1:4,]

geneset$gs_name = geneset$gs_name %>%
  str_split("_",simplify = T,n = 2)%>%
  .[,2]%>%
  str_replace_all("_"," ") %>% 
  str_to_sentence()
em <- GSEA(ge, TERM2GENE = geneset)
ID=rownames(em@result)[1:5]
p <- gseaNb(object = em,geneSetID = ID,subPlot = 2,curveCol = ggsci::pal_npg()(9),nesDigit = 1)
p

##### TNF
deg <- read.csv("data_source/transcriptome/TNF_deg.csv",row.names = 1)
output <- bitr(rownames(deg),
               fromType = 'SYMBOL',
               toType = 'ENTREZID',
               OrgDb = 'org.Hs.eg.db')
deg = merge(deg,output,by.x = "row.names",by.y = "SYMBOL")

ge = deg$logFC 
names(ge) = deg$Row.names
ge = sort(ge,decreasing = T)
head(ge)

msigdbr_show_species()
geneset <- msigdbr(species = "Homo sapiens",category = "H") %>%
  dplyr::select(gs_name,gene_symbol)
geneset[1:4,]

geneset$gs_name = geneset$gs_name %>%
  str_split("_",simplify = T,n = 2)%>%
  .[,2]%>%
  str_replace_all("_"," ") %>% 
  str_to_sentence()
em <- GSEA(ge, TERM2GENE = geneset)
ID=rownames(em@result)[1:5]
p <- gseaNb(object = em,geneSetID = ID,subPlot = 2,curveCol = ggsci::pal_npg()(9),nesDigit = 1)
p

##### GPANK1
deg <- read.csv("data_source/transcriptome/GPANK1_deg.csv",row.names = 1)
output <- bitr(rownames(deg),
               fromType = 'SYMBOL',
               toType = 'ENTREZID',
               OrgDb = 'org.Hs.eg.db')
deg = merge(deg,output,by.x = "row.names",by.y = "SYMBOL")

ge = deg$logFC 
names(ge) = deg$Row.names
ge = sort(ge,decreasing = T)
head(ge)

msigdbr_show_species()
geneset <- msigdbr(species = "Homo sapiens",category = "H") %>%
  dplyr::select(gs_name,gene_symbol)
geneset[1:4,]

geneset$gs_name = geneset$gs_name %>%
  str_split("_",simplify = T,n = 2)%>%
  .[,2]%>%
  str_replace_all("_"," ") %>% 
  str_to_sentence()
em <- GSEA(ge, TERM2GENE = geneset)

ID=rownames(em@result)[1:5]
p <- gseaNb(object = em,geneSetID = ID,subPlot = 2,curveCol = ggsci::pal_npg()(9),nesDigit = 1)
p

#### ATF6B
deg <- read.csv("data_source/transcriptome/ATF6B_deg.csv",row.names = 1)
output <- bitr(rownames(deg),
               fromType = 'SYMBOL',
               toType = 'ENTREZID',
               OrgDb = 'org.Hs.eg.db')
deg = merge(deg,output,by.x = "row.names",by.y = "SYMBOL")

ge = deg$logFC
names(ge) = deg$Row.names
ge = sort(ge,decreasing = T)
head(ge)

msigdbr_show_species()
geneset <- msigdbr(species = "Homo sapiens",category = "H") %>%
  dplyr::select(gs_name,gene_symbol)
geneset[1:4,]

geneset$gs_name = geneset$gs_name %>%
  str_split("_",simplify = T,n = 2)%>%
  .[,2]%>%
  str_replace_all("_"," ") %>% 
  str_to_sentence()
em <- GSEA(ge, TERM2GENE = geneset)

ID=rownames(em@result)[1:5]
p <- gseaNb(object = em,geneSetID = ID,subPlot = 2,curveCol = ggsci::pal_npg()(9),nesDigit = 1)
p

### Fig 6A-B
##### boxplot
gsva <- read.csv("data_source/transcriptome/GSE202101_immunegsva.csv")
re <- t(gsva)
dat <- re %>% 
  as.data.frame() %>%
  rownames_to_column("Sample") %>% 
  mutate(group = group) %>% 
  gather(key = Cell_type,value = Proportion,-Sample,-group) %>% 
  arrange(group)

p1 <- draw_boxplot(t(re),factor(group),
                   drop = F,method = "wilcox.test",color = c("#26b3ff","#ffad73"))+
  labs(x = "Cell Type", y = "Fraction")+
  theme(axis.text.x = element_text(vjust = 1,hjust = 1,angle = 80))
p1
##### genes-immune
gsva <- read.csv("data_source/transcriptome/GSE202101_immunegsva.csv")
re <- t(gsva1)
nrow(re)
imgs = read.table("data_source/transcriptome/interact.csv" ,header = T)
imgs <- imgs[,1]
table(imgs %in% rownames(exp))
dat = rbind(t(re),expr[imgs,])
corheatmap1 <- function (exp, x, y, color = c("#2fa1dd", "white", "#f87669")) 
{
  x = unique(x)
  y = unique(y)
  y = setdiff(y, x)
  da = t(exp[c(x, y), ])
  m = rcorr(da,type=c("spearman"))$r[1:length(x), (ncol(da) - length(y) + 1):ncol(da)]
  p = rcorr(da,type=c("spearman"))$P[1:length(x), (ncol(da) - length(y) + 1):ncol(da)]
  tmp = matrix(case_when(as.logical(p <= 1e-04) ~ "****", 
                         as.logical(p <= 0.001) ~ "***", as.logical(p <= 0.01) ~ 
                           "**", as.logical(p <= 0.05) ~ "*", T ~ ""), nrow = nrow(p))
  pheatmap(t(m), display_numbers = t(tmp), angle_col = ifelse(length(x) > 
                                                                10, 45, 0), color = (grDevices::colorRampPalette(color))(100), 
           border_color = "white", width = 7, height = 9.1, treeheight_col = 0, 
           treeheight_row = 0)}
p2 <- corheatmap1(dat,imgs,colnames(re))

