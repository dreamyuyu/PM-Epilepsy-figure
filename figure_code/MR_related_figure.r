### This code was used to generate the figures presenting the Mendelian Randomization (MR) analysis results.
rm(list = ls());gc()
library(tidyverse)
library(forestploter)
library(TwoSampleMR)
source("figure_code/pl_scatter.r")
source("figure_code/pl_forest.r")
source("figure_code/pl_funnel.r")
source("figure_code/pl_snp.r")

### Fig.2A
mr_data <- read.csv("data_source/mr0.csv" , fill = T,check.names = F)
mr_data[,11] <-  "                                "
colnames(mr_data)[colnames(mr_data) == "V11"] <- " "
mr_data[c(2:7,9:14),3] <- mr_data[2,2]
tm <- forest_theme(
  base_size = 10,
  ci_pch = 21, 
  ci_col = "#3e70ad",
  ci_fill = "#3e70ad",
  ci_alpha = 1,
  ci_lty = 1,
  ci_lwd = 3.5,
  ci_Theight = 0.3,
  refline_lwd = 2,
  refline_lty = "dashed",
  refline_col = "red",
  vertline_lwd = 2,
  vertline_lty = "dashed",
  vertline_col = "red",
  footnote_cex = 1,
  footnote_fontface = "italic",
  footnote_col = "blue4"
)
p <- forest(mr_data[,c(1:5,11,6:7)],   
            est = mr_data$OR,          
            lower = mr_data$lower.95,  
            upper = mr_data$upper.95,  
            sizes = mr_data$se,        
            ci_column = 6,            
            ref_line = 1,             
            arrow_lab = c("protective factor", "risk factor"),  
            xlim = c(0.75,1.25),          
            ticks_at = c(0.75,1,1.25),  
            theme = tm)  
p
### Fig.2B
mr_data <- read.csv("data_source/mr1.csv" , fill = T,check.names = F)
mr_data[,11] <-  "                                "
colnames(mr_data)[colnames(mr_data) == "V11"] <- " "
mr_data[c(2:7,9:14),3] <- mr_data[2,2]
p1 <- forest(mr_data[,c(1:5,11,6:7)],   
            est = mr_data$OR,          
            lower = mr_data$lower.95,  
            upper = mr_data$upper.95,  
            sizes = mr_data$se,        
            ci_column = 6,            
            ref_line = 1,             
            arrow_lab = c("protective factor", "risk factor"),  
            xlim = c(0,5),          
            ticks_at = c(0,1,2,3,4,5),  
            theme = tm,
            cex = 1.5,
            footnote = "P<0.05 was considered statistically significant")  
p1

### Fig S1A-D
dat <- read.csv("data_source/MR/PM/forward_MR/dat.csv",row.names = 1)
res_single<- mr_singlesnp(dat)
res_loo <- mr_leaveoneout(dat)
res <- read.csv("data_source/MR/PM/forward_MR/res.csv")
p1 <- pl_scatter(res,dat);p1
p2 <- pl_forest(res_single);p2
p3 <- pl_snp(res_loo);p3
p4 <- pl_funnel(res_single);p4

### Fig S2A-D
dat <- read.csv("data_source/MR/DM/forward_MR/dat.csv",row.names = 1)
res_single<- mr_singlesnp(dat)
res_loo <- mr_leaveoneout(dat)
res <- read.csv("data_source/MR/DM/forward_MR/res.csv")
p1 <- pl_scatter(res,dat);p1
p2 <- pl_forest(res_single);p2
p3 <- pl_snp(res_loo);p3
p4 <- pl_funnel(res_single);p4

### Fig S3A-D
dat <- read.csv("data_source/MR/PM/reverse_MR/dat.csv",row.names = 1)
res_single<- mr_singlesnp(dat)
res_loo <- mr_leaveoneout(dat)
res <- read.csv("data_source/MR/PM/reverse_MR/res.csv")
p1 <- pl_scatter(res,dat);p1
p2 <- pl_forest(res_single);p2
p3 <- pl_snp(res_loo);p3
p4 <- pl_funnel(res_single);p4

### Fig S4A-D
dat <- read.csv("data_source/MR/DM/reverse_MR/dat.csv",row.names = 1)
res_single<- mr_singlesnp(dat)
res_loo <- mr_leaveoneout(dat)
res <- read.csv("data_source/MR/DM/reverse_MR/res.csv")
p1 <- pl_scatter(res,dat);p1
p2 <- pl_forest(res_single);p2
p3 <- pl_snp(res_loo);p3
p4 <- pl_funnel(res_single);p4
