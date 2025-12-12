library(immunedeconv)
library(ggplot2)
library(MCPcounter)
library(immunedeconv)
library(tidyverse)
exprMatrix1 <- read.table("D:/Program Files/lusiyuan/estimate1.txt",header=TRUE,row.names=1, as.is=TRUE)
# 浣跨敤 quantiseq 鏂规硶璇勪及鍏嶇柅娴告鼎锛宮ethod 鍙牴鎹渶姹傝缃?
resepic<- deconvolute(GSE21501, method="timer",indications=c(rep("paad",times=132)))
ressname<-resepic$cell_type
rownames(resepic)<-ressname

resepic<-resepic[,-1]
colnames(estimateScore)<-colnames(res1)
res<-rbind(res1,estimateScore)
resepic<-as.data.frame(t(resepic))
res$sample<-rownames(res)
res$group<-lncrnapairzong$signature_by2

library(cibersoft)
source("C:\\Users\\admin\\Desktop/leve2l/L63_Codes/6-3-cell_annotation/CIBERSORT.R")
# 浣跨敤read.table鍑芥暟璇诲彇杈撳叆鏂囦欢
exp<- GSE2_combatzong
write.table(GSE2_combat,file="C:\\Users\\admin\\Desktop/leve2l/exp125.txt",sep="\t", quote=F, col.names=T)
# 璇诲彇鎺㈤拡娉ㄩ噴缁撴灉
probesets <- read.table("C:\\Users\\admin\\Desktop/leve2l/L63_Codes/6-3-cell_annotation/data/MCPcounter_probesets.txt",
                        sep="\t",stringsAsFactors=FALSE,
                        colClasses="character")

# 璇诲彇鍩哄洜鍚嶆敞閲婄粨鏋?
genes <- read.table("C:\\Users\\admin\\Desktop/leve2l/L63_Codes/6-3-cell_annotation/data/MCPcounter_genes.txt",
                    sep="\t",stringsAsFactors=FALSE,
                    header=TRUE,colClasses="character",
                    check.names=FALSE)
source("D:/Program Files/leve2l/L63_Codes/6-3-cell_annotation/CIBERSORT.R")
# 杩涜MCPcounter鍒嗘瀽
resmcp <- MCPcounter.estimate(GSE2_combat, featuresType = "HUGO_symbols",#featuresType灏辨槸鏍规嵁input鏉ュ彉鍖栫殑
                              probesets = probesets,genes = genes)
rescib <- CIBERSORT("C:/Users/admin/Desktop/leve2l/L63_Codes/6-3-cell_annotation/data/CIBERSORT_Ref.txt", #妯″瀷鐨勫弬鑰冪煩闃垫枃浠惰矾寰?
                    "C:\\Users\\admin\\Desktop/leve2l/exp125.txt", #瑕侀娴嬬殑娣峰悎鏍锋湰琛ㄨ揪鐭╅樀
                    perm=100, QN=TRUE)