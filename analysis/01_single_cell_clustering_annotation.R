####设置R包路径和代码###
cell : https://github.com/Aleksobrad/single-cell-rcc-pipeline/blob/master/singlecell_gex_viper_analysis.R
nat med : https://github.com/antanaviciute-agne/singlecellcd8ibd/blob/master/analysis_scripts/pathway_aucell.R
cancer cell : https://github.com/lifei176/Single-cell-multi-omics/blob/main/Cell_cell_communication_CellChat.R
a=1
a<-1
a
BiocManager::install("GEOquery")
library(GEOquery)
BiocManager::install("GenomeInfoDbData")
library(GEOquery)
gset = getGEO(GEO = "GSE12417" ,destdir = ".",getGPL = F)
gset = getGEO( getGPL = F)
gset = getGEO(GEO = "GSE12417" )
?getGEO
gset = getGEO(GEO='GSM4483692', destdir=".",getGPL = F)
View(gset)
class(gset)
??PercentageFeatureSet
??PercentageFeatureSet
library(Seurat)
?PercentageFeatureSet
getwd()
setwd("F:/shangke/lession1/")
getwd()
library(Seurat)
?library
save(gset,file = "20240611.gset.rdata")
load("20240611.gset.rdata")
saveRDS(gset,file = "20240611.gset.RDS")
huage=readRDS("20240611.gset.RDS")
a=1
b=30
f=123
save(a,b,huage,file = "20240611.abh.rdata")
load("20240611.abh.rdata")
load("20240611.RData")
load("F:/shangke/lession4/20240611.RData")
getwd()
####数据结构相关####
###什么是函数，什么是r包，为什么加载r包

##安装r包的几个方法
# 1.在CRAN 存储库的r包
install.packages（"xxx"）
## eg：
install.packages(“BiocManager”)

# 2.在Bioconductor存储库中的r包

install.packages("BiocManager")
BiocManager::install("GEOquery")
## 3.在GitHub储存库中r包
library(devtools)
install_github("authorName/repositoryName")
## To install ggplot2 from github:
devtools::install_github("tidyverse/ggplot2")

###  按照R包
install.packages("tidyverse")

BiocManager::install('GEOquery')

###  错误代码  install.packages("GEOquery")

##  检查R包是否安装成功
library("GEOquery")   ## 判断R包安装成功的唯一标准 ###
library(GEOquery)
gset = getGEO(GEO='GSE12417', destdir=".",getGPL = F)
View(gset)
class(gset)
##查看当前路径
getwd()
##设置路径
setwd("D:\\shangke\\lession1")
dir.create("abc")
list.files()
setwd("abc/")
#环境中的对象保存
save(gset,file = "gse12417.rdata")
## Rdata文件读取数据
load("gse12417.rdata")
saveRDS(gset,file = "gse12417.rds")
##RDS文件读取数据
x1=readRDS("gse12417.rds")
## Rdata和RDS两者区别：RDS文件读取的时候一定要赋值
# 保存环境中的所有对象
save.image("E:/study/geo/gse12417.all.RData")
load("E:/study/geo/gse12417.all.RData")
##系统报错改为英文
Sys.setenv(LANGUAGE = "en")
##禁止转化为因子
options(stringsAsFactors = FALSE)
##清空环境
rm(list=ls())
## 加载R包
library('GEOquery')
library(dplyr)
library(tidyverse)
?library
##设置路径
getwd()
setwd("")
## 向量的学习
### 1.用小写字母c来创建向量
a=c(1,2,3,4)
a=C()
?C()
## 字符向量 逻辑向量 数值向量
a=c(1,2,3,4)
b=c("a","b","c")
h=c(T,F,T)
## 可以用class函数查看数据结构
class(a)
class(b)
class(h)
### 单个向量的数据类型必须相同
d=c(1,2,3,"a","b")
d
## c 函数也可以创建一个列表
h2=c(a,b,"y")
h2
h3=c(a,k,"y")
k=c(3,4)
h3=c(a,k,"y")
h3
h4=c(a,"f","y")
h4
a1=c(a,b,c,"k")
x1=c(a,b,C,d)
C## 向量的命名
b
names(b)=c("z3","z4","z5","z6")
b
names(b)=c("z3","z4","z5","z6","z7")
names(b)=c("m1","m2","m3")
b
## 向量的索引

## 索引的两种原则 1 按照排列顺序 2 按照名字索引 
##索引的两种作用  1.提取  2.替换
# 提取和替换取决于索引内容在赋值符号的左还是右
##  对列顺序的更改
## 依据共同的列进行一一对应的合并
d1 <- data.frame(
x1= c("a", "b", "c", "d"),
x2= c(1, 3, 5, 7) )
d2 <- data.frame(
y1=c(10, 7, 12),
y2=c("b", "c", "d")  )
?merge
d3=merge(d1,d2,by.x = "x1",by.y = "y2")
d4=merge(x=d1,y=d2,by.x = "x1",by.y = "y2")
d5=merge(x=d2,y=d1,by.x = "y2",by.y = "x1")
d5=merge(x=d2,y=d1,by.x = "y2",by.y = "x1",all = T )
### all = T 参数代表不取交集合并
## 列表 

## 1 创建列表
list1 <- list(
    studentName = c("aa", "bb", "cc", "dd"),
    major = c("x1", "x2", "x3"),
    score = c(12,13,15,18,21)
  )
list2=list(h3,a,a3,a1)
##  2 列表索引
x1=list2[2]
class(x1)
x2=list2[[2]]
x2
x3=list2[[3]]
x2[1]
##系统报错改为英文
Sys.setenv(LANGUAGE = "en")
##禁止转化为因子
options(stringsAsFactors = FALSE)
##清空环境
rm(list=ls())
## install.packages('remotes')
## remotes::install_version("Seurat", version = "3.2.0")
install.packages('Seurat')
getwd()
setwd("E:/super.lesson/lesson1/")
###加载所需要的包
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
####清除环境，就是把环境清空了
rm(list=ls())
##读取10x的数据
?Read10X
scRNA.counts=Read10X("E:/super.lesson/lesson1/GSE152048_BC21.matrix/BC21")
class(scRNA.counts)
###创建Seurat对象
?CreateSeuratObject
scRNA = CreateSeuratObject(scRNA.counts ,
                           min.cells = 3,project="sampl.1", 
                           min.features = 40)
view(scRNA)
View(scRNA)
### s3 data.frame  list  character matirx 
### s4 层级结构
##第一种s4对象的提取方法  点击白框
gene=scRNA@assays[["RNA"]]@data@Dimnames[[1]]
bc=scRNA@assays[["RNA"]]@data@Dimnames[[2]]
bc[1:10]
gene[1:100]
z=scRNA@assays[["RNA"]]@counts@Dimnames[[2]]
#####第二提取s4对象的方法 @ $交替使用
x1=scRNA@assays$RNA@data
scRNA@meta.data
table(scRNA@meta.data$orig.ident)        
#计算细胞中线粒体基因比例
?PercentageFeatureSet
scRNA[["percent.mt"]] <- PercentageFeatureSet(scRNA, pattern = "^MT-")
scRNA@meta.data$per.mt=PercentageFeatureSet(scRNA, pattern = "^MT-")
#计算红细胞比例
HB.genes <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ")
HB_m <- match(HB.genes, rownames(scRNA@assays$RNA)) 
HB.genes <- rownames(scRNA@assays$RNA)[HB_m] 
HB.genes <- HB.genes[!is.na(HB.genes)] 
scRNA[["percent.HB"]]<-PercentageFeatureSet(scRNA, features=HB.genes) 
#head(scRNA@meta.data)
a=c("a1","a2","a3")
b=c("b1","a2","m1","m2","a1")
match(a,b)
####Feature、count、线粒体基因、红细胞基因占比可视化。
violin <- VlnPlot(scRNA,
                  features = c("nFeature_RNA", "nCount_RNA",
                               "percent.mt","percent.HB"), 
                  
                  pt.size = 0.01, #不需要显示点，可以设置pt.size = 0
                  ncol = 4) 
violin 
VlnPlot(scRNA,
        features = c("nFeature_RNA", "nCount_RNA",
                     "percent.mt","percent.HB"), 
        
        pt.size = 0.01, #不需要显示点，可以设置pt.size = 0
        ncol = 4)
?VlnPlot
###把图片画到画板上面
violin
#####以后保存图片都手动保存 不要用代码保存了。
#####你做到保存图片的时候喊师傅  我们语音聊天 我教你怎么保存
ggsave("vlnplot_before_qc.pdf",dpi = 300, plot = violin, width = 12, height = 6) 
ggsave("vlnplot_before_qc.png", plot = violin, width = 12, height = 6)  
###这几个指标之间的相关性。 把图画到画板上，然后手动保存
plot1=FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2=FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot3=FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "percent.HB")
pearplot <- CombinePlots(plots = list(plot1, plot2, plot3), nrow=1, legend="none") 
plot1
####看画板
plot2
####看画板
plot3
####看画板
pearplot
####看画板
#自己选择性保存图片，但是 pearplot的图片必须要看，因为这个是做质控用的
##我们可以看到，nFeature_RNA的范围在0到8000之内，percent.mt代表线粒体含量
###我们默认线粒体含量至少要小于20%，这是根据生物学知识得出的默认阈值。红细胞的数目要至少小于5%
###至于nFeature_RNA和nCount_RNA的阈值怎么确定，这个要结合 pearplot的图来判断。我们质控的目标就是删除离异值。而且注意阈值尽可能取的宽松一下，防止后面分析想要的细胞得不到。
###接下来从pearplot的图片来做质控---剔除离异值
##nFeature_RNA选择大于200 小于7500的 nFeature_RNA选择小于100000，percent.mt小于20，percent.HB小于5
scRNA1 <- subset(scRNA, subset = nFeature_RNA > 500 & 
                   percent.mt < 20 & percent.HB < 1 & nCount_RNA > 1000)
scRNA
scRNA1
###在控制台中我们可以看到有500多细胞过滤了
####过滤完之后 我们就要对数据进行均一化，使用NormalizeData这个函数。
###注意均一化是用NormalizeData，标准化是用ScaleData
?NormalizeData
scRNA1 <- NormalizeData(scRNA1, normalization.method = "LogNormalize", 
                        scale.factor = 10000)
###好了，这一节数据加载、质控的内容就算是做完了。
###在我们关闭rstudio之前 先把环境中运行好的数据保存一下
###数据将保存在之前设定好的路径中。还有保存的scRNA1，不是scRNA，因为scRNA1才是过滤好的数据。
save(scRNA1,file='scRNA1.Rdata')
###官方推荐是2000个高变基因，很多文章也有设置30000的，这个因自己的实验项目决定
scRNA1 <- FindVariableFeatures(scRNA1, selection.method = "vst", 
                               nfeatures = 2000) 
# Identify the 10 most highly variable genes，把top10的高变基因挑选出来，目的是为了作图
top10 <- head(VariableFeatures(scRNA1), 10) 
# plot variable features with and without labels  画出来不带标签的高变基因图
plot1 <- VariableFeaturePlot(scRNA1) 
###把top10的基因加到图中
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE, size=2.5) 
plot <- CombinePlots(plots = list(plot1, plot2),legend="bottom") 
###画图
plot 
####去画板看看 想保存就自己手动保存 
##如果内存足够最好对所有基因进行中心化
scale.genes <-  rownames(scRNA1)
scRNA1 <- ScaleData(scRNA1, features = scale.genes)
##如果内存不够，可以只对高变基因进行标准化
scale.genes <-  VariableFeatures(scRNA1)
scRNA1 <- ScaleData(scRNA1, features = scale.genes)
scRNA1@assays[["RNA"]]@layers[["counts"]][1:10,1:10]
scRNA1@assays[["RNA"]]@layers[["data"]][1:10,1:10]
scRNA1@assays[["RNA"]]@layers[["scale.data"]][1:10,1:10]
#细胞周期回归：上一步找到的高变基因，常常会包含一些细胞周期相关基因。
#它们会导致细胞聚类发生一定的偏移，即相同类型的细胞在聚类时会因为细胞周期的不同而分开。
?CaseMatch
cc.genes
CaseMatch(c(cc.genes$s.genes,cc.genes$g2m.genes),VariableFeatures(scRNA1))
#细胞周期评分
g2m_genes = cc.genes$g2m.genes
g2m_genes = CaseMatch(search = g2m_genes, match = VariableFeatures(scRNA1))
s_genes = cc.genes$s.genes
s_genes = CaseMatch(search = s_genes, match = VariableFeatures(scRNA1))
scRNA1 <- CellCycleScoring(object=scRNA1,  g2m.features=g2m_genes,  s.features=s_genes)
#查看细胞周期基因对细胞聚类的影响
scRNAa <- RunPCA(scRNA1, features = c(s_genes, g2m_genes))
p <- DimPlot(scRNAa, reduction = "pca", group.by = "Phase")
p
VlnPlot(scRNAa, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB","G2M.Score","S.Score"), ncol = 6)
ggsave("cellcycle_pca.png", p, width = 8, height = 6)
#scRNAb <- ScaleData(scRNA1, vars.to.regress = c("S.Score", "G2M.Score"))
scRNA1 <- RunPCA(scRNA1 , features = VariableFeatures(object = scRNA1) )
plot1 <- DimPlot(scRNA1, reduction = "pca", group.by="orig.ident") 
y1=scRNA1@reductions[["pca"]]@cell.embeddings
ElbowPlot(scRNA1, ndims=50, reduction="pca") 
pc.num=1:20
scRNA1 <- FindNeighbors(scRNA1, dims = 1:20) 
scRNA1 <- FindClusters(scRNA1, resolution = 1)
table(scRNA1$seurat_clusters)
scRNA1<-BuildClusterTree(scRNA1)
PlotClusterTree(scRNA1)
scRNA1 = RunTSNE(scRNA1, dims = 1:20)
embed_tsne <- Embeddings(scRNA1, 'tsne')
write.csv(embed_tsne,'embed_tsne.csv')
plot1 = DimPlot(scRNA1, reduction = "tsne") 
##画图
plot1
###label = TRUE把注释展示在图中
DimPlot(scRNA1, reduction = "tsne" ) 
###你会发现cluster都标了图中
?ggsave
ggsave("tSNE.pdf", plot = plot1, width = 8, height = 7)
##把图片保存一下
#UMAP---第二种可视化降维
scRNA1 <- RunUMAP(scRNA1, dims = 1:20)
embed_umap <- Embeddings(scRNA1, 'umap')
write.csv(embed_umap,'embed_umap.csv') 
plot2 = DimPlot(scRNA1, reduction = "umap") 
DimPlot(scRNA1, reduction = "umap",label = T) 

##系统报错改为英文
Sys.setenv(LANGUAGE = "en")
##禁止转化为因子
options(stringsAsFactors = FALSE)
##清空环境
rm(list=ls())
## install.packages('remotes')
## remotes::install_version("Seurat", version = "3.2.0")
install.packages('Seurat')
getwd()
setwd("E:/super.lesson/lesson1/")
###加载所需要的包
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
####清除环境，就是把环境清空了
rm(list=ls())
##读取10x的数据
?Read10X
scRNA.counts=Read10X("E:/super.lesson/lesson1/GSE152048_BC21.matrix/BC21")
class(scRNA.counts)

###创建Seurat对象
?CreateSeuratObject
scRNA = CreateSeuratObject(scRNA.counts ,
                           min.cells = 3,project="sampl.1", 
                           min.features = 40)
view(scRNA)
View(scRNA)
### s3 data.frame  list  character matirx 
### s4 层级结构
##第一种s4对象的提取方法  点击白框
gene=scRNA@assays[["RNA"]]@data@Dimnames[[1]]
bc=scRNA@assays[["RNA"]]@data@Dimnames[[2]]
bc[1:10]
gene[1:100]
phe=scRNA@meta.data
count=scRNA@assays[["RNA"]]@counts
z=scRNA@assays[["RNA"]]@counts@Dimnames[[2]]
#####第二提取s4对象的方法 @ $交替使用
x1=scRNA@assays$RNA@data
count=scRNA@assays$RNA@counts
scRNA@meta.data
#查看样本的细胞数量
table(scRNA@meta.data$orig.ident)        
##计算质控指标
#计算细胞中线粒体基因比例
?PercentageFeatureSet
x=scRNA[[]]
x=PercentageFeatureSet(scRNA, pattern = "^MT-")
scRNA[["percent.mt"]] <- PercentageFeatureSet(scRNA, pattern = "^MT-")
scRNA@meta.data$per.mt=PercentageFeatureSet(scRNA, pattern = "^MT-")
#计算红细胞比例
HB.genes <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ")
HB_m <- match(HB.genes, rownames(scRNA@assays$RNA)) 
HB.genes <- rownames(scRNA@assays$RNA)[HB_m] 
HB.genes <- HB.genes[!is.na(HB.genes)] 
scRNA[["percent.HB"]]<-PercentageFeatureSet(scRNA, features=HB.genes) 
#head(scRNA@meta.data)
a=c("a1","a2","a3")
b=c("b1","a2","m1","m2","a1")
match(a,b)
####Feature、count、线粒体基因、红细胞基因占比可视化。
violin <- VlnPlot(scRNA,
                  features = c("nFeature_RNA", "nCount_RNA",
                               "percent.mt","percent.HB"), 
                  pt.size = 0.01, #不需要显示点，可以设置pt.size = 0
                  ncol = 4) 
violin 
VlnPlot(scRNA,
        features = c("nFeature_RNA", "nCount_RNA",
                     "percent.mt","percent.HB"), 
        pt.size = 0.01, #不需要显示点，可以设置pt.size = 0
        ncol = 4)

?VlnPlot
###把图片画到画板上面
violin
#####以后保存图片都手动保存 不要用代码保存了。
#####你做到保存图片的时候喊师傅  我们语音聊天 我教你怎么保存
ggsave("vlnplot_before_qc.pdf",dpi = 300, plot = violin, width = 12, height = 6) 
ggsave("vlnplot_before_qc.png", plot = violin, width = 12, height = 6)  
###这几个指标之间的相关性。 把图画到画板上，然后手动保存
plot1=FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2=FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot3=FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "percent.HB")
pearplot <- CombinePlots(plots = list(plot1, plot2, plot3), nrow=1, legend="none") 
plot1
####看画板
plot2
####看画板
plot3
####看画板
pearplot
####看画板
#自己选择性保存图片，但是 pearplot的图片必须要看，因为这个是做质控用的
##我们可以看到，nFeature_RNA的范围在0到8000之内，percent.mt代表线粒体含量
###我们默认线粒体含量至少要小于20%，这是根据生物学知识得出的默认阈值。红细胞的数目要至少小于5%
###至于nFeature_RNA和nCount_RNA的阈值怎么确定，这个要结合 pearplot的图来判断。我们质控的目标就是删除离异值。而且注意阈值尽可能取的宽松一下，防止后面分析想要的细胞得不到。
###接下来从pearplot的图片来做质控---剔除离异值
##nFeature_RNA选择大于200 小于7500的 nFeature_RNA选择小于100000，percent.mt小于20，percent.HB小于5
scRNA1 <- subset(scRNA, subset = nFeature_RNA > 500 & 
                   percent.mt < 20 & percent.HB < 1 & nCount_RNA > 1000)
scRNA
scRNA1
###在控制台中我们可以看到有500多细胞过滤了
####过滤完之后 我们就要对数据进行均一化，使用NormalizeData这个函数。
###注意均一化是用NormalizeData，标准化是用ScaleData
?NormalizeData
scRNA1 <- NormalizeData(scRNA1, normalization.method = "LogNormalize", 
                        scale.factor = 10000)
###好了，这一节数据加载、质控的内容就算是做完了。
###在我们关闭rstudio之前 先把环境中运行好的数据保存一下
###数据将保存在之前设定好的路径中。还有保存的scRNA1，不是scRNA，因为scRNA1才是过滤好的数据。
save(scRNA1,file='scRNA1.Rdata')
###官方推荐是2000个高变基因，很多文章也有设置30000的，这个因自己的实验项目决定
scRNA1 <- FindVariableFeatures(scRNA1, selection.method = "vst", 
                               nfeatures = 2000) 
# Identify the 10 most highly variable genes，把top10的高变基因挑选出来，目的是为了作图
top10 <- head(VariableFeatures(scRNA1), 10) 
# plot variable features with and without labels  画出来不带标签的高变基因图
plot1 <- VariableFeaturePlot(scRNA1) 
###把top10的基因加到图中
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE, size=2.5) 
plot <- CombinePlots(plots = list(plot1, plot2),legend="bottom") 
###画图
plot 
####去画板看看 想保存就自己手动保存 
##如果内存足够最好对所有基因进行中心化
scale.genes <-  rownames(scRNA1)
scRNA1 <- ScaleData(scRNA1, features = scale.genes)
##如果内存不够，可以只对高变基因进行标准化
scale.genes <-  VariableFeatures(scRNA1)
scRNA1 <- ScaleData(scRNA1, features = scale.genes)
scRNA1@assays[["RNA"]]@layers[["counts"]][1:10,1:10]
scRNA1@assays[["RNA"]]@layers[["data"]][1:10,1:10]
scRNA1@assays[["RNA"]]@layers[["scale.data"]][1:10,1:10]
#细胞周期回归：上一步找到的高变基因，常常会包含一些细胞周期相关基因。
#它们会导致细胞聚类发生一定的偏移，即相同类型的细胞在聚类时会因为细胞周期的不同而分开。
?CaseMatch
cc.genes
CaseMatch(c(cc.genes$s.genes,cc.genes$g2m.genes),VariableFeatures(scRNA1))
#细胞周期评分
g2m_genes = cc.genes$g2m.genes
g2m_genes = CaseMatch(search = g2m_genes, match = VariableFeatures(scRNA1))
s_genes = cc.genes$s.genes
s_genes = CaseMatch(search = s_genes, match = VariableFeatures(scRNA1))
scRNA1 <- CellCycleScoring(object=scRNA1,  g2m.features=g2m_genes,  s.features=s_genes)
#查看细胞周期基因对细胞聚类的影响
scRNAa <- RunPCA(scRNA1, features = c(s_genes, g2m_genes))
p <- DimPlot(scRNAa, reduction = "pca", group.by = "Phase")
p
VlnPlot(scRNAa, features = c("nFeature_RNA", "nCount_RNA", "percent.mt","percent.HB","G2M.Score","S.Score"), ncol = 6)
ggsave("cellcycle_pca.png", p, width = 8, height = 6)
#scRNAb <- ScaleData(scRNA1, vars.to.regress = c("S.Score", "G2M.Score"))
scRNA1 <- RunPCA(scRNA1 , features = VariableFeatures(object = scRNA1) )
plot1 <- DimPlot(scRNA1, reduction = "pca", group.by="orig.ident") 
y1=scRNA1@reductions[["pca"]]@cell.embeddings
ElbowPlot(scRNA1, ndims=50, reduction="pca") 
pc.num=1:20
scRNA1 <- FindNeighbors(scRNA1, dims = 1:20) 
scRNA1 <- FindClusters(scRNA1, resolution = 1)
table(scRNA1$seurat_clusters)
scRNA1<-BuildClusterTree(scRNA1)
PlotClusterTree(scRNA1)
scRNA1 = RunTSNE(scRNA1, dims = 1:20)
embed_tsne <- Embeddings(scRNA1, 'tsne')
write.csv(embed_tsne,'embed_tsne.csv')
plot1 = DimPlot(scRNA1, reduction = "tsne") 
##画图
plot1
###label = TRUE把注释展示在图中
DimPlot(scRNA1, reduction = "tsne" ) 
###你会发现cluster都标了图中
?ggsave
ggsave("tSNE.pdf", plot = plot1, width = 8, height = 7)
##把图片保存一下
#UMAP---第二种可视化降维
scRNA1 <- RunUMAP(scRNA1, dims = 1:20)
embed_umap <- Embeddings(scRNA1, 'umap')
write.csv(embed_umap,'embed_umap.csv') 
plot2 = DimPlot(scRNA1, reduction = "umap") 
DimPlot(scRNA1, reduction = "umap",label = T) 
####多个样本整合####
##系统报错改为英文
Sys.setenv(LANGUAGE = "en")
##禁止转化为因子
options(stringsAsFactors = FALSE)
##清空环境
rm(list=ls())

setwd("E:\\super.lesson/lesson7/s1/")
###加载所需要的包
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)

x=list.files()
abc



dir = c('BC2/', "BC21/")

names(dir) = c('s1',  's2')      

?Read10X

counts <- Read10X(data.dir =dir)
scRNA1 = CreateSeuratObject(counts,min.cells = 3, min.features = 200)

scRNA1[["percent.mt"]] <- PercentageFeatureSet(scRNA1, pattern = "^MT-")



VlnPlot(scRNA1,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt" ), 
        
        pt.size = 0.01, #不需要显示点，可以设置pt.size = 0
        ncol = 3) 

scRNA2 <- subset(scRNA1, subset = nFeature_RNA > 500 & 
                   percent.mt < 20 &   nCount_RNA > 1000)



scRNA3=SplitObject(scRNA2,split.by = "orig.ident")

ifnb=scRNA2
ifnb[["RNA"]] <- split(ifnb[["RNA"]], f = ifnb$orig.ident)
ifnb

##Perform analysis without integration
# run standard anlaysis workflow
ifnb <- NormalizeData(ifnb)
ifnb <- FindVariableFeatures(ifnb)
ifnb <- ScaleData(ifnb)
ifnb <- RunPCA(ifnb)
ifnb <- FindNeighbors(ifnb, dims = 1:30, reduction = "pca")
ifnb <- FindClusters(ifnb, resolution = 1, cluster.name = "unintegrated_clusters")
ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")
DimPlot(ifnb, reduction = "umap.unintegrated", group.by = c("orig.ident", "seurat_clusters"))

##############################################################################
##############################################################################
##############################################################################

## Perform integration
ifnb <- IntegrateLayers(object = ifnb, method = CCAIntegration, orig.reduction = "pca", new.reduction = "integrated.cca",
                        verbose =T)

# re-join layers after integration
ifnb[["RNA"]] <- JoinLayers(ifnb[["RNA"]])

ifnb <- FindNeighbors(ifnb, reduction = "integrated.cca", dims = 1:30)
ifnb <- FindClusters(ifnb, resolution = 1)

ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = "integrated.cca")
# Visualization
DimPlot(ifnb, reduction = "umap", group.by = c("orig.ident","seurat_clusters"))



##############################################################################
##############################################################################
##############################################################################
##############################################################################
##############################################################################
##############################################################################
## Perform integration with SCTransform-normalized datasets
ifnb <- SCTransform(ifnb)
ifnb <- RunPCA(ifnb)
ifnb <- RunUMAP(ifnb, dims = 1:30)
DimPlot(ifnb, reduction = "umap", group.by = c("orig.ident", "seurat_annotations"))

# integrate datasets
ifnb <- IntegrateLayers(object = ifnb, method = CCAIntegration, normalization.method = "SCT", verbose = F)
ifnb <- FindNeighbors(ifnb, reduction = "integrated.dr", dims = 1:30)
ifnb <- FindClusters(ifnb, resolution = 0.6)
ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = "integrated.dr")
DimPlot(ifnb, reduction = "umap", group.by = c("orig.ident", "seurat_annotations"))

###########################################################################################


#####################################################################
## install.packages("devtools")
library(devtools)
## install_github("immunogenomics/harmony")
library(harmony)
#BiocManager::install("SingleCellExperiment")


scRNA.11=Read10X("BC2/")
scRNA.3=Read10X("BC21/")
scRNA.11 = CreateSeuratObject(scRNA.11 ,project="sample_11",min.cells = 3, min.features = 200)
scRNA.3 = CreateSeuratObject(scRNA.3 ,project="sample_3",min.cells = 3, min.features = 200)

scRNA_harmony <- merge(x=scRNA.11, y=c(scRNA.3 ))

scRNA_harmony <- NormalizeData(scRNA_harmony) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=FALSE)



scRNA_harmony <- RunHarmony(scRNA_harmony, group.by.vars = "orig.ident")


#system.time({scRNA_harmony <- RunHarmony(scRNA_harmony, group.by.vars = "orig.ident")})
###问题 harmony之后的数据在哪里？


###一定要指定harmony
scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = 1:15) %>% FindClusters(resolution = 0.5)

scRNA_harmony <- RunUMAP(scRNA_harmony, reduction = "harmony", dims = 1:15)
?DimPlot
plot1 =DimPlot(scRNA_harmony, reduction = "umap",label = T) 
plot2 = DimPlot(scRNA_harmony, reduction = "umap", group.by='orig.ident') 
#combinate
plotc <- plot1+plot2
plotc


################################################################################################################################


markers <- FindAllMarkers(object = scRNA_harmony, test.use="wilcox" ,
                          only.pos = TRUE,
                          logfc.threshold = 0.25)   
all.markers =markers %>% dplyr::select(gene, everything()) %>% subset(p_val<0.05)
top10 = all.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)



scRNA_harmony@meta.data$seurat_clusters

scRNA_harmony <- RenameIdents(scRNA_harmony, "12" = "Macrophage","0"="Macrophage","2"="MSc")
DimPlot(scRNA_harmony,label = T,group.by = "seurat_clusters")
scRNA_harmony@meta.data$celltype=scRNA_harmony@active.ident
####单细胞注释####
##系统报错改为英文
Sys.setenv(LANGUAGE = "en")
##禁止转化为因子
options(stringsAsFactors = FALSE)
##清空环境
rm(list=ls())



library(dplyr)
library(Seurat)
library(ggplot2)
library(RColorBrewer)
library(patchwork)
library(viridis)
library(DoubletFinder)
set.seed(1)

setwd("E:/super.lesson/lesson9/s9/")

data_directory=c("BC2/" ,"BC21/")
project_name=c("sample2", "sample21")


samples <- project_name

sample1 <- make_seurat_object_and_doublet_removal(data_directory[1], samples[1])



###  多个样本合并 
seu_list <- sample1
for (i in 2:length(samples)){
  
  
  
  sc.i = make_seurat_object_and_doublet_removal(data_directory[i], samples[i])
  seu_list=merge(seu_list,sc.i)
  
}

table(seu_list$orig.ident)


scRNA_harmony=seu_list
scRNA_harmony  <- NormalizeData(scRNA_harmony ) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=FALSE)
library(harmony)
scRNA_harmony <- RunHarmony(scRNA_harmony, group.by.vars = "orig.ident")
###问题 harmony之后的数据在哪里？


###一定要指定harmony
scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = 1:20) %>% FindClusters(resolution =0.5)

scRNA_harmony <- RunUMAP(scRNA_harmony, reduction = "harmony", dims = 1:20)

DimPlot(scRNA_harmony , reduction = "umap",label = T) 
DimPlot(scRNA_harmony, reduction = "umap", split.by ='orig.ident')

DimPlot(scRNA_harmony, reduction = "umap", group.by='orig.ident')
table(scRNA_harmony$orig.ident)  

save(scRNA_harmony,file = "scRNA_harmony.rdata")


##############################################################################
##############################################################################
##############################################################################
##############################################################################
##############################################################################
##############################################################################
###  另外一种整合方法  ---锚定整合

? split
ifnb=seu_list
ifnb[["RNA"]] <- split(ifnb[["RNA"]], f = ifnb$orig.ident)
ifnb

##Perform analysis without integration
# run standard anlaysis workflow
ifnb <- NormalizeData(ifnb)
ifnb <- FindVariableFeatures(ifnb)
ifnb <- ScaleData(ifnb)
ifnb <- RunPCA(ifnb)
ifnb <- FindNeighbors(ifnb, dims = 1:30, reduction = "pca")
ifnb <- FindClusters(ifnb, resolution = 1, cluster.name = "unintegrated_clusters")
ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")
DimPlot(ifnb, reduction = "umap.unintegrated", group.by = c("orig.ident", "seurat_clusters"))

##############################################################################

## Perform integration
ifnb <- IntegrateLayers(object = ifnb, method = CCAIntegration, orig.reduction = "pca", new.reduction = "integrated.cca",
                        verbose =T)

# re-join layers after integration
ifnb[["RNA"]] <- JoinLayers(ifnb[["RNA"]])

ifnb <- FindNeighbors(ifnb, reduction = "integrated.cca", dims = 1:30)
ifnb <- FindClusters(ifnb, resolution = 1)

ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = "integrated.cca")
# Visualization
DimPlot(ifnb, reduction = "umap", group.by = c("orig.ident","seurat_clusters"))



############################################################
############################################################
############################################################
scRNA_harmony=JoinLayers(scRNA_harmony)

options(BioC_mirror="https://mirrors.westlake.edu.cn/bioconductor")
BiocManager::install("MAST")
library(MAST)

table(scRNA_harmony@meta.data$seurat_clusters)

sc.s=sample(colnames(scRNA_harmony),)

sc.s=subset(scRNA_harmony,downsample=100)
table(sc.s@meta.data$seurat_clusters)
markers <- FindAllMarkers(sc.s, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5,test.use = "MAST")
top10 <- markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

#Macrophage
#### 2  C1QA  C1QB  
scRNA_harmony=RenameIdents(scRNA_harmony,"2"="Macrophage")

scRNA_harmony=RenameIdents(scRNA_harmony,"7"="Endothelial cell","4"="Fibroblast",
                           "1"="B cell","5"="Myeloid","3"="NK")

table(scRNA_harmony@active.ident)
DimPlot(scRNA_harmony,label = T)


########################################################
##  方法二

table(scRNA_harmony$seurat_clusters)

Idents(scRNA_harmony)="seurat_clusters"

DotPlot(scRNA_harmony,features =c("LYZ","NKG7","CD3E",'CD3D','VCAN',
                                  'CD19', 'CD79A',"PECAM1" ))


scRNA_harmony=RenameIdents(scRNA_harmony,"7"="Endothelial cell","4"="Fibroblast",
                           "1"="B cell" ,"0"="Myeloid","8"="Myeloid","6"="Myeloid",
                           "2"="Myeloid", "5"="Myeloid","3"="NK_T")


DimPlot(scRNA_harmony,label = T)

genes_to_check <- list(Tcells = c("CD2","CD3D","CD3E","NKG7"),
                       Bcells = c("CD79A","MS4A1"),
                       SMC = c("ACTA2","CNN1","PLN"),
                       MonoMacro = c("CD14","CD68","CD163"),
                       Dendriticcells = c("CD1C","CLEC9A","CLEC10A","LILR4"),
                       Mastcells = c("TPSAB1","TPSB2","CPA3"),
                       Fibroblasts = c("PDGFRA","FN1","DCN","LUM"),
                       Pericyte = c("MYH11","RGS5","MCAM","NOTCH3"),
                       Endothelialcells = c("PECAM1","VWF","PLVAP","CD34"),
                       Neutrophils = c('CSF3R','FCGR3B','CXCL8')) 


p_all_markers <- DotPlot(scRNA_harmony, features =genes_to_check, assay = "RNA") + 
  theme(axis.text.x = element_text(angle = 30, vjust = 0.5, hjust=1),axis.title = element_blank()) 
p_all_markers

##############################################################################

sc1=subset(scRNA_harmony,ident=c(1:10))
DimPlot(sc1)
table(scRNA_harmony$seurat_clusters)
#第三种方法用SingleR鉴定细胞类型
BiocManager::install("SingleR")

BiocManager::install("celldex")

library(SingleR)

HumanPrimaryCellAtlasData=celldex::HumanPrimaryCellAtlasData()
save(HumanPrimaryCellAtlasData,file = "HumanPrimaryCellAtlasData.rdata")
BlueprintEncodeData=celldex::BlueprintEncodeData()
save(BlueprintEncodeData,file = "BlueprintEncodeData.rdata")
DatabaseImmuneCellExpressionData=celldex::DatabaseImmuneCellExpressionData()
save(DatabaseImmuneCellExpressionData,file = "DatabaseImmuneCellExpressionData.rdata")
ImmGenData=celldex::ImmGenData()
save(ImmGenData,file = "ImmGenData.rdata")

MonacoImmuneData=celldex::MonacoImmuneData()
save(MonacoImmuneData,file = "MonacoImmuneData.rdata")


MouseRNAseqData=celldex::MouseRNAseqData()
save(MouseRNAseqData,file = "MouseRNAseqData.rdata")

NovershternHematopoieticData=celldex::NovershternHematopoieticData()
save(NovershternHematopoieticData,file = "NovershternHematopoieticData.rdata")

##把师傅给你的百度云打开 下载其中的人的数据库，因为你们没有vpn，所以singler的数据库没法下载
###下载好数据库后，把ref_Human_all.Rdata加载到环境中，这样算是对数据库的加载，就可以按照singler的算法来对细胞亚群进行定义了。
load("F:/ref.data/ref_Human_all.RData")
###我们可以看到在环境中多了一个叫ref_Human_all的文件 大小为113mb  这个就是数据库
####然后我们把环境中的ref_Human_all赋值与refdata
refdata <- HumanPrimaryCellAtlasData
###把rna的转录表达数据提取
?GetAssayData
testdata <- GetAssayData(scRNA_harmony, slot="data")
###把scRNA数据中的seurat_clusters提取出来，注意这里是因子类型的
clusters <- scRNA_harmony@meta.data$seurat_clusters

table(refdata$label.main)
###开始用singler分析
cellpred <- SingleR(test = testdata, ref = refdata, labels = refdata$label.main, 
                    method = "cluster", clusters = clusters, 
                    assay.type.test = "logcounts", assay.type.ref = "logcounts")
###制作细胞类型的注释文件
celltype = data.frame(ClusterID=rownames(cellpred), celltype=cellpred$labels)
###保存一下
write.csv(celltype,"celltype_singleR.csv",row.names = FALSE)
##把singler的注释写到metadata中 有两种方法
###方法一
scRNA_harmony@meta.data$celltype ="NA"
for(i in 1:nrow(celltype)){
  scRNA_harmony@meta.data[which(scRNA_harmony@meta.data$seurat_clusters == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]
}


###  第一次循环  
i = 1
Macrophage
celltype$celltype[1]
celltype$ClusterID[1]
which(scRNA_harmony@meta.data$seurat_clusters == celltype$ClusterID[i])
which(scRNA_harmony@meta.data$seurat_clusters ==  "0")
a=c("a1","a2","a3")
b=c("b1","a2","m1","m2","a1")
which(b=="a1")
###因为我把singler的注释加载到metadata中时候，命名的名字叫celltype，所以画图时候，group.by="celltype"
DimPlot(scRNA_harmony, group.by="celltype", label=T, label.size=5)
###方法二：
celltype = data.frame(ClusterID=rownames(cellpred), celltype=cellpred$labels ) 
scRNA_harmony@meta.data$singleR=celltype[match(clusters,celltype$ClusterID),'celltype']
###因为我把singler的注释加载到metadata中时候，命名的名字叫singleR，所以画图时候，group.by="singleR"
DimPlot(scRNA_harmony, group.by="singleR", label=T, label.size=5)
###我们可以看到  两种方法得到的结果都是一样的，但是我比较喜欢第二种方法
##鉴定结果展示
DimPlot(scRNA_harmony, group.by="celltype", label=T, label.size=5, reduction='umap')
##############  源代码
library(SingleR)
library(celldex)
library(Seurat)
# read in seurat object
colon <-  scRNA_harmony
# set up reference, and define cell types to use
ref <- celldex::HumanPrimaryCellAtlasData()
types_to_use <- c("DC","Epithelial_cells","B_cell","Neutrophils","T_cells","Monocyte",
                  "Endothelial_cells","Neurons","Macrophage","NK_cell",
                  "BM","Platelets","Fibroblasts","Astrocyte","Myelocyte","Pre-B_cell_CD34-","Pro-B_cell_CD34+","Pro-Myelocyte")
ref <- ref[,(colData(ref)$label.main %in% types_to_use)]

# Run singleR
singler.pred <- SingleR(test = as.SingleCellExperiment(colon), ref = ref, labels = ref$label.fine)
# Add to seurat object, and then you cna plot the results if desired
colon <- AddMetaData(colon, metadata = singler.pred$labels, col.name = "SingleR.labels")
####亚群的再聚类####
##系统报错改为英文
Sys.setenv(LANGUAGE = "en")
##禁止转化为因子
options(stringsAsFactors = FALSE)
##清空环境
rm(list=ls())
###加载所需要的包
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)

load("E:\\super.lesson\\lesson9/s9/scRNA_harmony.rdata")
setwd("E:\\super.lesson\\lesson10/s10/")


scRNA_harmony=JoinLayers(scRNA_harmony)
scRNA1=scRNA_harmony
Idents(scRNA1)="seurat_clusters"
DotPlot(scRNA1,features = "PTPRC",group.by ="seurat_clusters" )
DotPlot(scRNA1,features = "EPCAM",group.by ="seurat_clusters" )
sc.immu=subset(scRNA1,idents = c(0,2,3,5,6,8,10))
FeaturePlot(sc.immu,features ="PTPRC")
DimPlot(scRNA1,label = T)
table(scRNA1@active.ident)
################################################################################
#sc.immu=subset(scRNA1,ident=c("immu"))
#sc.immu=subset(scRNA1,ident=c("0","2"))
scRNA_harmony1 <- sc.immu
scRNA_harmony1 <- NormalizeData(scRNA_harmony1) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA(verbose=FALSE)
library(harmony)
system.time({scRNA_harmony1 <- RunHarmony(scRNA_harmony1, group.by.vars = "orig.ident")})
###问题 harmony之后的数据在哪里？
###一定要指定harmony
scRNA_harmony1 <- FindNeighbors(scRNA_harmony1, reduction = "harmony", dims = 1:15) %>% FindClusters(resolution = 0.5)
scRNA_harmony1 <- RunUMAP(scRNA_harmony1, reduction = "harmony", dims = 1:15)
plot1 =DimPlot(scRNA_harmony1, reduction = "umap",label = T) 
plot2 = DimPlot(scRNA_harmony1, reduction = "umap", group.by='orig.ident') 
#combinate
plotc <- plot1+plot2
plotc
markers <- FindAllMarkers(scRNA_harmony1, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5,test.use = "MAST")
top10 <- markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
####marker基因展示####
##系统报错改为英文
Sys.setenv(LANGUAGE = "en")
##禁止转化为因子
options(stringsAsFactors = FALSE)
##清空环境
rm(list=ls())


###加载所需要的包
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)

setwd("E:\\super.lesson\\lesson9/s9/")


load("scRNA_harmony.rdata")
###########################################################################################################
pbmc3k.final=scRNA_harmony

library(ggplot2)
library(patchwork)

features <- c("LYZ", "CCL5", "IL32", "GAPDH")

RidgePlot(pbmc3k.final, features = features, ncol = 2)

VlnPlot(pbmc3k.final, features = features, ncol = 2,pt.size=0)
?VlnPlot
VlnPlot(subset(pbmc3k.final,LYZ > 0), features ="LYZ",pt.size=0) 

FeaturePlot(pbmc3k.final, features = features,reduction = "tsne")
pbmc3k.final=RunTSNE(pbmc3k.final,reduction = "harmony",dims = 1:20)
FeaturePlot(pbmc3k.final, features = features,reduction = "tsne")

DotPlot(pbmc3k.final, features = features,scale=F)
DotPlot(pbmc3k.final, features = features,scale=F) + RotatedAxis()
?DotPlot
DoHeatmap( pbmc3k.final, features = features, size = 3)
DoHeatmap( pbmc3k.final, features = features, size = 3,slot="data")

DoHeatmap(subset(pbmc3k.final, downsample = 100), features = features, size = 3)
?DoHeatmap

FeaturePlot(pbmc3k.final, features = "MS4A1")

FeaturePlot(pbmc3k.final, features = "MS4A1", min.cutoff = 1, max.cutoff = 2)


FeaturePlot(pbmc3k.final, features = c("MS4A1", "GAPDH"), min.cutoff = "q10", max.cutoff = "q90")

FeaturePlot(pbmc3k.final, features = c("MS4A1", "CD79A"), blend = TRUE)

FeaturePlot(pbmc3k.final, features = c("MS4A1", "CD79A"), split.by = "orig.ident")


plot1 <- DimPlot(pbmc3k.final)
# Create scatter plot with the Pearson correlation value as the title
plot2 <- FeatureScatter(pbmc3k.final, feature1 = "LYZ", feature2 = "CCL5")
# Combine two plots
plot1 + plot2

baseplot <- DimPlot(pbmc3k.final, reduction = "umap")
# Add custom labels and titles
baseplot + labs(title = "huage PBMCs")+xlab("x1")
BiocManager::install("ggmin")
baseplot + ggmin::theme_powerpoint()
#########################################################################################################



##系统报错改为英文
Sys.setenv(LANGUAGE = "en")
##禁止转化为因子
options(stringsAsFactors = FALSE)
##清空环境
rm(list=ls())

setwd("E:\\super.lesson\\lesson7")
###加载所需要的包
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(harmony)
library(cowplot)

dir=c("CAFs.1/","CAFs.2/","dapi1/","dapi2/")
dir=c("CAFs.1/","CAFs.2/","dapi1/","dapi2/")
names(dir) = c('CAF1',  'CAF2', 'DapiNeg1',"DapiNeg2")      



counts <- Read10X(data.dir =dir)
scRNA1 = CreateSeuratObject(counts,min.cells = 3, min.features = 200)

scRNA1[["percent.mt"]] <- PercentageFeatureSet(scRNA1, pattern = "^mt-")



VlnPlot(scRNA1,
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt" ), 
        
        pt.size = 0.01, #不需要显示点，可以设置pt.size = 0
        ncol = 3) 

scRNA2 <- subset(scRNA1, subset = nFeature_RNA > 500 & 
                   percent.mt < 20 &   nCount_RNA > 1000)



scRNA3=SplitObject(scRNA2,split.by = "orig.ident")

ifnb=scRNA2
ifnb[["RNA"]] <- split(ifnb[["RNA"]], f = ifnb$orig.ident)
ifnb

##Perform analysis without integration
# run standard anlaysis workflow
ifnb <- NormalizeData(ifnb)
ifnb <- FindVariableFeatures(ifnb)
ifnb <- ScaleData(ifnb)
ifnb <- RunPCA(ifnb)
ifnb <- FindNeighbors(ifnb, dims = 1:30, reduction = "pca")
ifnb <- FindClusters(ifnb, resolution = 1, cluster.name = "unintegrated_clusters")
ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated")
DimPlot(ifnb, reduction = "umap.unintegrated", group.by = c("orig.ident", "seurat_clusters"))

##############################################################################
##############################################################################
##############################################################################

## Perform integration
ifnb <- IntegrateLayers(object = ifnb, method = CCAIntegration, orig.reduction = "pca", new.reduction = "integrated.cca",
                        verbose =T)

# re-join layers after integration
ifnb[["RNA"]] <- JoinLayers(ifnb[["RNA"]])

ifnb <- FindNeighbors(ifnb, reduction = "integrated.cca", dims = 1:30)
ifnb <- FindClusters(ifnb, resolution = 1)

ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = "integrated.cca")
# Visualization
DimPlot(ifnb, reduction = "umap", group.by = c("orig.ident","seurat_clusters"))

###################################################################
scRNA1=ifnb

DefaultAssay(scRNA1) <- "RNA"
##BiocManager::install("SingleR")
library(SingleR)
load("F:/ref.data/ref_Mouse_all.RData")
refdata <- ref_Mouse
###把rna的转录表达数据提取
testdata=LayerData(scRNA1, assay="RNA", layer='data')

###把scRNA数据中的seurat_clusters提取出来，注意这里是因子类型的
clusters <- scRNA1@meta.data$seurat_clusters
###开始用singler分析
cellpred <- SingleR(test = testdata, ref = refdata, labels = refdata$label.main, 
                    method = "cluster", clusters = clusters, 
                    assay.type.test = "logcounts", assay.type.ref = "logcounts")

celltype = data.frame(ClusterID=rownames(cellpred), celltype=cellpred$labels, stringsAsFactors = FALSE)
scRNA1@meta.data$celltype = "NA"
for(i in 1:nrow(celltype)){
  scRNA1@meta.data[which(scRNA1@meta.data$seurat_clusters == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]
}



DimPlot(scRNA1, reduction = "umap", group.by = "celltype",label = T)
DimPlot(scRNA1, reduction = "umap",label = T)

getwd()
setwd("E:/super.lesson/lesson11/s11/")
save(scRNA1,file = "scRNA1.rdata")

load("scRNA1.rdata")
#################################################################################################
##scRNA1@active.ident=scRNA1@meta.data$celltype

my36colors <-c('#E5D2DD', '#53A85F', '#F1BB72', '#F3B1A0', '#D6E7A3', '#57C3F3', '#476D87',
               '#E95C59', '#E59CC4', '#AB3282', '#23452F', '#BD956A', '#8C549C', '#585658',
               '#9FA3A8', '#E0D4CA', '#5F3D69', '#C5DEBA', '#58A4C3', '#E4C755', '#F7F398',
               '#AA9A59', '#E63863', '#E39A35', '#C1E6F3', '#6778AE', '#91D0BE', '#B53E2B',
               '#712820', '#DCC1DD', '#CCE0F5',  '#CCC9E6', '#625D9E', '#68A180', '#3A6963',
               '#968175'
)
DimPlot(scRNA1,group.by = "seurat_clusters",label=T,cols = my36colors,reduction = "umap")
DimPlot(scRNA1,  label = T,reduction = "umap")


DimPlot(scRNA1,group.by = "celltype",reduction = "tsne")
DimPlot(scRNA1,group.by = "celltype",reduction = "umap")
DimPlot(scRNA1 )
DimPlot(scRNA1 ,group.by = "celltype")


colnames(scRNA1@meta.data)
Idents(scRNA1)= "celltype"
DimPlot(scRNA1)
Idents(scRNA1)="orig.ident"
DimPlot(scRNA1)

Idents(scRNA1)= "celltype"
degs <- FindAllMarkers(scRNA1, logfc.threshold = 0.5,
                       test.use = "roc", 
                       return.thresh = 0.25, 
                       min.pct = 0.3, only.pos = T) 

degs_sig <- degs %>% 
  filter(pct.1 > 0.3 &
           power > 0.25) %>%
  filter(cluster != "other") %>%
  arrange(cluster, -power)  

# select degs for heatmap
degs_top50 <- degs_sig %>% 
  #  filter(cluster!="other") %>%
  group_by(cluster) %>% 
  top_n(50, power) %>%
  top_n(50, avg_diff) %>%
  arrange(cluster, -power)


avgData <- scRNA1@assays$RNA@data[degs_top50$gene,] %>% 
  apply(1, function(x){
    tapply(x, scRNA1$celltype, mean) # ExpMean
  }) %>% t


phData <- MinMax(scale(avgData), -2, 2) # z-score
rownames(phData) <- 1:nrow(phData)

##install.packages("pheatmap")
library(pheatmap)

phres <- pheatmap(
  phData, 
  color = colorRampPalette(c("darkblue", "white", "red3"))(99), #配色
  scale = "row",
  cluster_rows = F, #不按行聚类
  cluster_cols = T, #按列聚类
  clustering_method = "complete",
  show_rownames = F, #显示cluster名
  annotation_row = data.frame(cluster = degs_top50$cluster), 
)  

phData1= phData[, c("Fibroblasts","Adipocytes","Macrophages","Granulocytes","Monocytes","T cells")] 


phres <- pheatmap(
  phData1, 
  color = colorRampPalette(c("darkblue", "white", "red3"))(99), #配色
  scale = "row",
  cluster_rows = F, #不按行聚类
  cluster_cols = F, #按列聚类
  clustering_method = "complete",
  show_rownames = F, #显示cluster名
  annotation_row = data.frame(cluster = degs_top50$cluster), 
) 

phres
########################################################################################################
###################################################################################################


load("scRNA1.rdata")

Idents(scRNA1)="celltype"

scRNA1=scRNA2

VlnPlot(scRNA1,features = "Gapdh")
scRNA1@active.ident=factor(scRNA1@active.ident,levels = c( "T cells","Fibroblasts" ,
                                                           "Granulocytes", "Macrophages",   "Monocytes","Adipocytes"))
scRNA1$celltype1=scRNA1@active.ident

DimPlot(scRNA1, reduction = "umap", group.by = "celltype1",label = T)
DimPlot(scRNA1  )
VlnPlot(scRNA1,features = "Gapdh")


DotPlot(scRNA1,features = c("Cfd","S100a8","Gapdh"))



scRNA1@active.ident=factor(scRNA1@active.ident,levels = c("Adipocytes","Fibroblasts" , "Granulocytes", "Macrophages",   "Monocytes","T cells"))
table(scRNA1@active.ident)


marker=FindAllMarkers(scRNA1,logfc.threshold = 0.5)

write.csv(marker,file = "marker.csv")

top10 <-  marker  %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)

scRNA1 <-  ScaleData(scRNA1,features = rownames(scRNA1))
DoHeatmap(scRNA1,features = top10$gene,label = F,slot = "scale.data")
table(scRNA1@active.ident)
DoHeatmap( subset(scRNA1,downsample=300) ,features = top10$gene,label = F,slot = "scale.data")


table(scRNA1$celltype)
scRNA2=scRNA1

table(scRNA1@active.ident)
scRNA1=subset(scRNA1, downsample = 150)
library(pheatmap)

colanno=scRNA1@meta.data 
colanno$barcode=rownames(colanno)
colanno=colanno%>%arrange(celltype)
rownames(colanno)=colanno$barcode
colanno$barcode=NULL



colanno1=colanno[,6]
colanno1=as.data.frame(colanno1)
rownames(colanno1)=rownames(colanno)
colnames(colanno1)="celltype"

rowanno=top10
colnames(top10)
rowanno=rowanno%>%arrange(cluster)

mat4=scRNA1[["RNA"]]@scale.data[rowanno$gene,rownames(colanno1)]
mat4[mat4>=2.5]=2.5
mat4[mat4 < (-1.5)]= -1  

pheatmap(mat4,cluster_rows = F,cluster_cols = F,
         show_colnames = F,
         annotation_col = colanno1,
         gaps_row=as.numeric(cumsum(table(rowanno$cluster))[-6]),
         gaps_col=as.numeric(cumsum(table(colanno$celltype))[-6]) 
         
)



pheatmap(mat4,cluster_rows = F,cluster_cols = F,
         show_colnames = F,
         annotation_col = colanno1,
         gaps_row=as.numeric(cumsum(table(rowanno$cluster))[-6]),
         gaps_col=as.numeric(cumsum(table(colanno$celltype))[-6]),
         color = colorRampPalette(c("darkblue", "white", "red3"))(99)
         
)



pheatmap(mat4,cluster_rows = F,cluster_cols = F,
         show_colnames = F,
         annotation_col = colanno1,
         gaps_row=as.numeric(cumsum(table(rowanno$cluster))[-6]),
         gaps_col=as.numeric(cumsum(table(colanno$celltype))[-6]) ,
         filename="marker.heatmap.pdf",width=11,height = 7
)


################################################################################################


######################################################################################################
VlnPlot(scRNA1, features = top10$gene[1:3], pt.size = 0, ncol = 1)+
  scale_x_discrete("")+
  theme(
    axis.text.x.bottom = element_blank()
  )


top10 <-  marker  %>% group_by(cluster) %>% top_n(n = 2, wt = avg_log2FC)


library(reshape2)
vln.df=as.data.frame(scRNA1[["RNA"]]@data[top10$gene,])
vln.df$gene=rownames(vln.df)
vln.df=melt(vln.df,id="gene")
colnames(vln.df)[c(2,3)]=c("barcode","exp")

anno=scRNA1@meta.data
anno$barcode=rownames(anno)


vln.df=inner_join(vln.df,anno,by="barcode")
##vln.df$gene=factor(vln.df$gene,levels = top10$gene[1:7]) #为了控制画图的基因顺序

vln.df%>%ggplot(aes(celltype,exp))+geom_violin(aes(fill=gene),scale = "width")+
  facet_grid(vln.df$gene~.,scales = "free_y")+
  scale_fill_brewer(palette = "Set3",direction = 1)+
  scale_x_discrete("")+scale_y_continuous("")+
  theme_classic()+
  theme(
    axis.text.x.bottom = element_text(angle = 45,hjust = 1,vjust = 1),
    panel.grid.major = element_blank(),panel.grid.minor = element_blank(),
    legend.position = "none"
  )



###########################################################################################################
## 
top10 <-  marker  %>% group_by(cluster) %>% top_n(n = 2, wt = avg_log2FC)
DotPlot(scRNA1, features = top10$gene,cols = c("lightgrey", "#FF00FF"))+
  scale_x_discrete("huage")+scale_y_discrete("")+theme_classic()+RotatedAxis()
# 
?DotPlot
bubble.df=as.matrix(scRNA1[["RNA"]]@data[ top10$gene,])
bubble.df=t(bubble.df)
bubble.df=as.data.frame(scale(bubble.df))
bubble.df$CB=rownames(bubble.df)
meta=scRNA1@meta.data[,c(1,6)]
bubble.df=merge(bubble.df,meta,by.x = "CB",by.y = 0)
bubble.df$CB=NULL

celltype_v=c()
gene_v=c()
mean_v=c()
ratio_v=c()
for (i in unique(bubble.df$celltype)) {
  bubble.df_small=bubble.df%>%filter(celltype==i)
  for (j in top10$gene) {
    exp_mean=mean(bubble.df_small[,j])
    exp_ratio=sum(bubble.df_small[,j] > min(bubble.df_small[,j])) / length(bubble.df_small[,j])
    celltype_v=append(celltype_v,i)  ##Add elements to a vector.
    gene_v=append(gene_v,j)
    mean_v=append(mean_v,exp_mean)
    ratio_v=append(ratio_v,exp_ratio)
  }
}

plotdf=data.frame(
  celltype=celltype_v,
  gene=gene_v,
  exp=mean_v,
  ratio=ratio_v
)
library(RColorBrewer)
plotdf$celltype=factor(plotdf$celltype,levels = sort(unique(plotdf$celltype)))
plotdf$gene=factor(plotdf$gene,levels = rev(as.character(top10$gene[1:10])))
plotdf$exp=ifelse(plotdf$exp>3,3,plotdf$exp)
plotdf%>%ggplot(aes(x=celltype,y=gene,size=ratio,color=exp))+geom_point()+
  scale_x_discrete(" ")+scale_y_discrete(" ")+
  scale_color_gradientn(colours = rev(c("#FFD92F","#FEE391",brewer.pal(11, "Spectral")[7:11])))+
  scale_size_continuous(limits = c(0,1))+theme_classic()+
  theme(
    axis.text.x.bottom = element_text(hjust =1, vjust = 1, angle = 90)
  )






################################################################################
scRNA1=scRNA2

FeaturePlot(scRNA1,features = "Mzb1",reduction = "tsne",pt.size = 1,split.by = "orig.ident")
FeaturePlot(scRNA1,features = "S100a9",reduction = "tsne",pt.size = 1 )

FeaturePlot(scRNA1,features = "Rbp1",reduction = "tsne",pt.size = 1)+
  scale_x_continuous("")+scale_y_continuous("")+
  theme_bw()+ 
  theme(  
    panel.grid.major = element_blank(),panel.grid.minor = element_blank(),  
    axis.ticks = element_blank(),axis.text = element_blank(),  
    legend.position = "none",  
    plot.title = element_text(hjust = 0.5,size=14)  
  )

#### 

mat1=as.data.frame(scRNA1[["RNA"]]@data["Rbp1",])
colnames(mat1)="exp"
mat2=Embeddings(scRNA1,"tsne")
mat3=merge(mat2,mat1,by="row.names")


mat3%>%ggplot(aes(tSNE_1,tSNE_2))+geom_point(aes(color=exp))+
  scale_color_gradient(low = "grey",high ="#1B9E77")+theme_bw()+ 
  theme(  
    panel.grid.major = element_blank(),panel.grid.minor = element_blank(),  
    axis.ticks = element_blank(),axis.text = element_blank(),  
    legend.position = "none",  
    plot.title = element_text(hjust = 0.5,size=14)  
  )+
  scale_x_continuous("")+scale_y_continuous("")+labs(title= "Rbp1")




library(ggpubr)

VlnPlot( scRNA1 , "Rbp1",group.by = "orig.ident")+ 
  theme_bw()+stat_compare_means(method = 't.test')+geom_boxplot()

VlnPlot(subset(scRNA1,Rbp1 > 0 ), "Rbp1",group.by = "orig.ident")+ 
  theme_bw()+stat_compare_means(method = 't.test')+geom_boxplot()

sc.FURIN=subset(scRNA1,Rbp1 > 0 )
FURIN.exp=sc.FURIN@assays$RNA@data["Rbp1",]
FURIN.exp.m= sc.FURIN@meta.data
table(sc.FURIN$orig.ident)
FURIN.exp.m$exp=FURIN.exp
FURIN.exp.m$Cohort=factor(FURIN.exp.m$orig.ident,
                          levels = c("DapiNeg1","DapiNeg2","CAF1",'CAF2'))
write.csv(FURIN.exp.m,file = "FURIN.exp.m.csv")
colnames(FURIN.exp.m)
library(ggplot2)
library("ggsignif")
my_comparisons=list(c("DapiNeg1","CAF1"),c("DapiNeg2",'CAF2'),
                    c("DapiNeg2" ,"CAF1"))

ggplot(FURIN.exp.m,aes(Cohort,exp,fill=Cohort)) +
  geom_violin()+theme_classic()+
  theme(plot.title=element_text(size = 15,face="bold"),
        axis.text.x=element_text(size=15,face="bold",angle=25,hjust = 1,vjust = 1),
        axis.text.y=element_text(size=18,face="bold"),
        axis.title.x=element_text(size = 0,vjust = 1,face="bold"),
        axis.title.y=element_text(size = 15,face="bold"))+
  labs(y= 'Expression',x="Group")+
  geom_signif(comparisons = my_comparisons,step_increase = 0.1,
              map_signif_level = F,test = t.test,size=1,textsize = 6)+
  geom_jitter(shape=16, position=position_jitter(0.2))+
  ggtitle("Rbp1")+
  theme(plot.title = element_text(size =18,hjust = 0.5))+
  guides(fill=guide_legend(title = " "))+ ##更改legend名字
  ##如果是color分组 需要 guides(color=guide_legend(title = "Group")) 
  theme(axis.line.x=element_line(linetype=1,color="black",size=1))+
  theme(axis.line.y=element_line(linetype=1,color="black",size=1))+
  theme(legend.text = element_text(size = 15) ) ##legend字体变大
####差异分析####
##系统报错改为英文
Sys.setenv(LANGUAGE = "en")
##禁止转化为因子
options(stringsAsFactors = FALSE)
##清空环境
rm(list=ls())
library(dplyr)
library(Seurat)
library(patchwork)
library(reshape2)
library(RColorBrewer)
library(ggplot2)
library(ggrepel)  
library(magrittr)
library(data.table)
library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)

setwd("E:/super.lesson/lesson12/s12/")
load("7.13.scRNA_harmony.rdata")

DimPlot(scRNA_harmony,group.by = "orig.ident")

DimPlot(scRNA_harmony,group.by = "celltype")


setwd("E:/super.lesson/lesson13/s13/")
sc.combined=scRNA_harmony

table(sc.combined@meta.data$celltype)
table(sc.combined@meta.data$orig.ident)
type=c("Chondrocytes","Endothelial_cells","Fibroblasts",
       "Macrophage","Monocyte", "T_cells", 
       "Tissue_stem_cells")

type=unique(sc.combined@meta.data$celltype)

dir.create("deg/")
setwd("deg/")




#library(future)
#plan("multiprocess", workers =5)
#options(future.globals.maxSize = 2000 * 1024^2)

r.deg=data.frame()
table(sc.combined@meta.data$orig.ident)

for (i in 1:length(type)) {
  Idents(sc.combined)="celltype"
  deg=FindMarkers(sc.combined,ident.1 = "sample2",ident.2 = "sample21",
                  group.by = "orig.ident",subset.ident =type[i]   )
  
  write.csv(deg,file = paste0( type[i],'deg.csv') )
  deg$gene=rownames(deg)
  deg$celltype=type[i]
  deg$unm=i-1
  r.deg=rbind(deg,r.deg)
  
}

Idents(sc.combined)="celltype"
deg=FindMarkers(sc.combined,ident.1 = "sample_11",ident.2 = "sample_3",
                group.by = "orig.ident",subset.ident =type[2]   )


table(r.deg$unm) 
#############################################################################

# 根据自己计算的marker基因数量确定log2FC的阈值，这里先定为1.5
r.deg <- subset(r.deg, p_val_adj < 0.05 & abs(avg_log2FC) > 0.5)
r.deg$threshold <- as.factor(ifelse(r.deg$avg_log2FC > 0 , 'Up', 'Down'))
dim(r.deg)

r.deg$adj_p_signi <- as.factor(ifelse(r.deg$p_val_adj < 0.01 , 'Highly', 'Lowly'))
r.deg$thr_signi <- paste0(r.deg$threshold, "_", r.deg$adj_p_signi)
r.deg$unm %<>% as.vector(.) %>% as.numeric(.)

##自定义显示想要展示的基因名
##这里挑选log2FC为top5的基因进行展示

top_up_label <- r.deg %>% 
  subset(., threshold%in%"Up") %>% 
  group_by(unm) %>% 
  top_n(n = 5, wt = avg_log2FC) %>% 
  as.data.frame()

top_down_label <- r.deg %>% 
  subset(., threshold %in% "Down") %>% 
  group_by(unm) %>% 
  top_n(n = -5, wt = avg_log2FC) %>% 
  as.data.frame()

top_label <- rbind(top_up_label,top_down_label)
top_label$thr_signi %<>% 
  factor(., levels = c("Up_Highly","Down_Highly","Up_Lowly","Down_Lowly"))

# 保存到文件，便于小白套用格式
#write.csv(top_label, "easy_input_label.csv", quote = F)
##也可以基于output_pbmc.markers.csv文件，手动挑选出想要标注名字的基因，
#例如标注参与某一通路的基因，然后将文件命名为easy_input_label.csv


colnames(r.deg)
### 准备绘制暗灰色背景所需数据 
background_position <- r.deg %>%
  dplyr::group_by(unm) %>%
  dplyr::summarise(Min = min(avg_log2FC) - 0.2, Max = max(avg_log2FC) + 0.2) %>%
  as.data.frame()
## `summarise()` ungrouping output (override with `.groups` argument)
background_position$unm %<>% as.vector(.) %>% as.numeric(.)
background_position$start <- background_position$unm - 0.4
background_position$end <- background_position$unm + 0.4

### 准备绘制中间区域cluster彩色bar所需数据
cluster_bar_position <- background_position
cluster_bar_position$start <- cluster_bar_position$unm - 0.5
cluster_bar_position$end <- cluster_bar_position$unm + 0.5
cluster_bar_position$unm %<>% 
  factor(., levels = c(0:max(as.vector(.))))

## 设置填充颜色
cols_thr_signi <- c("Up_Highly" = "#d7301f",
                    "Down_Highly" = "#225ea8",
                    "Up_Lowly" = "black",
                    "Down_Lowly" = "black")
cols_cluster <- c("0" = "#35978f",
                  "1" = "#8dd3c7",
                  "2" = "#ffffb3",
                  "3" = "#bebada",
                  "4" = "#fb8072",
                  "5" = "#80b1d3",
                  "6" = "#fdb462","7" = "#925bea","8" = "#db5e92" 
)

p= ggplot() +
  geom_rect(data = background_position, aes(xmin = start, xmax = end, ymin = Min,
                                            ymax = Max),
            fill = "#525252", alpha = 0.1) + ###添加灰色背景色
  geom_jitter(data = r.deg, aes(x =unm, y = avg_log2FC, colour = thr_signi),
              size = 1,position = position_jitter(seed = 1)) +
  scale_color_manual(values = cols_thr_signi) +
  scale_x_continuous(limits = c(-0.5, max(r.deg$unm) + 0.5),
                     breaks = seq(0, max(r.deg$unm), 1),
                     label = seq(0, max(r.deg$unm),1)) + #修改坐标轴显示刻度
  
  # 根据top_label标注基因名
  geom_text_repel(data = top_label, aes(x =unm, y = avg_log2FC, label = gene),
                  position = position_jitter(seed = 1), show.legend = F, size = 2.5,
                  box.padding = unit(0, "lines")) +
  
  geom_rect(data = cluster_bar_position, aes(xmin = start, xmax = end, ymin = -0.4,
                                             ymax = 0.4, fill = unm), color = "black", alpha = 1, show.legend = F) +
  scale_fill_manual(values = cols_cluster) +
  labs(x = "Cluster", y = "average log2FC") +
  theme_bw()

plot1 <- p + theme(panel.grid.minor = element_blank(), ##去除网格线
                   panel.grid.major = element_blank(),
                   axis.text.y = element_text(colour = 'black', size = 14),
                   axis.text.x = element_text(colour =c("#89288F","#89288F","#F47D2B","#F47D2B","#FF00FF",'black','black'), size = 14, vjust = 59.5), #调整x轴坐标,vjust的值按照最终结果稍加调整
                   panel.border = element_blank(), ## 去掉坐标轴
                   axis.ticks.x = element_blank(), ## 去掉的坐标刻度线
                   axis.line.y = element_line(colour = "black")) #添加y轴坐标轴

plot1
?element_text
ggsave(filename = "deg_pointplot.pdf", plot = plot1, width = 9, height = 6)
####通路富集####
##系统报错改为英文
Sys.setenv(LANGUAGE = "en")
##禁止转化为因子
options(stringsAsFactors = FALSE)
##清空环境
rm(list=ls())

setwd("E:\\super.lesson\\lesson12/s12/")
###加载所需要的包
library(Seurat)
library(tidyverse)
library(dplyr)
library(patchwork)
library(harmony)
library(cowplot)
library(ggplot2)
load("7.13.scRNA_harmony.rdata")



setwd("E:\\super.lesson\\lesson14/s14/")
##BiocManager::install("AUCell")
library(AUCell)
library(ggplot2)
library(Seurat)
##mn BiocManager::install("clusterProfiler")
library(clusterProfiler)

sc.id=sample(colnames(scRNA_harmony),1500)
sc2=scRNA_harmony[,sc.id]
##install.packages("doParallel")
##install.packages("doRNG")
exp=GetAssayData(sc2,slot = "data")
cells_rankings <- AUCell_buildRankings(exp,  nCores=6, plotStats=TRUE) 

cells_rankings

c2 <- read.gmt("c2.cp.kegg_medicus.v2023.2.Hs.symbols .gmt") 
geneSets <- lapply(unique(c2$term), function(x){print(x);c2$gene[c2$term == x]})
names(geneSets) <- unique(c2$term)
?AUCell_calcAUC
cells_AUC <- AUCell_calcAUC(geneSets, cells_rankings,nCores =1,
                            aucMaxRank=nrow(cells_rankings)*0.1)



grep("OX",rownames(cells_AUC@assays@data$AUC),value = T)

geneSet <- "KEGG_MEDICUS_REFERENCE_BETA_OXIDATION" 
aucs <- as.numeric(getAUC(cells_AUC)[geneSet, ])
sc2$AUC <- aucs
df<- data.frame(sc2@meta.data, sc2@reductions$umap@cell.embeddings)
colnames(df)
class_avg <- df %>%
  group_by(celltype) %>%
  summarise(
    umap_1 = median(umap_1),
    umap_2 = median(umap_2)
  )

ggplot(df, aes(umap_1, umap_2))  +
  geom_point(aes(colour  = AUC)) + viridis::scale_color_viridis(option="D") +
  ggrepel::geom_label_repel(aes(label = celltype),
                            data = class_avg,
                            size = 3,
                            label.size = 1,
                            segment.color = NA
  )+   theme(legend.position = "none") + theme_bw() + facet_grid(.~orig.ident)

colnames(df)

library(viridis)
ggplot(data.frame(sc2@meta.data,sc2@reductions$umap@cell.embeddings), aes(umap_1, umap_2, color=AUC)
) + geom_point( size=1.5
) + scale_color_viridis(option="A")  + theme_light(base_size = 26) + facet_grid(.~orig.ident)

ggplot(data.frame(cd8.seurat@meta.data, cd8.seurat@dr$umap@cell.embeddings), aes(UMAP1, UMAP2, color=AUC)
) + geom_point( size=1.5
) + scale_color_viridis(option="A")  + theme_light(base_size = 26) + facet_grid(.~Type)







##install.packages("msigdbr")
library(msigdbr)
msigdbr_species()
msigdbr_collections()

m_df<- msigdbr(species = "Homo sapiens",  category = "C2", subcategory = "KEGG")
fgsea_sets<- m_df %>% split(x = .$gene_symbol, f = .$gs_name)



#############################################################################################
###  gsva
library('GSEABase')
library(GSVA)
library(msigdbr)
m_df<- msigdbr(species ="Homo sapiens",  category = "H" )
geneSets <- m_df %>% split(x = .$gene_symbol, f = .$gs_name)
colnames(scRNA_harmony@meta.data)
table(scRNA_harmony$celltype)
Idents(scRNA_harmony)="celltype"
?AverageExpression
exp=AverageExpression(scRNA_harmony) 
exp=exp[["RNA"]]
exp=as.matrix(exp)

?gsva
GSVA_hall <- gsva(expr=as.matrix(exp), 
                  gset.idx.list=geneSets, 
                  mx.diff=T, # 数据为正态分布则T，双峰则F
                  kcdf="Gaussian", #CPM, RPKM, TPM数据就用默认值"Gaussian"， read count数据则为"Poisson"，
                  parallel.sz=4) # 并行线程数目
head(GSVA_hall)
?pheatmap::pheatmap
pheatmap::pheatmap(GSVA_hall[1:20,], #热图的数据
                   cluster_rows = T,#行聚类
                   cluster_cols =T,#列聚类，可以看出样本之间的区分度
                   
                   show_colnames=T,
                   scale = "row", #以行来标准化，这个功能很不错
                   color =colorRampPalette(c("blue", "white", "red"))(100))




exp=AverageExpression(scRNA_harmony,add.ident = "orig.ident") 
exp=exp[["RNA"]]

counts2=exp[,c(1:6)]

GSVA_hall <- gsva(expr=as.matrix(counts2), 
                  gset.idx.list=geneSets, 
                  mx.diff=T, # 数据为正态分布则T，双峰则F
                  kcdf="Gaussian", #CPM, RPKM, TPM数据就用默认值"Gaussian"， read count数据则为"Poisson"，
                  parallel.sz=4) # 并行线程数目
head(GSVA_hall)

pheatmap::pheatmap(GSVA_hall, #热图的数据
                   cluster_rows = T,#行聚类
                   cluster_cols =F,#列聚类，可以看出样本之间的区分度
                   
                   show_colnames=T,
                   scale = "row", #以行来标准化，这个功能很不错
                   color =colorRampPalette(c("#FF7744", "white","#AAAAAA","#0044BB"))(100))

#################################################################################################
#################################################################################################
############################################################################################

##install.packages("msigdbr")



##BiocManager::install("GSVA")
library('GSEABase')
library(GSVA)
library(msigdbr)
m_df<- msigdbr(species ="Homo sapiens",  category = "H" )
geneSets <- m_df %>% split(x = .$gene_symbol, f = .$gs_name)

table(scRNA_harmony$celltype,scRNA_harmony$orig.ident)

Idents(scRNA_harmony)="celltype"
sc.b=subset(scRNA_harmony,ident="Endothelial_cells")
table(sc.b$orig.ident)
Idents(sc.b)="orig.ident"
sc.b=subset(sc.b,ident=c("sample2","sample21"))
table(sc.b$orig.ident)
exp=GetAssayData(sc.b,slot = "data")
exp=as.matrix(exp)


GSVA_hall <- gsva(expr=exp, 
                  gset.idx.list=geneSets, 
                  mx.diff=T, # 数据为正态分布则T，双峰则F
                  kcdf="Gaussian", #CPM, RPKM, TPM数据就用默认值"Gaussian"， read count数据则为"Poisson"，
                  parallel.sz=4) # 并行线程数目
head(GSVA_hall)

## limma差异通路分析

#BiocManager::install('limma')
library(limma)
# 设置或导入分组

group <- factor(sc.b@meta.data$orig.ident, levels = c( 'sample2','sample21'))
design <- model.matrix(~0+group)
colnames(design) = levels(factor(group))
rownames(design) = colnames(GSVA_hall)
design
# Tunor VS Normal
compare <- makeContrasts(sample2 - sample21, levels=design)
fit <- lmFit(GSVA_hall, design)
fit2 <- contrasts.fit(fit, compare)
fit3 <- eBayes(fit2)
Diff <- topTable(fit3, coef=1, number=200)
head(Diff)

## 发散条形图绘制
## barplot
dat_plot <- data.frame(id = row.names(Diff),
                       t = Diff$t)
# 去掉"HALLMARK_"
library(stringr)
dat_plot$id <- str_replace(dat_plot$id , "HALLMARK_","")
# 新增一列 根据t阈值分类
dat_plot$threshold = factor(ifelse(dat_plot$t  >-1, ifelse(dat_plot$t >= 1 ,'Up','NoSignifi'),'Down'),levels=c('Up','Down','NoSignifi'))
# 排序
dat_plot <- dat_plot %>% arrange(t)
# 变成因子类型
dat_plot$id <- factor(dat_plot$id,levels = dat_plot$id)
# 绘制
library(ggplot2)

##install.packages("ggthemes")
library(ggthemes)
# install.packages("ggprism")
library(ggprism)
p <- ggplot(data = dat_plot,aes(x = id,y = t,fill = threshold)) +
  geom_col()+
  coord_flip() +
  scale_fill_manual(values = c('Up'= '#36638a','NoSignifi'='#cccccc','Down'='#7bcd7b')) +
  geom_hline(yintercept = c(-1,1),color = 'white',size = 0.5,lty='dashed') +
  xlab('') + 
  ylab('t value of GSVA score, S2 VS S1') + #注意坐标轴旋转了
  guides(fill=F)+ # 不显示图例
  theme_prism(border = T) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )
p
# 添加标签

# 小于-1的数量
low1 <- dat_plot %>% filter(t < -21) %>% nrow()
# 小于0总数量
low0 <- dat_plot %>% filter( t < 0) %>% nrow()
# 小于1总数量
high0 <- dat_plot %>% filter(t < 1) %>% nrow()
# 总的柱子数量
high1 <- nrow(dat_plot)

# 依次从下到上添加标签
p <- p + geom_text(data = dat_plot[1:low1,],aes(x = id,y = 0.1,label = id),
                   hjust = 0,color = 'black') + # 小于-1的为黑色标签
  geom_text(data = dat_plot[(low1 +1):low0,],aes(x = id,y = 0.1,label = id),
            hjust = 0,color = 'grey') + # 灰色标签
  geom_text(data = dat_plot[(low0 + 1):high0,],aes(x = id,y = -0.1,label = id),
            hjust = 1,color = 'grey') + # 灰色标签
  geom_text(data = dat_plot[(high0 +1):high1,],aes(x = id,y = -0.1,label = id),
            hjust = 1,color = 'black') # 大于1的为黑色标签

p

ggsave("gsva_bar.pdf",p,width = 8,height  = 8)




#######################################################################################
table(scRNA_harmony$orig.ident)
table(scRNA_harmony$celltype,scRNA_harmony$orig.ident)
degdf <- FindMarkers(scRNA_harmony,ident.1 = "sample2",ident.2 = "sample21", 
                     logfc.threshold = 0.5,group.by = "orig.ident",
                     ident=1,subset.ident = "Chondrocytes",min.pct = 0.4)

degdf1=filter(degdf,p_val_adj<0.01)
##BiocManager::install("org.Mm.eg.db")

library(org.Hs.eg.db)
library(clusterProfiler)
degs.list=rownames(degdf)
erich.go.BP = enrichGO(gene =degs.list,
                       OrgDb = org.Hs.eg.db,
                       keyType = "SYMBOL",
                       ont = "BP",
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.05)
dotplot(erich.go.BP,showCategory = 10 )
?dotplot
barplot(erich.go.BP,showCategory = 8)
erich.go.BP=erich.go.BP@result
write.table(erich.go.BP,"7.29.erich.go.BP.deg.con.hf.txt",sep = "\t",col.names = NA)


######################################################################
library(msigdbr)
msigdbr_species()
msigdbr_collections()
##pathway=read.gmt("c2.cp.kegg.v7.5.1.symbols.gmt")
library(msigdbr)
m_df.h <- msigdbr(species ="Homo sapiens",  category = "H" )
m_df.h = m_df.h[,c(3,4)] 

?enricher
res=enricher( degs.list,TERM2GENE =m_df.h )

dotplot(res)


### kegg
m_df.kegg<- msigdbr(species ="Homo sapiens",  category = "C2", subcategory = "KEGG" )
m_df.kegg = m_df.kegg[,c(3,4)] 

res.kegg=enricher( degs.list,TERM2GENE =m_df.kegg )

dotplot( res.kegg)


############################################################################################################################################
############################################################################################################################################
############################################################################################################################################

######################################################################################################


colnames(erich.go.BP)
###install.packages("GOplot")
library(GOplot)


go1=erich.go.BP[1:3,c(1,2,8,6)]
rownames(go1)=go1$ID
go=go1
###install.packages("stringr")
library(stringr)
go$geneID=str_replace_all(go$geneID,"/",",")
names(go)=c('ID','Term','Genes','adj_pval')
go$Category="BP"



x1=strsplit(go$Genes[1],split=",",fixed=T)
x2=strsplit(go$Genes[2],split=",",fixed=T)
x3=strsplit(go$Genes[3],split=",",fixed=T)
g1=c(x1[[1]],x2[[1]],x3[[1]])


genedata1=degdf[g1,]   
genedata1$ID=rownames(genedata1)
genedata2=data.frame(ID=genedata1$ID,logFC=genedata1$avg_log2FC)
#genedata=data.frame(ID=degs.list,logFC=degdf[degs.list,]$avg_log2FC)


circ <- circle_dat(go,genedata2)
##条形图
GOBar(subset(circ, category == 'BP'))
#气泡图
GOBubble(circ, labels = 3)

GOCircle(circ, nsub = 3)


chord<-chord_dat(circ, genedata2)

GOChord(chord, gene.order = 'logFC')

##基因与GO Term的热图(GOHeat)
GOHeat(chord, nlfc = 1, fill.col = c('red', 'yellow', 'green'))




#################################################################3
############################################################################################################################################
############################################################################################################################################
############################################################################################################################################
############################################################################################################################################
############################################################################################################################################
############################################################################################################################################
############################################################################################################################################
############################################################################################################################################
############################################################################################################################################


library(org.Mm.eg.db)
library(clusterProfiler)
degs.list=rownames(degdf)
erich.go.BP = enrichGO(gene =degs.list,
                       OrgDb = org.Mm.eg.db,
                       keyType = "SYMBOL",
                       ont = "BP",
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.05)
dotplot(erich.go.BP,showCategory = 10 )
?dotplot
barplot(erich.go.BP,showCategory = 8)
erich.go.BP=erich.go.BP@result
write.table(erich.go.BP,"4.7.erich.go.BP.deg.con.hf.txt",sep = "\t",col.names = NA)




kegg=read.table("4.7.go.txt",header = T,sep = "\t")
View(kegg)

k = data.frame(kegg)
library(ggplot2)
library(dplyr)
before <- as.numeric(sub("/\\d+$", "", k$GeneRatio))
after <- as.numeric(sub("^\\d+/", "", k$GeneRatio))
k$GeneRatio = before /after
font.size =10

k %>% 
  ## 对进行p值排序
  arrange(p.adjust) %>% 
  ##指定富集的通路数目
  dplyr::slice(1:14) %>% 
  ## 开始ggplot2 作图，其中fct_reorder调整因子level的顺序
  ggplot(aes(GeneRatio,forcats::fct_reorder(Description,Count)))+ 
  ## 画出点图
  geom_point(aes(color=p.adjust, size = Count)) +
  ## 调整颜色，guide_colorbar调整色图的方向
  scale_color_continuous(low="red", high="blue", guide=guide_colorbar(reverse=TRUE))+
  ## 调整泡泡的大小
  scale_size_continuous(range=c(3, 8))+
  ## 如果用ylab("")或出现左侧空白
  labs(y=NULL) +
  ## 如果没有这一句，上方会到顶
  ggtitle("")+
  ## 设定主题
  theme_bw() +
  theme(axis.text.x = element_text(colour = "black",
                                   size = font.size, vjust =1 ),
        axis.text.y = element_text(colour = "black",
                                   size = font.size, hjust =1 ),
        axis.title = element_text(margin=margin(10, 5, 0, 0),
                                  color = "black",size = font.size),
        axis.title.y = element_text(angle=90))




erich.go.CC = enrichGO(gene =degs.list,
                       OrgDb = org.Mm.eg.db,
                       keyType = "SYMBOL",
                       ont = "CC",
                       pvalueCutoff = 0.5,
                       qvalueCutoff = 0.5)
dotplot(erich.go.CC,showCategory = 8)
?dotplot
barplot(erich.go.CC,showCategory = 8)

erich.go.MF = enrichGO(gene =degs.list,
                       OrgDb = org.Mm.eg.db,
                       keyType = "SYMBOL",
                       ont = "MF",
                       pvalueCutoff = 0.5,
                       qvalueCutoff = 0.5)
dotplot(erich.go.MF,showCategory = 8)
?dotplot
barplot(erich.go.MF,showCategory = 8)

keytypes(org.Hs.eg.db)


DEG.entrez_id = mapIds(x = org.Mm.eg.db,
                       keys =  degs.list,
                       keytype = "SYMBOL",
                       column = "ENTREZID")

## install.packages("R.utils")

library(R.utils)

R.utils::setOption("clusterProfiler.download.method","auto")

erich.kegg.res <- enrichKEGG(gene = DEG.entrez_id,
                             organism = "mmu",
                             keyType = "kegg")

dotplot(erich.kegg.res)
kegg.res.df=erich.kegg.res@result
write.table(kegg.res.df,"erich.kegg.res.txt",sep = "\t",col.names = NA)
####monocle2/3####
##系统报错改为英文
Sys.setenv(LANGUAGE = "en")
##禁止转化为因子
options(stringsAsFactors = FALSE)
##清空环境
rm(list=ls())

setwd("E:\\super.lesson\\lesson12/s12/")
load("7.13.scRNA_harmony.rdata")
library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)


setwd("E:\\super.lesson\\lesson15/s15/")
table(scRNA_harmony@meta.data$celltype)
table(scRNA_harmony@meta.data$seurat_clusters)
sc.t=scRNA_harmony[,rownames(subset(scRNA_harmony@meta.data,celltype=="T_cells"))]  

options(BioC_mirror="https://mirrors.westlake.edu.cn/bioconductor")
#BiocManager::install("monocle")
library(monocle)
Idents(scRNA_harmony)="celltype"
scRNA.Osteoclastic=subset(scRNA_harmony,ident=c("T_cells"))

##
Idents(scRNA.Osteoclastic)="orig.ident"
sc.sample21=subset(scRNA.Osteoclastic,ident="sample21")
table(scRNA.Osteoclastic$orig.ident)

######
scRNA_harmony$huage=paste0(scRNA_harmony$orig.ident,"_",scRNA_harmony$celltype)
table(scRNA_harmony$huage)
Idents(scRNA_harmony)="huage"
sc.123=subset(scRNA.Osteoclastic,ident="sample2_Chondrocytes")


data <- GetAssayData(scRNA.Osteoclastic,slot = "count")
data[1:20,1:20]

?new
pd <- new('AnnotatedDataFrame', data = scRNA.Osteoclastic@meta.data)
fData <- data.frame(gene_short_name = row.names(data), row.names = row.names(data))
fd <- new('AnnotatedDataFrame', data = fData)
monocle_cds <- newCellDataSet(data,
                              phenoData = pd,
                              featureData = fd,
                              lowerDetectionLimit = 0.5,
                              expressionFamily = negbinomial.size())



monocle_cds <- estimateSizeFactors(monocle_cds)
monocle_cds <- estimateDispersions(monocle_cds)

monocle_cds <- detectGenes(monocle_cds, min_expr = 0.1)
print(head(fData(monocle_cds)))

HSMM=monocle_cds
disp_table <- dispersionTable(HSMM)
disp.genes <- subset(disp_table, mean_expression >= 0.1 & dispersion_empirical >= 1 * dispersion_fit)$gene_id
HSMM <- setOrderingFilter(HSMM, disp.genes)
plot_ordering_genes(HSMM)


HSMM <- reduceDimension(HSMM, max_components = 2,
                        method = 'DDRTree')


HSMM <- orderCells(HSMM)
plot_cell_trajectory(HSMM, color_by = "seurat_clusters")

plot_cell_trajectory(HSMM, color_by = "celltype")

plot_cell_trajectory(HSMM, color_by = "orig.ident")
plot_cell_trajectory(HSMM, color_by = "State")




plot_cell_trajectory(HSMM, color_by = "Pseudotime")

HSMM <- orderCells(HSMM,root_state = 5)
plot_cell_trajectory(HSMM, color_by = "Pseudotime")



plot_cell_trajectory(HSMM, color_by = "celltype")
plot_cell_trajectory(HSMM, color_by = "State") +
  facet_wrap(~State, nrow = 3)

plot_cell_trajectory(HSMM, color_by = "State") +
  facet_wrap(~orig.ident )

blast_genes <- row.names(subset(fData(HSMM),
                                gene_short_name %in% c("GAPDH", "RORA")))
plot_genes_jitter(HSMM[blast_genes,],
                  grouping = "State",
                  min_expr = 0.1)



HSMM_expressed_genes <-  row.names(subset(fData(HSMM),
                                          num_cells_expressed >= 10))
HSMM_filtered <- HSMM[HSMM_expressed_genes,]
my_genes <- row.names(subset(fData(HSMM_filtered),
                             gene_short_name %in% c("YWHAB", "GAPDH", "TNNC1")))
cds_subset <- HSMM_filtered[my_genes,]
plot_genes_in_pseudotime(cds_subset, color_by = "State")

plot_genes_in_pseudotime(cds_subset, color_by =  "celltype")



genes <- c("TNNT2", "TNNC1", "CDK1")
p1 <- plot_genes_jitter(HSMM[genes,], grouping = "State", color_by = "State")
p2 <- plot_genes_violin(HSMM[genes,], grouping = "State", color_by = "State")
p3 <- plot_genes_in_pseudotime(HSMM[genes,], color_by = "State")
plotc <- p1|p2|p3
plotc 

to_be_tested <- row.names(subset(fData(HSMM),
                                 gene_short_name %in% c("MYH3", "MEF2C", "CCNB2", "TNNT1")))
cds_subset <- HSMM[to_be_tested,]

diff_test_res <- differentialGeneTest(cds_subset,
                                      fullModelFormulaStr = "~sm.ns(Pseudotime)")

diff_test_res[,c("gene_short_name", "pval", "qval")]
plot_genes_in_pseudotime(cds_subset, color_by ="State")




marker_genes <- row.names(subset(fData(HSMM),
                                 gene_short_name %in% c("MEF2C", "MEF2D", "MYF5",
                                                        "ANPEP", "PDGFRA","MYOG",
                                                        "TPM1",  "TPM2",  "MYH2",
                                                        "MYH3",  "NCAM1", "TNNT1",
                                                        "TNNT2", "TNNC1", "CDK1",
                                                        "CDK2",  "CCNB1", "CCNB2",
                                                        "CCND1", "CCNA1", "ID1")))

diff_test_res <- differentialGeneTest(HSMM[marker_genes,],
                                      fullModelFormulaStr = "~sm.ns(Pseudotime)")
sig_gene_names <- row.names(subset(diff_test_res, qval < 1))
plot_pseudotime_heatmap(HSMM[sig_gene_names,],
                        num_clusters = 4,
                        cores = 1,
                        show_rownames = T)






plot_cell_trajectory(HSMM, color_by = "State")


BEAM_res <- BEAM(HSMM, branch_point = 1, cores = 7)
BEAM_res <- BEAM_res[order(BEAM_res$qval),]
BEAM_res <- BEAM_res[,c("gene_short_name", "pval", "qval")]
plot_genes_branched_heatmap(HSMM[row.names(subset(BEAM_res,
                                                  qval < 1e-4)),],
                            branch_point = 1,
                            num_clusters = 4,
                            cores = 1,
                            use_gene_short_name = T,
                            show_rownames = T)


genes <- row.names(subset(fData(HSMM),
                          gene_short_name %in% c( "MEF2C", "CCNB2", "TNNT1")))

plot_genes_branched_pseudotime(HSMM[genes,],
                               branch_point = 1,
                               color_by = "State",
                               ncol = 1)
##mono3##
##BiocManager::install(c('BiocGenerics', 'DelayedArray', 'DelayedMatrixStats',
'limma', 'S4Vectors', 'SingleCellExperiment',
'SummarizedExperiment', 'batchelor', 'Matrix.utils'))



## install.packages("devtools")
## devtools::install_github('cole-trapnell-lab/leidenbase')
options(BioC_mirror="https://mirrors.westlake.edu.cn/bioconductor")

## devtools::install_github('cole-trapnell-lab/monocle3')




##系统报错改为英文
Sys.setenv(LANGUAGE = "en")
##禁止转化为因子
options(stringsAsFactors = FALSE)
##清空环境
rm(list=ls())

library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)
library(monocle3)

setwd("E:\\super.lesson\\lesson12/s12/")
load("7.13.scRNA_harmony.rdata")


setwd("E:/super.lesson/lesson15/s15")

data <- GetAssayData(scRNA_harmony,  slot = 'counts')
cell_metadata <- scRNA_harmony@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(data))
rownames(gene_annotation) <- rownames(data)
cds <- new_cell_data_set(data,
                         cell_metadata = cell_metadata,
                         gene_metadata = gene_annotation)


cds <- preprocess_cds(cds, num_dim = 100)
plot_pc_variance_explained(cds)
? reduce_dimension
cds <- reduce_dimension(cds)

plot_cells(cds)
DimPlot(scRNA_harmony)
plot_cells(cds, color_cells_by="seurat_clusters")


plot_cells(cds, genes=c("GAPDH"))

?reduce_dimension
cds <- reduce_dimension(cds,umap.fast_sgd=T,cores = 3,reduction_method="tSNE")

plot_cells(cds, reduction_method="tSNE")

plot_cells(cds, reduction_method="tSNE", color_cells_by="celltype")


plot_cells(cds, color_cells_by="orig.ident", label_cell_groups=FALSE,reduction_method="tSNE")

cds = align_cds(cds, num_dim = 100, alignment_group ="orig.ident")
cds = reduce_dimension(cds,reduction_method="tSNE")
plot_cells(cds, color_cells_by="orig.ident", label_cell_groups=FALSE,,reduction_method="tSNE")

cds = reduce_dimension(cds )


cds = cluster_cells(cds, resolution=1e-5)
plot_cells(cds)

table(cds@clusters$UMAP$clusters)
cds@clusters$UMAP$partitions
plot_cells(cds, color_cells_by="partition", group_cells_by="partition")

plot_cells(cds, color_cells_by="celltype")

marker_test_res <- top_markers(cds, group_cells_by="partition", 
                               reference_cells=1000, cores=8)


top_specific_markers <- marker_test_res %>%
  filter(fraction_expressing >= 0.10) %>%
  group_by(cell_group) %>%
  top_n(1, pseudo_R2)

top_specific_marker_ids <- unique(top_specific_markers %>% pull(gene_id))

plot_genes_by_group(cds,
                    top_specific_marker_ids,
                    group_cells_by="celltype",
                    ordering_type="maximal_on_diag",
                    max.size=3)





top_specific_markers = marker_test_res %>%
  filter(fraction_expressing >= 0.10) %>%
  group_by(cell_group) %>%
  top_n(3, pseudo_R2)

top_specific_marker_ids = unique(top_specific_markers %>% pull(gene_id))

plot_genes_by_group(cds,
                    top_specific_marker_ids,
                    group_cells_by="celltype",
                    ordering_type="cluster_row_col",
                    max.size=3)

# 先将partitions的分组由因子型转为字符型
colData(cds)$assigned_cell_type <- as.character(partitions(cds))

cds_subset <- choose_cells(cds)


cds <- learn_graph(cds)
plot_cells(cds,
           color_cells_by = "celltype",
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           group_label_size=4,cell_size=0.5)


cds = order_cells(cds)

plot_cells(cds,
           color_cells_by = "pseudotime",
           label_cell_groups=FALSE,
           label_leaves=TRUE,
           label_branch_points=F,
           graph_label_size=1.5,
           group_label_size=4,cell_size=0.5)

table(scRNA_harmony@meta.data$celltype)
# a helper function to identify the root principal points:
get_earliest_principal_node  <- function(cds, time_bin="T_cells"){
  cell_ids <- which(colData(cds)[, "celltype"] == time_bin)
  
  closest_vertex <-cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  root_pr_nodes <-
    igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names(which.max(table(closest_vertex[cell_ids,]))))]
  
  root_pr_nodes
}
cds = order_cells(cds, root_pr_nodes=get_earliest_principal_node(cds))

plot_cells(cds,
           color_cells_by = "pseudotime",
           label_cell_groups=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           graph_label_size=1.5,
           group_label_size=4,cell_size=1.5)


cds_sub <- choose_graph_segments(cds)




#Working with 3D trajectories

cds_3d = reduce_dimension(cds, max_components = 3)
cds_3d = cluster_cells(cds_3d)
cds_3d = learn_graph(cds_3d)
cds_3d = order_cells(cds_3d, root_pr_nodes=get_earliest_principal_node(cds))

cds_3d = order_cells(cds_3d)

cds_3d_plot_obj = plot_cells_3d(cds_3d, color_cells_by="celltype")
cds_3d_plot_obj


ciliated_genes = top_specific_markers$gene_id[5:10]
cds_subset = cds[rowData(cds)$gene_short_name %in% ciliated_genes,]

gene_fits = fit_models(cds_subset, model_formula_str = "~seurat_clusters")
fit_coefs
fit_coefs = coefficient_table(gene_fits)
# 挑出时间相关的组分
emb_time_terms = fit_coefs %>% filter(term == "seurat_clusters1")
emb_time_terms

emb_time_terms = fit_coefs %>% filter(term == "seurat_clusters1")

emb_time_terms %>% filter (q_value < 0.05) %>%
  select(gene_short_name, term, q_value, estimate)

plot_genes_violin(cds_subset[,], group_cells_by="celltype", ncol=2) +
  theme(axis.text.x=element_text(angle=45, hjust=1))


neurons_cds <- cds[,grepl("Macrophage", colData(cds)$celltype, ignore.case=TRUE)]
plot_cells(neurons_cds, color_cells_by="partition")

pr_graph_test_res <- graph_test(neurons_cds, neighbor_graph="knn", cores=3)
pr_deg_ids <- row.names(subset(pr_graph_test_res, q_value < 0.05))

gene_module_df = find_gene_modules(neurons_cds[pr_deg_ids,], resolution=1e-2)

cell_group_df = tibble::tibble(cell=row.names(colData(neurons_cds)), cell_group=neurons_cds@colData@listData[["seurat_clusters"]])
agg_mat = aggregate_gene_expression(neurons_cds, gene_module_df, cell_group_df)
row.names(agg_mat) = stringr::str_c("Module ", row.names(agg_mat))
colnames(agg_mat) = stringr::str_c("Partition ", colnames(agg_mat))

pheatmap::pheatmap(agg_mat, cluster_rows=TRUE, cluster_cols=TRUE,
                   scale="column", clustering_method="ward.D2",
                   fontsize=6)


plot_cells(neurons_cds,
           genes=gene_module_df %>% filter(module %in% c(16,38,33,42)),
           group_cells_by="cluster",
           color_cells_by="cluster",
           show_trajectory_graph=FALSE)


plot_cells(cds,
           color_cells_by = "celltype",
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE)


##找到影响发育轨迹的基因
trace('calculateLW', edit = T, where = asNamespace("monocle3"))
## change Matrix::rBind to rbind on line 93
# 使用neighbor_graph="principal_graph"来检验轨迹相邻的细胞的表达是否相关
ciliated_cds_pr_test_res <- graph_test(cds, neighbor_graph="principal_graph", cores=4)



pr_deg_ids <- row.names(subset(ciliated_cds_pr_test_res, q_value < 0.05))

AFD_genes <-pr_deg_ids[20:22]
AFD_lineage_cds <- cds[rowData(cds)$gene_short_name %in% AFD_genes,
]
plot_genes_in_pseudotime(AFD_lineage_cds,
                         color_cells_by="celltype",
                         min_expr=0.5)


cds_subset <- choose_cells(cds)

subset_pr_test_res <- graph_test(cds_subset, neighbor_graph="principal_graph", cores=4)
pr_deg_ids <- row.names(subset(subset_pr_test_res, q_value < 0.05))

gene_module_df <- find_gene_modules(cds_subset[pr_deg_ids,], resolution=0.001)

agg_mat <- aggregate_gene_expression(cds_subset, gene_module_df)
module_dendro <- hclust(dist(agg_mat))
gene_module_df$module <- factor(gene_module_df$module, 
                                levels = row.names(agg_mat)[module_dendro$order])

plot_cells(cds_subset,
           genes=gene_module_df,
           label_cell_groups=FALSE,
           show_trajectory_graph=FALSE)
####细胞互作####
##系统报错改为英文
Sys.setenv(LANGUAGE = "en")
##禁止转化为因子
options(stringsAsFactors = FALSE)
##清空环境
rm(list=ls())

library(data.table)
library(dplyr)
library(Seurat)
library(tidyverse)
library(patchwork)


setwd("E:/super.lesson/lesson16/s16/")
load("7.13.scRNA_harmony.rdata")

####################################################################################################################################################



install.packages("ggalluvial")
install.packages('NMF')
devtools::install_github("jokergoo/circlize")
devtools::install_github("jokergoo/ComplexHeatmap")

devtools::install_github("sqjin/CellChat")

devtools::install_local("E:/super.lesson/lesson16/s16/CellChat-master.zip") 


library(CellChat)
library(tidyverse)
library(ggalluvial)
library(Seurat)
library(data.table)
library(ggsci)

#创建cellchat对象

##提取表达矩阵和细胞分类信息
?
  data.input <- GetAssayData(scRNA_harmony,   slot = "data")
load("data.input.rdata")
identity <- subset(scRNA_harmony@meta.data, select = "celltype")
cellchat <- createCellChat(object = data.input, meta = identity,  group.by = "celltype")


####可选CellChatDB.human, CellChatDB.mouse
CellChatDB <- CellChatDB.human
##下一步不出图的时候运行 dev.new()
showDatabaseCategory(CellChatDB)

##
colnames(CellChatDB$interaction)
CellChatDB$interaction[1:4,1:4]
head(CellChatDB$cofactor)
head(CellChatDB$complex)
head(CellChatDB$geneInfo)

########在CellChat中，我们还可以先择特定的信息描述细胞间的相互作用，
##可以理解为从特定的侧面来刻画细胞间相互作用，比用一个大的配体库又精细了许多。
##查看可以选择的侧面
unique(CellChatDB$interaction$annotation)
# use Secreted Signaling for cell-cell communication analysis
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")
cellchat@DB <- CellChatDB.use # set the used database in the object

#对表达数据进行预处理

##将信号基因的表达数据进行子集化，以节省计算成本
cellchat <- subsetData(cellchat)
future::plan("multiprocess", workers = 10)
# 识别过表达基因
cellchat <- identifyOverExpressedGenes(cellchat)
# 识别配体-受体对
cellchat <- identifyOverExpressedInteractions(cellchat)
# 将配体、受体投射到PPI网络
cellchat <- projectData(cellchat, PPI.human)

##相互作用推断
## 1、计算通信概率推断细胞互作的通信网络

cellchat <- computeCommunProb(cellchat, raw.use = TRUE)
###如果特定细胞群中只有少数细胞，则过滤掉细胞间的通信
cellchat <- filterCommunication(cellchat, min.cells = 3)

#提取推断出的细胞互作的通信网络数据框，我们提供了一个subsetCommunication 函数，
#可以方便地访问感兴趣的推断的细胞间通信。

##返回一个数据框，包含所有推断的配体/受体级别的细胞-细胞通信。设置slot.name = "netP"以访问信令路径级别的推断通信
df.net.1 <- subsetCommunication(cellchat,slot.name = "netP")
df.net.2 <- subsetCommunication(cellchat )
##
df.net <- subsetCommunication(cellchat, sources.use = c(1,2), targets.use = c(4,5)) 
df.net <- subsetCommunication(cellchat, signaling = c("WNT", "TGFb"))

##2、在信号通路水平上推断细胞间的通讯
cellchat <- computeCommunProbPathway(cellchat)
##汇总通信概率来计算细胞间的聚合通信网络。
cellchat <- aggregateNet(cellchat)
##3、计算聚合细胞互作通信网络
groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")

netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
#左图：外周各种颜色圆圈的大小表示细胞的数量，圈越大，细胞数越多。发出箭头的细胞表达配体，
#箭头指向的细胞表达受体。配体-受体对越多，线越粗。
#右图：互作的概率或者强度值（强度就是概率值相加）


##每个细胞如何跟别的细胞互作（互作的强度或概率图）
mat <- cellchat@net$weight
par(mfrow = c(3,3), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
##每个细胞如何跟别的细胞互作（number+of+interaction图）
mat <- cellchat@net$count
par(mfrow = c(3,3), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}

##可视化每个信号通路
##查看通路

levels(cellchat@idents)            #查看细胞顺序
vertex.receiver = c(1, 2)          #指定靶细胞的索引
cellchat@netP$pathways             #查看富集到的信号通路
pathways.show <- "CCL"            #指定需要展示的通路

?netVisual_aggregate
##层次图
vertex.receiver = seq(1,2) # a numeric vector. 
netVisual_aggregate(cellchat, signaling = "MK",  
                    vertex.receiver = c(1,2,3),layout="hierarchy")
##圈图
par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling ="MK", layout = "circle")

##和弦图
par(mfrow=c(1,1))
netVisual_aggregate(cellchat, signaling ="MK", vertex.receiver = c(1 ), 
                    layout = "chord", vertex.size = groupSize)

##热图
par(mfrow=c(1,1))
netVisual_heatmap(cellchat, signaling = "MK", color.heatmap = "Reds")
##纵轴是发出信号的细胞，横轴是接收信号的细胞，热图颜色深浅代表信号强度。
##上侧和右侧的柱子是纵轴和横轴强度的累积


#配体-受体层级的可视化（计算各个ligand-receptor+pair对信号通路的贡献）
pathways.show <- "CCL"  
netAnalysis_contribution(cellchat, signaling = pathways.show)
##也可以看到单个配体-受体对介导的细胞-细胞通信。
#我们提供了一个extractEnrichedLR功能来提取给定信号通路的所有重要相互作用(L-R对)和相关信号基因。
pairLR.MK <- extractEnrichedLR(cellchat, signaling = "CCL", geneLR.return = FALSE)
#提取对这个通路贡献最大的配体受体对来展示（也可以选择其他的配体受体对）
LR.show <- pairLR.MK[2,] # show one ligand-receptor pair
# Hierarchy plot
vertex.receiver = seq(1,2) # a numeric vector
##层次图
netVisual_individual(cellchat, signaling ="CCL"  ,  pairLR.use = LR.show, vertex.receiver = vertex.receiver,layout="hierarchy")
##圈图
netVisual_individual(cellchat, signaling ="CCL"  , pairLR.use = LR.show, layout = "circle")
##和弦图
netVisual_individual(cellchat, signaling ="CCL"  , pairLR.use = LR.show, layout = "chord")


##############批量保存
pathway.show.all=cellchat@netP$pathways
levels(cellchat@idents)
vertex.receiver=c(1,2,3,4)
getwd()
setwd("E:/super.lesson/lesson16/s16/res1/")
for (i in 1:length(pathway.show.all)) {
  
  netVisual(cellchat,signaling = pathway.show.all[i],out.format = c("pdf"),
            vertex.receiver=vertex.receiver,layout="circle")
  plot=netAnalysis_contribution(cellchat,signaling = pathway.show.all[i])
  ggsave(filename = paste0(pathway.show.all[i],".contribution.pdf"),
         plot=plot,width=6,height=4,dpi=300,units="in")
  
}

#####################################################################################
##气泡图
levels(cellchat@idents)
netVisual_bubble(cellchat, sources.use = 2, targets.use = c(1:5), remove.isolate = FALSE)
##sources.use = 2 是值第二个细胞亚群
netVisual_bubble(cellchat, sources.use =c(1,3), targets.use = c(1:5), remove.isolate = FALSE)
##指定信号通路
cellchat@netP$pathways 
netVisual_bubble(cellchat, sources.use =c(1,3), targets.use =c(1:5),
                 signaling =  c("MK","CCL"), remove.isolate = FALSE)


pairLR  <- extractEnrichedLR(cellchat, signaling =c("MK","CCL"), geneLR.return = FALSE)
netVisual_bubble(cellchat, sources.use =c(1,3), targets.use =c(1:5),pairLR.use =pairLR , remove.isolate = FALSE)

#和弦图               
netVisual_chord_gene(cellchat, sources.use = 2, targets.use = c(1:5), lab.cex = 0.5,legend.pos.y = 30)

##用小提琴图绘制信号基因的表达分布 参与某条信号通路（如TGFb）的所有基因在细胞群中的表达情况展示
plotGeneExpression(cellchat, signaling = "MK")
#默认情况下，plotGeneExpression只显示与推断的重要通信相关的信号基因的表达。
#用户可以通过显示一个信号通路相关的所有信号基因的表达。
plotGeneExpression(cellchat, signaling = "MK", enriched.only = FALSE)
#也可以用气泡图展示
plotGeneExpression(cellchat, signaling = "MK",type = "dot")

###################################################################################################
##可视化配体和受体
## 1、计算网络中心性得分
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
##2、热图  使用热图可视化计算的中心性评分，允许随时识别细胞群的主要信号作用。
netAnalysis_signalingRole_network(cellchat, signaling = "MK", width = 8, height = 2.5, font.size = 10)

##在2D空间中可视化主要的发送者(源)和接收者(目标)。
##我们还提供了另一种直观的方式，使用散点图来可视化2D空间中的主要发送者(源)和接收者(目标)。

##从所有信号通路对聚合的细胞-细胞通信网络的信号作用分析
gg1 <- netAnalysis_signalingRole_scatter(cellchat)
###从所有信号通路对聚合的细胞-细胞通信网络的信号作用分析
gg2 <- netAnalysis_signalingRole_scatter(cellchat, 
                                         signaling = c("MK", "PARs"))
gg1 + gg2

##识别对某些细胞群的传出或传入信号贡献最大的信号，从所有信号通路对聚合的细胞-细胞通信网络的信号作用分析。

ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
ht1 + ht2

########################################################################################################
#细胞通讯模式和信号网络

library(NMF)
library(ggalluvial)
#非负矩阵分解（NMF）识别细胞的通讯模式
##信号输出细胞的模式识别
##计算分解成几个因子(pattern)比较合适（这一步运行比较慢+。在使用NMF对细胞进行亚群细分时，如果不测试的话，最好选择比细胞类型多一点的值）
selectK(cellchat, pattern = "outgoing")


#挑选曲线中第一个出现下降的点（从3就开始下降了）
nPatterns = 4
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)
##river plot
netAnalysis_river(cellchat, pattern = "outgoing")
#气泡图
netAnalysis_dot(cellchat, pattern = "outgoing")
#信号输入细胞的模式识别
selectK(cellchat, pattern = "incoming")

#################################################################################################
#  信号网络聚类
# 1、根据功能相似性来识别信号分组

##reticulate::py_install(packages = 'umap-learn')

## 2、基于结构相似性识别信号分组
cellchat <- computeNetSimilarity(cellchat, type = "structural")
cellchat <- netEmbedding(cellchat, type = "structural")
#> Manifold learning of the signaling networks for a single dataset
cellchat <- netClustering(cellchat, type = "structural")
#> Classification learning of the signaling networks for a single dataset
# Visualization in 2D-space
netVisual_embedding(cellchat, type = "structural", label.size = 3.5)

#############################################################################################
#不同分组之间的配对分析
table(scRNA_harmony@meta.data$orig.ident )
sc.sp=SplitObject(scRNA_harmony,split.by = "orig.ident")
sc.11=scRNA_harmony[,sample(colnames(sc.sp[["sample2"]]),1000)]
sc.3=scRNA_harmony[,sample(colnames(sc.sp[["sample21"]]),1000)]



cellchat.sc11 <- createCellChat(object =sc.11@assays$RNA@data, meta =sc.11@meta.data,  group.by ="celltype")
cellchat.sc3 <- createCellChat(object =sc.3@assays$RNA@data, meta =sc.3@meta.data,  group.by ="celltype")

dir.create("compare")
setwd("compare/")

cellchat=cellchat.sc11 
cellchat@DB  <- subsetDB(CellChatDB, search = "Secreted Signaling") # use Secreted Signaling
cellchat <- subsetData(cellchat)
future::plan("multiprocess", workers = 4)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat, raw.use = TRUE,population.size =T)
cellchat <- filterCommunication(cellchat, min.cells = 3)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
cc.sc11 = cellchat
#################################
cellchat=cellchat.sc3
cellchat@DB  <- subsetDB(CellChatDB, search = "Secreted Signaling") # use Secreted Signaling
cellchat <- subsetData(cellchat)
future::plan("multiprocess", workers = 4)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat, raw.use = TRUE,population.size =T)
cellchat <- filterCommunication(cellchat, min.cells = 3)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
cc.sc3 = cellchat
##############################################
cc.list=list(SC11=cc.sc11,SC3=cc.sc3)
cellchat=mergeCellChat(cc.list,cell.prefix = T,add.names = names(cc.list))
##可视化
##所有细胞群总体观：通讯数量与强度对比
compareInteractions(cellchat,show.legend = F,group = c(1,3),measure = "count")
compareInteractions(cellchat,show.legend = F,group = c(1,3),measure = "weight")
##第一个图展示通讯数量之间的差异，第二个图展示通讯强度之间的差异。 

##数量与强度差异网络图
netVisual_diffInteraction(cellchat,weight.scale = T)
netVisual_diffInteraction(cellchat,weight.scale = T,measure = "weight")
##红色是case相对于control上调的，蓝色是下调的

#数量与强度差异热图
netVisual_heatmap(cellchat)
netVisual_heatmap(cellchat,measure = "weight")
#case和control对比，红色是上调，蓝色是下调

#保守和特异性信号通路的识别与可视化
rankNet(cellchat,mode = "comparison",stacked = T,do.stat = T)
rankNet(cellchat,mode = "comparison",stacked =F,do.stat = T)
##左图最下面多个信号通路是case组独有的

##细胞互作数量对比网络图
weight.max=getMaxWeight(cc.list,attribute = c("idents","count"))
netVisual_circle(cc.list[[1]]@net$count,weight.scale = T,label.edge = F,
                 edge.weight.max =weight.max[2],edge.width.max = 12,title.name = "sc11" )

netVisual_circle(cc.list[[2]]@net$count,weight.scale = T,label.edge = F,
                 edge.weight.max =weight.max[2],edge.width.max = 12,title.name = "sc3" )


table(scRNA_harmony@active.ident)
s.cell=c( "Macrophage", "Tissue_stem_cells","Monocyte")
count1=cc.list[[1]]@net$count[s.cell,s.cell]
count2=cc.list[[2]]@net$count[s.cell,s.cell]

netVisual_circle(count1,weight.scale = T,label.edge = F,
                 edge.weight.max =weight.max[2],edge.width.max = 12,title.name = "sc11" )

netVisual_circle(count2,weight.scale = T,label.edge = F,
                 edge.weight.max =weight.max[2],edge.width.max = 12,title.name = "sc3" )


