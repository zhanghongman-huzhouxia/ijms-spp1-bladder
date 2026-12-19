setwd("C:/ciber")
.libPaths(c("C:/Rlibs", .libPaths()))
library(e1071, lib.loc="C:/Rlibs"); library(preprocessCore, lib.loc="C:/Rlibs")
source("CIBERSORT.R")
write.table(expr_mat, "DATA.txt", sep="\t", quote=FALSE, row.names=TRUE)
cib <- CIBERSORT("LM22.txt", "DATA.txt", perm=100, QN=FALSE)
cib_df <- as.data.frame(cib); cib_df$sample <- rownames(cib_df)
cell_cols <- setdiff(colnames(cib_df), c("sample","P.value","Correlation","RMSE"))
cat("全量维度:", dim(cib_df), "\n")
cat("行和范围:", range(rowSums(cib_df[,cell_cols])), "\n")
cat("P<0.05:", sum(cib_df$P.value<0.05), "\n")
write.table(cib_df, "CIBERSORT_result.txt", sep="\t", quote=FALSE, row.names=FALSE)
colnames(cib_df)
# 确认真实列名，常见是 "P.value" "Correlation" "RMSE"
cell_cols <- setdiff(colnames(cib_df), c("sample","P.value","Correlation","RMSE"))
length(cell_cols)  # 必须=22
range(rowSums(cib_df[,cell_cols], na.rm=TRUE)) # 应≈1

# P值分布
summary(cib_df$P.value)
table(cib_df$P.value < 0.05)
# 对齐真实列名
colnames(cib_df)
cell_cols <- setdiff(colnames(cib_df), c("sample","P-value","Correlation","RMSE"))
length(cell_cols)  # 必须 22
range(rowSums(cib_df[, cell_cols], na.rm=TRUE))  # 应≈1

# P值列用反引号或改名
cib_df$P_value <- cib_df[["P-value"]]
summary(cib_df$P_value)
cat("P<0.05:", sum(cib_df$P_value < 0.05, na.rm=TRUE), "\n")
cat("Corr>0.6 & RMSE<0.3:", sum(cib_df$Correlation>0.6 & cib_df$RMSE<0.3, na.rm=TRUE), "\n")

write.table(cib_df, "CIBERSORT_result.txt", sep="\t", quote=FALSE, row.names=FALSE)
summary(cib_df$Correlation)
summary(cib_df$RMSE)
quantile(cib_df$Correlation, c(0.1,0.25,0.5,0.75,0.9))
quantile(cib_df$RMSE, c(0.1,0.25,0.5,0.75,0.9))
q_corr <- quantile(cib_df$Correlation, 0.75)
q_rmse <- quantile(cib_df$RMSE, 0.75)
cat("P<0.05:", sum(cib_df$P_value<0.05, na.rm=TRUE), "\n")
cat("P<0.05 & Corr>0.2:", sum(cib_df$P_value<0.05 & cib_df$Correlation>0.2, na.rm=TRUE), "\n")
cat("P<0.05 & Corr>q75 & RMSE<q75:", sum(cib_df$P_value<0.05 & cib_df$Correlation>q_corr & cib_df$RMSE<q_rmse, na.rm=TRUE), "\n")
# expr_mat 必须是基因×样本，行名 Symbol，值建议 log2(TPM+1) 或 FPKM，非原始count
expr_mat <- expr_mat[!duplicated(rownames(expr_mat)), ]
expr_mat <- expr_mat[rowSums(expr_mat > 0) > 0, ]
# 与 LM22 取交集
lm22 <- read.table("LM22.txt", header=TRUE, row.names=1)
common <- intersect(rownames(expr_mat), rownames(lm22))
expr_mat <- expr_mat[common, ]
cat("交集基因数:", length(common), "\n") # 建议 ≥500，否则拟合必差
readLines("LM22.txt", n=3)
lm22 <- read.table("LM22.txt", header = TRUE, row.names = 1,
                   sep = "\t", check.names = FALSE)
dim(lm22)          # 应为 547 22
head(colnames(lm22))
# 若手头是 count：用 edgeR/TMM 或直接 TPM
library(edgeR)
cnt <- read.table("counts.txt", header=TRUE, row.names=1, sep="\t")
dge <- DGEList(counts=cnt)
dge <- calcNormFactors(dge, method="TMM")
tpm <- rpkm(dge, gene.length=NULL, log=FALSE, normalized.lib.sizes=TRUE) # 近似CPM
# 更推荐：已有TPM则直接读；统一 log2(x+1)
expr <- log2(tpm + 1)
expr <- expr[!duplicated(rownames(expr)), ]
expr <- expr[rowSums(expr > 0) > 0, ]
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
BiocManager::install("edgeR")
library(edgeR)
library(edgeR)
packageVersion("edgeR")
# 若手头是 count：用 edgeR/TMM 或直接 TPM
library(edgeR)
cnt <- read.table("counts.txt", header=TRUE, row.names=1, sep="\t")
dge <- DGEList(counts=cnt)
dge <- calcNormFactors(dge, method="TMM")
tpm <- rpkm(dge, gene.length=NULL, log=FALSE, normalized.lib.sizes=TRUE) # 近似CPM
# 更推荐：已有TPM则直接读；统一 log2(x+1)
expr <- log2(tpm + 1)
expr <- expr[!duplicated(rownames(expr)), ]
expr <- expr[rowSums(expr > 0) > 0, ]
getwd()
list.files(pattern="\\.txt$")
m <- as.matrix(d1)
storage.mode(m) <- "numeric"
range(m, na.rm=TRUE)
summary(m[1:1000, 1:10])
expr <- m
cat("重复基因名:", sum(duplicated(rownames(expr))), "\n")
expr <- expr[!duplicated(rownames(expr)), ]
expr <- expr[rowSums(expr > 0) > 0, ]
cat("清洗后基因数:", nrow(expr), " 样本数:", ncol(expr), "\n")
lm22 <- read.table("LM22.txt", header=TRUE, row.names=1, sep="\t", check.names=FALSE)
cat("LM22维度:", dim(lm22), "\n")
common <- intersect(rownames(lm22), rownames(expr))
cat("交集基因数:", length(common), "\n")
expr_cs <- expr[common, , drop=FALSE]
lm22_cs <- lm22[common, , drop=FALSE]
cat("表达矩阵范围:", range(expr_cs), "\n")
cat("LM22范围:", range(lm22_cs), "\n")
expr_tpm <- 2^expr_cs - 1
expr_tpm[expr_tpm < 0] <- 0
write.table(expr_tpm, "ciber_input.txt", sep="\t", quote=FALSE, row.names=TRUE, col.names=TRUE)
write.table(lm22_cs, "LM22_common.txt", sep="\t", quote=FALSE, row.names=TRUE, col.names=TRUE)
cat("输入范围:", range(expr_tpm), " 维度:", dim(expr_tpm), "\n")
source("CIBERSORT.R")
res <- CIBERSORT("LM22_common.txt", "ciber_input.txt", perm=100, QN=FALSE)
dim(res)
head(res[,1:5])
summary(res[,"P-value"])
table(res[,"P-value"] < 0.05)
frac <- res[,1:22]
cat("行和范围:", range(rowSums(frac)), "\n")
cat("非零细胞类型数:", sum(colSums(frac>0)>0), "\n")
cat("全零列:", colnames(frac)[colSums(frac)==0], "\n")
cat("平均比例Top5:\n"); sort(colMeans(frac), decreasing=TRUE)[1:5]
write.table(res, "CIBERSORT_raw_QNfalse.txt", sep="\t", quote=FALSE, row.names=TRUE)
cat("QNfalse行和范围:", range(rowSums(res[,1:22])), "\n")

res_qn <- CIBERSORT("LM22_common.txt", "ciber_input.txt", perm=100, QN=TRUE)
cat("QNtrue行和范围:", range(rowSums(res_qn[,1:22])), "\n")
cat("QNtrue P<0.05:\n"); table(res_qn[,"P-value"] < 0.05)
cat("QNtrue平均Top5:\n"); sort(colMeans(res_qn[,1:22]), decreasing=TRUE)[1:5]
write.table(res_qn, "CIBERSORT_QNtrue.txt", sep="\t", quote=FALSE, row.names=TRUE)

# 下游只用显著样本
sig <- res_qn[res_qn[,"P-value"] < 0.05, ]
write.table(sig, "CIBERSORT_sig.txt", sep="\t", quote=FALSE, row.names=TRUE)
cat("显著样本数:", nrow(sig), "\n")
sig <- res[res[,"P-value"] < 0.05, ]
cat("行和范围:", range(rowSums(sig[,1:22])), " 显著样本:", nrow(sig), "\n")
write.table(sig, "CIBERSORT_final_sig.txt", sep="\t", quote=FALSE, row.names=TRUE)

# 可选：比例矩阵仅22列，供后续差异/相关性
frac_sig <- sig[,1:22]
write.table(frac_sig, "CIBERSORT_frac_sig.txt", sep="\t", quote=FALSE, row.names=TRUE)
frac <- read.table("CIBERSORT_frac_sig.txt", header=TRUE, row.names=1, check.names=FALSE)
cli  <- read.table("clinical.txt", header=TRUE, row.names=1, sep="\t")  # 换成你的临床文件
id12 <- substr(rownames(frac), 1, 12)
cli12 <- cli[substr(rownames(cli), 1, 12), ]
rownames(cli12) <- substr(rownames(cli), 1, 12)
dat <- merge(frac, cli12, by=0, all.x=TRUE)
rownames(dat) <- dat$Row.names; dat$Row.names <- NULL
write.table(dat, "immune_clinical_merge.txt", sep="\t", quote=FALSE, row.names=TRUE)
cat("合并维度:", dim(dat), " 临床缺失:", sum(is.na(dat[,-(1:22)])), "\n")
# 若当前会话还有 sig / res
frac_sig <- as.data.frame(sig[, 1:22])
rownames(frac_sig) <- rownames(sig)

# 校验
cat("维度:", dim(frac_sig), " 行和:", range(rowSums(frac_sig)), "\n")
write.table(frac_sig, "CIBERSORT_frac_sig_clean.txt", sep="\t", quote=FALSE, row.names=TRUE)
cli <- read.delim("clinical.txt", row.names = 1, check.names = FALSE, sep = "\t")
id  <- substr(rownames(frac_sig), 1, 12)
cli12 <- cli[match(id, substr(rownames(cli), 1, 12)), ]
rownames(cli12) <- id
dat <- cbind(frac_sig, cli12)
write.table(dat, "immune_clinical_merge.txt", sep = "\t", quote = FALSE, row.names = TRUE)
cat("合并维度:", dim(dat), "临床缺失:", sum(is.na(dat[, -(1:22)])), "\n")
cli_file <- "你的真实临床文件名.txt"   # 按上面 list.files 结果改
cli <- read.delim(cli_file, row.names = 1, check.names = FALSE, sep = "\t",
                  fill = TRUE, quote = "")
getwd()
list.files()
list.files(pattern = "cli|pheno|meta|sample|tcga", ignore.case = TRUE)
# 确保 frac_sig 在内存中（若已清空则从干净文件读，列数已规整）
if (!exists("frac_sig")) {
  frac_sig <- read.delim("CIBERSORT_frac_sig_clean.txt", row.names=1, check.names=FALSE)
}
cat("维度:", dim(frac_sig), "行和:", range(rowSums(frac_sig)), "\n")

# 1. 标准化热图（样本聚类+细胞聚类）
library(pheatmap)
z <- t(scale(t(frac_sig)))   # 按细胞行标准化，便于看相对高低
pheatmap(z, cluster_rows=TRUE, cluster_cols=TRUE,
         show_rownames=TRUE, show_colnames=FALSE,
         fontsize_row=8, color=colorRampPalette(c("#2166ac","white","#b2182b"))(100),
         filename="immune_heatmap.pdf", width=10, height=7)

# 2. 22类细胞相关性矩阵
cor_mat <- cor(frac_sig, method="spearman")
pheatmap(cor_mat, cluster_rows=TRUE, cluster_cols=TRUE,
         display_numbers=TRUE, number_format="%.2f",
         fontsize_number=7, filename="immune_cor.pdf", width=9, height=9)

# 3. 各细胞平均比例+显著非零占比
mean_frac <- colMeans(frac_sig)
det_rate  <- colMeans(frac_sig > 0.01)
sum_tab <- data.frame(cell=colnames(frac_sig), mean=round(mean_frac,4), detect_rate=round(det_rate,3))
sum_tab <- sum_tab[order(-sum_tab$mean),]
write.csv(sum_tab, "immune_summary.csv", row.names=FALSE)
print(sum_tab)
install.packages("pheatmap")
library(pheatmap)
############################################################
# CIBERSORT 免疫浸润 下游分析：热图 + 相关矩阵 + 汇总
# 工作目录：C:/ciber
# 输入：CIBERSORT_frac_sig_clean.txt（152 x 22，行和=1）
############################################################

# 0. 环境 & 清理 ------------------------------------------------
rm(list = ls())
setwd("C:/ciber")
options(stringsAsFactors = FALSE)

# 删掉旧的中途产物，避免残留干扰
for (f in c("immune_heatmap.pdf", "immune_cor.pdf",
            "immune_summary.csv", "immune_boxplot.pdf")) {
  if (file.exists(f)) file.remove(f)
}

cat("== R 版本:", as.character(getRversion()), "\n")
cat("== 工作目录:", getwd(), "\n")

# 1. 载入依赖（缺哪个装哪个） -----------------------------------
need <- c("pheatmap", "ggpubr", " reshape2")
for (p in trimws(need)) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat(">> 正在安装:", p, "\n")
    install.packages(p)
  }
}
library(pheatmap)
library(ggpubr)

# 2. 读取 22 类免疫比例 -----------------------------------------
in_file <- "CIBERSORT_frac_sig_clean.txt"
stopifnot(file.exists(in_file))

frac_sig <- read.delim(in_file, row.names = 1, check.names = FALSE,
                       sep = "\t", quote = "")
frac_sig <- as.data.frame(frac_sig)
storage.mode(frac_sig) <- "numeric"

# 只保留 22 列免疫细胞，防止误带入 P-value/Corr/RMSE 等列
cell22 <- c("B cells naive", "B cells memory", "Plasma cells",
            "T cells CD8", "T cells CD4 naive", "T cells CD4 memory resting",
            "T cells CD4 memory activated", "T cells follicular helper",
            "T cells regulatory (Tregs)", "T cells gamma delta",
            "NK cells resting", "NK cells activated",
            "Monocytes", "Macrophages M0", "Macrophages M1", "Macrophages M2",
            "Dendritic cells resting", "Dendritic cells activated",
            "Mast cells resting", "Mast cells activated",
            "Eosinophils", "Neutrophils")

miss <- setdiff(cell22, colnames(frac_sig))
if (length(miss) > 0) warning("缺失细胞类型: ", paste(miss, collapse = ", "))
frac_sig <- frac_sig[, intersect(cell22, colnames(frac_sig)), drop = FALSE]

# 3. 校验 --------------------------------------------------------
cat("\n== 校验 ==\n")
cat("维度:", dim(frac_sig), "\n")
cat("行和范围:", range(rowSums(frac_sig)), "\n")
cat("缺失值:", sum(is.na(frac_sig)), "\n")

# 若有极小偏差则重新归一；偏差过大直接报错
rs <- rowSums(frac_sig)
if (abs(max(rs) - 1) > 0.05 || abs(min(rs) - 1) > 0.05) {
  stop("行和严重偏离 1，请回查 CIBERSORT 输出！")
}
frac_sig <- frac_sig / rs

# 4. 图1：标准化热图 --------------------------------------------
cat("\n>> 绘制 heatmap ...\n")
z <- t(scale(t(frac_sig)))          # 按细胞行做 z-score，突出相对高低
z[z >  2] <-  2                     # 截尾，防极端值压暗配色
z[z < -2] <- -2

pheatmap(z,
         cluster_rows = TRUE, cluster_cols = TRUE,
         show_rownames = TRUE, show_colnames = FALSE,
         fontsize_row = 8,
         color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(100),
         main = "CIBERSORT immune infiltration (z-score, 152 sig samples)",
         filename = "immune_heatmap.pdf", width = 10, height = 7)

# 5. 图2：22 类细胞 Spearman 相关 -------------------------------
cat(">> 绘制 correlation matrix ...\n")
cor_mat <- cor(frac_sig, method = "spearman")

pheatmap(cor_mat,
         cluster_rows = TRUE, cluster_cols = TRUE,
         display_numbers = TRUE, number_format = "%.2f",
         fontsize_number = 6, fontsize_row = 7, fontsize_col = 7,
         color = colorRampPalette(c("#4477AA", "white", "#CC3311"))(100),
         breaks = seq(-1, 1, length.out = 101),
         main = "Spearman correlation among immune cell fractions",
         filename = "immune_cor.pdf", width = 11, height = 11)

write.csv(round(cor_mat, 3), "immune_cor_matrix.csv")

# 6. 图3：各细胞比例箱线图（按均值排序） ------------------------
cat(">> 绘制 boxplot ...\n")
ord  <- order(colMeans(frac_sig), decreasing = TRUE)
frac_o <- frac_sig[, ord]
df <- reshape2::melt(frac_o)
colnames(df) <- c("Sample", "CellType", "Fraction")
df$CellType <- factor(df$CellType, levels = rev(ord))

p_box <- ggplot(df, aes(x = CellType, y = Fraction, fill = CellType)) +
  geom_boxplot(width = 0.7, outlier.size = 0.6) +
  scale_fill_manual(values = colorRampPalette(
    c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e"))(nlevels(df$CellType))) +
  coord_flip() + theme_bw() +
  theme(legend.position = "none", axis.text.y = element_text(size = 8)) +
  labs(x = "", y = "Estimated fraction", title = "Immune cell composition (n=152)")
ggsave("immune_boxplot.pdf", p_box, width = 9, height = 8)

# 7. 汇总表 ------------------------------------------------------
sum_tab <- data.frame(
  cell         = colnames(frac_sig),
  mean_frac    = round(colMeans(frac_sig), 4),
  median_frac  = round(apply(frac_sig, 2, median), 4),
  detect_rate  = round(colMeans(frac_sig > 0.01), 3),
  max_frac     = round(apply(frac_sig, 2, max), 4)
)
sum_tab <- sum_tab[order(-sum_tab$mean_frac), ]
write.csv(sum_tab, "immune_summary.csv", row.names = FALSE)

cat("\n== 免疫细胞丰度汇总（Top10）==\n")
print(head(sum_tab, 10))

cat("\n===== 全部完成，已生成 =====\n")
cat("  immune_heatmap.pdf   热图\n")
cat("  immune_cor.pdf       相关矩阵\n")
cat("  immune_boxplot.pdf   比例箱线图\n")
cat("  immune_cor_matrix.csv / immune_summary.csv\n")
setwd("C:/ciber")
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
if (!requireNamespace("pheatmap", quietly=TRUE)) install.packages("pheatmap", type="binary")
if (!requireNamespace("ggplot2", quietly=TRUE)) install.packages("ggplot2", type="binary")
if (!requireNamespace("reshape2", quietly=TRUE)) install.packages("reshape2", type="binary")
library(pheatmap); library(ggplot2); library(reshape2)

frac_sig <- read.delim("CIBERSORT_frac_sig_clean.txt", row.names=1, check.names=FALSE)
stopifnot(ncol(frac_sig)==22, all(abs(rowSums(frac_sig)-1)<1e-6))
cat("样本数:", nrow(frac_sig), " 细胞类型:", ncol(frac_sig), "\n")
.libPaths()
find.package("pheatmap")
setwd("C:/ciber")
options(repos = c(CRAN = "https://cloud.r-project.org"))
# 或国内备用：https://mirrors.ustc.edu.cn/CRAN/
if (!requireNamespace("pheatmap", quietly = TRUE)) {
  install.packages("pheatmap", type = "binary")
}
library(pheatmap)
setwd("C:/ciber")
library(pheatmap)

frac_sig <- read.delim("CIBERSORT_frac_sig_clean.txt", row.names = 1, check.names = FALSE)
cat("dim:", dim(frac_sig), " rowsum range:", range(rowSums(frac_sig)), "\n")

# Fig1 免疫浸润热图（z-score截尾±2）
z <- t(scale(t(frac_sig))); z[z > 2] <- 2; z[z < -2] <- -2
pdf("Fig1_immune_heatmap.pdf", width = 10, height = 8, useDingbats = FALSE)
pheatmap(z, cluster_rows = TRUE, cluster_cols = TRUE,
         show_rownames = TRUE, show_colnames = FALSE,
         fontsize_row = 7, border_color = NA,
         color = colorRampPalette(c("#0571B0", "#F7F7F7", "#CA0020"))(256),
         breaks = seq(-2, 2, length.out = 257),
         treeheight_row = 40, treeheight_col = 20,
         main = "CIBERSORT immune infiltration (z-score, n=152)")
dev.off()

# Fig2 细胞间Spearman相关
cor_mat <- cor(frac_sig, method = "spearman")
pdf("Fig2_cell_cor.pdf", width = 10, height = 10, useDingbats = FALSE)
pheatmap(cor_mat, cluster_rows = TRUE, cluster_cols = TRUE,
         display_numbers = TRUE, number_format = "%.2f",
         fontsize_number = 6, fontsize_row = 8, fontsize_col = 8,
         border_color = NA,
         color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(256),
         breaks = seq(-1, 1, length.out = 257),
         main = "Spearman correlation of immune fractions")
dev.off()
write.csv(round(cor_mat, 3), "immune_cor_matrix.csv")

# 汇总表
sum_tab <- data.frame(
  cell = colnames(frac_sig),
  mean_frac = round(colMeans(frac_sig), 4),
  median_frac = round(apply(frac_sig, 2, median), 4),
  detect_rate = round(colMeans(frac_sig > 0.01), 3),
  max_frac = round(apply(frac_sig, 2, max), 4)
)
sum_tab <- sum_tab[order(-sum_tab$mean_frac), ]
write.csv(sum_tab, "immune_summary.csv", row.names = FALSE)
print(head(sum_tab, 10))
cand <- c("Macrophages M0","Macrophages M1","Macrophages M2",
          "T cells regulatory (Tregs)","T cells CD8")
frac_cand <- frac_sig[, intersect(cand, colnames(frac_sig))]
# 与表达矩阵WGCNA模块 eigengene 做相关
# cor(frac_cand, moduleEigengenes, method="spearman") + pheatmap
library(WGCNA)
# 样本对齐
common <- intersect(rownames(frac_sig), colnames(expr))
frac_aln <- frac_sig[common, , drop=FALSE]
expr_aln <- expr[, common, drop=FALSE]
frac_cand <- frac_aln[, intersect(cand, colnames(frac_aln))]

# 过滤低表达基因 + 转置为样本×基因
gsg <- apply(expr_aln, 1, mean) > 1
datExpr <- t(expr_aln[gsg, ])
datExpr <- datExpr[, apply(datExpr, 2, sd) > 0]

# 软阈值与模块
powers <- c(1:20)
sft <- pickSoftThreshold(datExpr, powerVector=powers, verbose=5)$powerEstimate
adj <- adjacency(datExpr, power=sft)
TOM <- TOMsimilarity(adj); dissTOM <- 1-TOM
geneTree <- hclust(as.dist(dissTOM), method="average")
dynamicMods <- cutreeDynamic(geneTree, distM=dissTOM, deepSplit=2, minClusterSize=30)
modColors <- labels2colors(dynamicMods)
MEs <- moduleEigengenes(datExpr, modColors)$eigengenes
MEs <- orderMEs(MEs)
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("WGCNA", quietly = TRUE)) {
  install.packages("WGCNA", type = "binary", dependencies = c("Depends","Imports"))
}
library(WGCNA)
options(stringsAsFactors = FALSE)
enableWGCNAThreads()
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
options(timeout = 600)   # 默认60秒太短

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", repos = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")
BiocManager::install(c("preprocessCore", "impute"), ask = FALSE,
                     site_repository = "https://mirrors.ustc.edu.cn/bioc/")

if (!requireNamespace("WGCNA", quietly = TRUE))
  install.packages(c("Hmisc", "WGCNA"), type = "binary", dependencies = TRUE)
library(WGCNA)
options(stringsAsFactors = FALSE)
enableWGCNAThreads()
options(timeout = 600)
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# 用 BiocManager 自带镜像设置，别手动拼 src/contrib
BiocManager::repositories()
BiocManager::install(c("preprocessCore", "impute"), ask = FALSE, update = FALSE)
options(timeout = 600)
# 别把 repos 锁死成纯 CRAN，让 BiocManager 自己管
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", repos = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")

# 用官方镜像设置函数，不手动拼 site_repository
options(BioC_mirror = "https://mirrors.bfsu.edu.cn/bioc")  # 或 https://mirrors.tuna.tsinghua.edu.cn/bioc
BiocManager::repositories()
BiocManager::install(c("preprocessCore", "impute"), ask = FALSE, update = FALSE)
install.packages("https://mirrors.bfsu.edu.cn/bioc/bin/windows/contrib/4.6/preprocessCore_1.66.0.zip",
                 repos = NULL, type = "binary")
install.packages("https://mirrors.bfsu.edu.cn/bioc/bin/windows/contrib/4.6/impute_1.64.0.zip",
                 repos = NULL, type = "binary")
options(timeout = 600)
pkgdir <- "C:/ciber/pkg"

# 1) Bioc 依赖先装
install.packages(file.path(pkgdir, list.files(pkgdir, "preprocessCore.*zip$")[1]), repos=NULL, type="binary")
install.packages(file.path(pkgdir, list.files(pkgdir, "impute.*zip$")[1]), repos=NULL, type="binary")

# 2) CRAN 依赖与 WGCNA
install.packages(file.path(pkgdir, list.files(pkgdir, "Hmisc.*zip$")[1]), repos=NULL, type="binary")
install.packages(file.path(pkgdir, list.files(pkgdir, "WGCNA.*zip$")[1]), repos=NULL, type="binary")

library(WGCNA)
options(stringsAsFactors = FALSE)
enableWGCNAThreads()
setwd("C:/ciber")
frac_sig <- read.delim("CIBERSORT_frac_sig_clean.txt", row.names = 1, check.names = FALSE)
cand <- c("Macrophages M0","Macrophages M1","Macrophages M2",
          "T cells regulatory (Tregs)","T cells CD8")
frac_cand <- frac_sig[, intersect(cand, colnames(frac_sig))]

# 相关矩阵 + p/BH
n <- nrow(frac_cand)
cor_mat <- cor(frac_cand, method = "spearman")
p_mat <- matrix(NA, ncol(frac_cand), ncol(frac_cand), dimnames = dimnames(cor_mat))
for (i in 1:ncol(frac_cand)) for (j in 1:ncol(frac_cand)) {
  if (i == j) { p_mat[i,j] <- 0 } else {
    p_mat[i,j] <- cor.test(frac_cand[[i]], frac_cand[[j]], method = "spearman")$p.value
  }
}
q_mat <- matrix(p.adjust(p_mat[p_mat>0], "BH"), ncol(frac_cand), ncol(frac_cand),
                dimnames = dimnames(p_mat))
q_mat[is.na(q_mat)] <- 1
star <- ifelse(q_mat<0.001,"***",ifelse(q_mat<0.01,"**",ifelse(q_mat<0.05,"*","")))
lab <- paste0(round(cor_mat,2), star); lab[upper.tri(lab)] <- ""

# 出图（base R，零额外包）
pdf("Fig5_candidate_immune_cor_base.pdf", width=6, height=6)
image(1:ncol(cor_mat), 1:ncol(cor_mat), t(apply(cor_mat,2,rev)),
      col=colorRampPalette(c("#0571B0","white","#CA0020"))(256),
      breaks=seq(-1,1,length.out=257), axes=FALSE, xlab="", ylab="",
      main="Candidate immune fractions (Spearman)")
axis(1, 1:ncol(cor_mat), colnames(cor_mat), las=2)
axis(2, ncol(cor_mat):1, colnames(cor_mat), las=1)
for (i in 1:ncol(cor_mat)) for (j in 1:ncol(cor_mat))
  text(i, ncol(cor_mat)-j+1, lab[j,i], cex=0.8)
dev.off()
write.csv(round(cor_mat,3), "candidate_immune_cor.csv")
write.csv(round(q_mat,4), "candidate_immune_qval.csv")
setwd("C:/ciber")
frac_sig <- read.delim("CIBERSORT_frac_sig_clean.txt", row.names = 1, check.names = FALSE)
cand <- c("Macrophages M0","Macrophages M1","Macrophages M2",
          "T cells regulatory (Tregs)","T cells CD8")
frac_cand <- frac_sig[, intersect(cand, colnames(frac_sig))]
cn <- colnames(frac_cand); k <- length(cn)

cor_mat <- cor(frac_cand, method = "spearman")
p_mat <- matrix(1, k, k, dimnames = list(cn, cn))
for (i in 1:k) for (j in 1:k) {
  if (i != j) p_mat[i,j] <- cor.test(frac_cand[[i]], frac_cand[[j]], method = "spearman")$p.value
}
q_mat <- matrix(1, k, k, dimnames = list(cn, cn))
idx <- upper.tri(p_mat) | lower.tri(p_mat)
q_mat[idx] <- p.adjust(p_mat[idx], "BH")
star <- ifelse(q_mat < 0.001, "***", ifelse(q_mat < 0.01, "**", ifelse(q_mat < 0.05, "*", "")))
lab <- matrix("", k, k, dimnames = list(cn, cn))
for (i in 1:k) for (j in 1:k) {
  if (i >= j) lab[i,j] <- paste0(formatC(cor_mat[i,j], format="f", digits=2), star[i,j])
}

pal <- colorRampPalette(c("#0571B0","white","#CA0020"))(256)
pdf("Fig5_candidate_immune_cor_base.pdf", width=6.5, height=6.5)
par(mar=c(7,7,3,1))
image(1:k, 1:k, t(apply(cor_mat, 2, rev)), col=pal,
      breaks=seq(-1,1,length.out=257), axes=FALSE, xlab="", ylab="",
      main="Candidate immune fractions (Spearman)")
axis(1, 1:k, cn, las=2); axis(2, k:1, cn, las=1)
for (i in 1:k) for (j in 1:k) {
  txt <- lab[j,i]
  if (nzchar(txt)) text(i, k-j+1, txt, cex=0.85)
}
dev.off()
write.csv(round(cor_mat,3), "candidate_immune_cor.csv")
write.csv(round(q_mat,4), "candidate_immune_qval.csv")
library(RColorBrewer)

# ---------- 数据准备 ----------
k <- nrow(cor_mat)
cn_short <- c("Macrophages M0", "Macrophages M1", "Macrophages M2",
              "Tregs", "T cells CD8")   # 防截断短标签
stopifnot(length(cn_short) == k)

# 下三角矩阵：行= y轴从上到下，列= x轴从左到右
mat_plot <- t(apply(cor_mat, 2, rev))
q_plot   <- t(apply(q_mat,   2, rev))

# 标星函数（不越过原始 q）
star <- function(q) ifelse(q < 0.001, "***",
                           ifelse(q < 0.01, "**",
                                  ifelse(q < 0.05, "*", "")))

# ---------- 配色：蓝-白-红，色盲友好 ----------
pal <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(256)

# ---------- 输出 PDF ----------
pdf("SuppFig_immune_cor.pdf", width = 7.2, height = 7.2, useDingbats = FALSE)
par(mar = c(8, 8, 3, 1), mgp = c(3, 1, 0), cex.axis = 0.95)

image(1:k, 1:k, mat_plot, col = pal,
      breaks = seq(-1, 1, length.out = 257),
      axes = FALSE, xlab = "", ylab = "",
      main = "Candidate immune fractions (Spearman)")

axis(1, 1:k, cn_short, las = 2)
axis(2, k:1, rev(cn_short), las = 1)
box()

# 格内数值 + 星号（仅下三角）
for (i in 1:k) for (j in 1:k) {
  if (i >= j) {
    rho <- cor_mat[i, j]
    qq  <- q_mat[i, j]
    txt <- sprintf("%.2f%s", rho, star(qq))
    text(i, k - j + 1, txt, cex = 0.9,
         col = ifelse(abs(rho) > 0.6, "white", "black"))
  }
}

# 色标
par(mar = c(8, 8, 3, 4))
image.plot <- function() NULL
# 用 fields 或手动加 colorbar
if (requireNamespace("fields", quietly = TRUE)) {
  fields::image.plot(mat_plot, col = pal, breaks = seq(-1,1,length.out=257),
                     add = TRUE, legend.only = TRUE, smallplot = c(0.88,0.91,0.25,0.75),
                     axis.args = list(cex.axis = 0.8))
} else {
  # 简易色条
  cb <- seq(-1, 1, length.out = 100)
  image(c(0.89, 0.92), cb, matrix(cb, nrow=1), col=pal,
        breaks=seq(-1,1,length.out=257), add=TRUE, axes=FALSE)
  axis(4, at=c(-1,-0.5,0,0.5,1), labels=c("-1","-0.5","0","0.5","1"), las=1, cex.axis=0.8)
}
dev.off()

# ---------- 输出 300 dpi TIFF（期刊常用） ----------
tiff("SuppFig_immune_cor.tiff", width = 2160, height = 2160, res = 300,
     compression = "lzw")
par(mar = c(8, 8, 3, 1), mgp = c(3, 1, 0), cex.axis = 0.95)
image(1:k, 1:k, mat_plot, col = pal, breaks = seq(-1,1,length.out=257),
      axes=FALSE, xlab="", ylab="", main="Candidate immune fractions (Spearman)")
axis(1,1:k,cn_short,las=2); axis(2,k:1,rev(cn_short),las=1); box()
for (i in 1:k) for (j in 1:k) if (i>=j) {
  rho<-cor_mat[i,j]; qq<-q_mat[i,j]
  text(i,k-j+1,sprintf("%.2f%s",rho,star(qq)),cex=0.9,
       col=ifelse(abs(rho)>0.6,"white","black"))
}
dev.off()
# ============ SuppFig_immune_cor 发表级版（修正 5 处硬伤） ============
# 输入：cor_mat, q_mat, frac_cand（你已有）；输出：PDF + TIFF 300dpi
# 依赖：base R 即可（不需要 fields）

star <- function(q) ifelse(q < 0.001, "***",
                           ifelse(q < 0.01, "**",
                                  ifelse(q < 0.05, "*", "")))

k  <- nrow(cor_mat)
cn <- c("Macrophages M0","Macrophages M1","Macrophages M2","Tregs","T cells CD8")
stopifnot(all(cn %in% rownames(cor_mat)))
cor_mat <- cor_mat[cn, cn, drop=FALSE]
q_mat   <- q_mat[cn, cn, drop=FALSE]

# ① 上三角留白（只保留下三角着色）
m_cor <- cor_mat; m_cor[upper.tri(m_cor)] <- NA
m_q   <- q_mat

# 行列映射：行从上到下 = cn 逆序；列从左到右 = cn
mat_plot <- t(apply(m_cor, 2, rev))
q_plot   <- t(apply(m_q,   2, rev))

pal <- colorRampPalette(c("#2166AC","white","#B2182B"))(256)
brk <- seq(-1, 1, length.out = 257)

# ② 自定义 colorbar：画在矩阵右侧图外，独立区域，不被压盖
add_colorbar <- function() {
  cbar_x <- c(0.885, 0.915)      # 图外右侧
  cbar_y <- c(0.22, 0.78)
  cb_seq <- seq(-1, 1, length.out = 256)
  image(cbar_x, cbar_y, matrix(cb_seq, nrow = 1), col = pal,
        breaks = brk, add = TRUE, axes = FALSE)
  rect(cbar_x[1], cbar_y[1], cbar_x[2], cbar_y[2], border = "black")
  axis(4, at = seq(-1, 1, by = 0.5), labels = c("-1.0","-0.5","0.0","0.5","1.0"),
       las = 1, cex.axis = 0.8)
  mtext("Spearman ρ", side = 4, line = 2.6, cex = 0.85)
}

draw_heatmap <- function() {
  par(mar = c(8, 8, 3, 5), mgp = c(3, 0.8, 0), cex.axis = 0.95)
  image(1:k, 1:k, mat_plot, col = pal, breaks = brk,
        axes = FALSE, xlab = "", ylab = "",
        main = "Candidate immune fractions (Spearman)",
        xlim = c(0.5, k + 0.75))              # 给右侧色标留空
  axis(1, 1:k, cn, las = 2)                   # 列：M0→CD8
  axis(2, k:1, rev(cn), las = 1)              # 行：CD8→M0
  box()
  
  # ③ 星号字号收紧到 0.85，数字以 csv 为准（不做任何手动取舍）
  for (i in 1:k) for (j in 1:k) {
    if (i >= j) {                             # 只标下三角
      rho <- cor_mat[i, j]; qq <- q_mat[i, j]
      txt <- sprintf("%.2f%s", rho, star(qq))
      text(i, k - j + 1, txt, cex = 0.85,
           col = ifelse(abs(rho) > 0.6, "white", "black"))
    }
  }
  add_colorbar()
}

# ④ 输出 PDF（矢量）
pdf("SuppFig_immune_cor.pdf", width = 7.6, height = 7.2, useDingbats = FALSE)
draw_heatmap()
dev.off()

# ⑤ 输出 TIFF 300 dpi LZW
tiff("SuppFig_immune_cor.tiff", width = 2280, height = 2160, res = 300,
     compression = "lzw")
draw_heatmap()
dev.off()

cat("done\n")
cn
rownames(cor_mat)
setdiff(cn, rownames(cor_mat))
setdiff(rownames(cor_mat), cn)
# 按你截图实际行名，列/行顺序仍保持 CD8→Treg→M2→M1→M0（下三角读）
cn_raw <- c("T cells CD8", "T cells regulatory (Tregs)",
            "Macrophages M2", "Macrophages M1", "Macrophages M0")
cn_plot <- c("T cells CD8", "Tregs", "Macrophages M2",
             "Macrophages M1", "Macrophages M0")

stopifnot(all(cn_raw %in% rownames(cor_mat)),
          all(cn_raw %in% colnames(q_mat)))

cor_mat <- as.matrix(cor_mat[cn_raw, cn_raw])
q_mat   <- as.matrix(q_mat[cn_raw, cn_raw])
rownames(cor_mat) <- colnames(cor_mat) <- cn_plot
rownames(q_mat)   <- colnames(q_mat)   <- cn_plot

k <- length(cn_plot)
star <- function(q) ifelse(q < 0.001,"***",
                           ifelse(q < 0.01,"**",
                                  ifelse(q < 0.05,"*","")))

m_cor <- cor_mat
m_cor[upper.tri(m_cor)] <- NA
pal <- colorRampPalette(c("#2166ac","#f7f7f7","#b2182b"))(257)
brk <- seq(-1,1,length.out=258)

draw_heatmap <- function() {
  par(mar=c(8,8,3,5), mgp=c(3,0.8,0), cex.axis=0.95)
  image(1:k,1:k,m_cor,col=pal,breaks=brk,axes=FALSE,xlab="",ylab="",
        main="Candidate immune fractions (Spearman)",xlim=c(0.5,k+0.8))
  axis(1,1:k,cn_plot,las=2)
  axis(2,k:1,rev(cn_plot),las=1)
  box()
  for(i in 1:k) for(j in 1:k) if(i>=j){
    rho <- cor_mat[i,j]; qq <- q_mat[i,j]
    text(i,k-j+1,sprintf("%.2f%s",rho,star(qq)),cex=0.85,
         col=ifelse(abs(rho)>0.6,"white","black"))
  }
  cb <- seq(-1,1,length.out=100)
  image(c(k+0.55,k+0.75),cb,matrix(cb,nrow=1),col=pal,breaks=brk,add=TRUE,axes=FALSE)
  rect(k+0.55,1,k+0.75,k,border="black")
  axis(4,at=seq(-1,1,0.5),labels=c("-1.0","-0.5","0.0","0.5","1.0"),las=1,cex.axis=0.8)
  mtext("Spearman ρ",side=4,line=2.6,cex=0.85)
}

pdf("SuppFig_immune_cor.pdf",width=7.6,height=7.2,useDingbats=FALSE)
draw_heatmap(); dev.off()
tiff("SuppFig_immune_cor.tiff",width=2280,height=2160,res=300,compression="lzw")
draw_heatmap(); dev.off()
# cn_plot 顺序固定：CD8, Tregs, M2, M1, M0（行上->下）
# 列顺序反转：M0,M1,M2,Tregs,CD8
col_order <- rev(cn_plot)          # M0 M1 M2 Tregs CD8
row_order <- cn_plot               # CD8 Tregs M2 M1 M0
cor_p <- cor_mat[row_order, col_order]
q_p   <- q_mat[row_order, col_order]
k <- 5

m_cor <- cor_p
m_cor[upper.tri(m_cor)] <- NA      # 只下三角

pal <- colorRampPalette(c("#2166ac","#f7f7f7","#b2182b"))(257)
brk <- seq(-1,1,length.out=258)
star <- function(q) ifelse(q<0.001,"***",ifelse(q<0.01,"**",ifelse(q<0.05,"*","")))

draw_heatmap <- function(){
  par(mar=c(8,8,3,5),mgp=c(3,0.8,0),cex.axis=0.95)
  image(1:k,1:k,m_cor,col=pal,breaks=brk,axes=FALSE,xlab="",ylab="",
        main="Candidate immune fractions (Spearman)",xlim=c(0.5,k+0.9))
  axis(1,1:k,col_order,las=2)
  axis(2,k:1,rev(row_order),las=1)   # 行标签上->下 = row_order
  box()
  for(i in 1:k) for(j in 1:k) if(i>=j){
    rho<-cor_p[i,j]; qq<-q_p[i,j]
    text(i,k-j+1,sprintf("%.2f%s",rho,star(qq)),cex=0.82,
         col=ifelse(abs(rho)>0.6,"white","black"))
  }
  cb<-seq(-1,1,length.out=200)
  image(c(k+0.55,k+0.78),cb,matrix(cb,nrow=1),col=pal,breaks=brk,add=TRUE,axes=FALSE)
  rect(k+0.55,-0.5+1? ) # 用下面干净写法
  rect(k+0.55,0.5,k+0.78,k+0.5,border="black")
  axis(4,at=seq(-1,1,0.5)+0.5? ) # 直接手动映射
  # 色标 y 实际 1~k 对应 -1~1
  axis(4,at=seq(0.5,k+0.5,length.out=5),labels=c("-1.0","-0.5","0.0","0.5","1.0"),las=1,cex.axis=0.8)
  mtext("Spearman ρ",side=4,line=2.6,cex=0.85)
}
pdf("SuppFig_immune_cor.pdf",7.6,7.2,useDingbats=FALSE);draw_heatmap();dev.off()
tiff("SuppFig_immune_cor.tiff",2280,2160,res=300,compression="lzw");draw_heatmap();dev.off()
# ===== 接前面已完成：cor_mat, q_mat 为5x5矩阵，行名含 T cells regulatory (Tregs) =====
cn_raw <- c("T cells CD8","T cells regulatory (Tregs)","Macrophages M2","Macrophages M1","Macrophages M0")
cn_plot <- c("T cells CD8","Tregs","Macrophages M2","Macrophages M1","Macrophages M0")
stopifnot(all(cn_raw %in% rownames(cor_mat)), all(cn_raw %in% colnames(q_mat)))
cor_mat <- as.matrix(cor_mat[cn_raw, cn_raw])
q_mat   <- as.matrix(q_mat[cn_raw, cn_raw])
rownames(cor_mat) <- colnames(cor_mat) <- cn_plot
rownames(q_mat)   <- colnames(q_mat)   <- cn_plot

# 行自上而下 CD8,Tregs,M2,M1,M0；列自左向右 M0,M1,M2,Tregs,CD8
row_order <- cn_plot
col_order <- rev(cn_plot)
cor_p <- cor_mat[row_order, col_order]
q_p   <- q_mat[row_order, col_order]
k <- length(cn_plot)

star <- function(q) ifelse(q<0.001,"***",ifelse(q<0.01,"**",ifelse(q<0.05,"*","")))
m_cor <- cor_p
m_cor[upper.tri(m_cor)] <- NA
pal <- colorRampPalette(c("#2166ac","#f7f7f7","#b2182b"))(257)
brk <- seq(-1,1,length.out=258)

draw_heatmap <- function(){
  par(mar=c(8,8,3,5), mgp=c(3,0.8,0), cex.axis=0.95)
  image(1:k, 1:k, m_cor, col=pal, breaks=brk, axes=FALSE,
        xlab="", ylab="", main="Candidate immune fractions (Spearman)",
        xlim=c(0.5, k+0.9))
  axis(1, 1:k, col_order, las=2)
  axis(2, k:1, rev(row_order), las=1)
  box()
  for(i in 1:k) for(j in 1:k) if(i>=j){
    rho <- cor_p[i,j]; qq <- q_p[i,j]
    text(i, k-j+1, sprintf("%.2f%s", rho, star(qq)), cex=0.82,
         col=ifelse(abs(rho)>0.6,"white","black"))
  }
  # 色标外置：y 从 1 到 k 映射 -1 到 1
  cb <- seq(-1,1,length.out=200)
  image(c(k+0.55, k+0.78), seq(1,k,length.out=200),
        matrix(cb,nrow=1), col=pal, breaks=brk, add=TRUE, axes=FALSE)
  rect(k+0.55, 1, k+0.78, k, border="black")
  axis(4, at=seq(1,k,length.out=5), labels=c("-1.0","-0.5","0.0","0.5","1.0"),
       las=1, cex.axis=0.8)
  mtext("Spearman ρ", side=4, line=2.6, cex=0.85)
}

pdf("SuppFig_immune_cor.pdf", width=7.6, height=7.2, useDingbats=FALSE)
draw_heatmap(); dev.off()
tiff("SuppFig_immune_cor.tiff", width=2280, height=2160, res=300, compression="lzw")
draw_heatmap(); dev.off()
cat("done\n")
trimws(rownames(cor_mat))
dput(rownames(cor_mat))
setdiff(c("T cells CD8","T cells regulatory (Tregs)","Macrophages M2","Macrophages M1","Macrophages M0"), trimws(rownames(cor_mat)))
# 当前 cor_mat / q_mat 真实行名：CD8, Tregs, M2, M1, M0
cn_raw <- c("T cells CD8","Tregs","Macrophages M2","Macrophages M1","Macrophages M0")
cn_plot <- cn_raw

stopifnot(all(cn_raw %in% rownames(cor_mat)),
          all(cn_raw %in% colnames(cor_mat)),
          all(cn_raw %in% rownames(q_mat)),
          all(cn_raw %in% colnames(q_mat)))

cor_mat <- as.matrix(cor_mat[cn_raw, cn_raw])
q_mat   <- as.matrix(q_mat[cn_raw, cn_raw])
rownames(cor_mat) <- colnames(cor_mat) <- cn_plot
rownames(q_mat)   <- colnames(q_mat)   <- cn_plot

# 行自上而下 CD8,Tregs,M2,M1,M0；列自左向右 M0,M1,M2,Tregs,CD8
row_order <- cn_plot
col_order <- rev(cn_plot)
cor_p <- cor_mat[row_order, col_order]
q_p   <- q_mat[row_order, col_order]
k <- length(cn_plot)

star <- function(q) ifelse(q<0.001,"***",ifelse(q<0.01,"**",ifelse(q<0.05,"*","")))
m_cor <- cor_p
m_cor[upper.tri(m_cor)] <- NA
pal <- colorRampPalette(c("#2166ac","#f7f7f7","#b2182b"))(257)
brk <- seq(-1,1,length.out=258)

draw_heatmap <- function(){
  par(mar=c(8,8,3,5), mgp=c(3,0.8,0), cex.axis=0.95)
  image(1:k,1:k,m_cor,col=pal,breaks=brk,axes=FALSE,xlab="",ylab="",
        main="Candidate immune fractions (Spearman)",xlim=c(0.5,k+0.9))
  axis(1,1:k,col_order,las=2)
  axis(2,k:1,rev(row_order),las=1)
  box()
  for(i in 1:k) for(j in 1:k) if(i>=j){
    rho<-cor_p[i,j]; qq<-q_p[i,j]
    text(i,k-j+1,sprintf("%.2f%s",rho,star(qq)),cex=0.82,
         col=ifelse(abs(rho)>0.6,"white","black"))
  }
  cb<-seq(-1,1,length.out=200)
  image(c(k+0.55,k+0.78),seq(1,k,length.out=200),matrix(cb,nrow=1),
        col=pal,breaks=brk,add=TRUE,axes=FALSE)
  rect(k+0.55,1,k+0.78,k,border="black")
  axis(4,at=seq(1,k,length.out=5),labels=c("-1.0","-0.5","0.0","0.5","1.0"),las=1,cex.axis=0.8)
  mtext("Spearman ρ",side=4,line=2.6,cex=0.85)
}

pdf("SuppFig_immune_cor.pdf",width=7.6,height=7.2,useDingbats=FALSE)
draw_heatmap(); dev.off()
tiff("SuppFig_immune_cor.tiff",width=2280,height=2160,res=300,compression="lzw")
draw_heatmap(); dev.off()
cat("done\n")
cn_raw <- c("T cells CD8","Tregs","Macrophages M2","Macrophages M1","Macrophages M0")
cn_plot <- cn_raw
stopifnot(all(cn_raw %in% rownames(cor_mat)), all(cn_raw %in% colnames(q_mat)))
C <- as.matrix(cor_mat[cn_raw,cn_raw]); Q <- as.matrix(q_mat[cn_raw,cn_raw])
rownames(C)<-colnames(C)<-cn_plot; rownames(Q)<-colnames(Q)<-cn_plot

# 视觉：行从上到下 CD8,Tregs,M2,M1,M0；列从左到右 M0,M1,M2,Tregs,CD8
rord <- cn_plot; cord <- rev(cn_plot)
P <- C[rord,cord]; PQ <- Q[rord,cord]; k<-5
M <- P; M[upper.tri(M)] <- NA   # 视觉上三角纯白

star <- function(q) ifelse(q<0.001,"***",ifelse(q<0.01,"**",ifelse(q<0.05,"*","")))
pal <- colorRampPalette(c("#2166ac","#f7f7f7","#b2182b"))(257)
brk <- seq(-1,1,length.out=258)

draw <- function(){
  par(mar=c(8,8,3,5),mgp=c(3,.8,0),cex.axis=.95)
  image(1:k,1:k,M,col=pal,breaks=brk,axes=FALSE,xlab="",ylab="",
        main="Candidate immune fractions (Spearman)",xlim=c(.5,k+.9))
  axis(1,1:k,cord,las=2); axis(2,k:1,rev(rord),las=1); box()
  for(i in 1:k) for(j in 1:k) if(i>=j){       # 视觉下三角：行号i>=列号j
    rho<-P[i,j]; qq<-PQ[i,j]
    text(i,k-j+1,sprintf("%.2f%s",rho,star(qq)),cex=.82,
         col=ifelse(abs(rho)>.6,"white","black"))
  }
  cb<-seq(-1,1,length.out=200)
  image(c(k+.55,k+.78),seq(1,k,length.out=200),matrix(cb,nrow=1),
        col=pal,breaks=brk,add=TRUE,axes=FALSE)
  rect(k+.55,1,k+.78,k,border="black")
  axis(4,at=seq(1,k,length.out=5),labels=c("-1.0","-0.5","0.0","0.5","1.0"),las=1,cex.axis=.8)
  mtext("Spearman ρ",side=4,line=2.6,cex=.85)
}
pdf("SuppFig_immune_cor.pdf",7.6,7.2,useDingbats=FALSE);draw();dev.off()
tiff("SuppFig_immune_cor.tiff",2280,2160,res=300,compression="lzw");draw();dev.off()
cn_raw <- c("T cells CD8","Tregs","Macrophages M2","Macrophages M1","Macrophages M0")
cn_plot <- cn_raw
stopifnot(all(cn_raw %in% rownames(cor_mat)), all(cn_raw %in% colnames(q_mat)),
          all(cn_raw %in% colnames(cor_mat)), all(cn_raw %in% rownames(q_mat)))
C <- as.matrix(cor_mat[cn_raw, cn_raw]); Q <- as.matrix(q_mat[cn_raw, cn_raw])
rownames(C) <- colnames(C) <- cn_plot; rownames(Q) <- colnames(Q) <- cn_plot

# 视觉行序(上→下): CD8,Tregs,M2,M1,M0 ; 列序(左→右): M0,M1,M2,Tregs,CD8
rord <- cn_plot; cord <- rev(cn_plot); k <- 5
P  <- C[rord, cord]; PQ <- Q[rord, cord]

# 绘图矩阵：仅视觉下三角(i行>=j列)填值，上三角NA纯白
M <- matrix(NA_real_, k, k)
for(i in 1:k) for(j in 1:k) if(i >= j) M[i,j] <- P[i,j]

star <- function(q) ifelse(q<0.001,"***",ifelse(q<0.01,"**",ifelse(q<0.05,"*","")))
# 蓝=负 白=0 红=正，严格 -1~1
pal <- colorRampPalette(c("#2166ac","#f7f7f7","#b2182b"))(256)
brk <- seq(-1, 1, length.out=257)

draw <- function(){
  par(mar=c(8,8,3,5), mgp=c(3,0.8,0), cex.axis=0.95)
  # image 的 x=列j, y=行i；y轴向上增大，故行1画在底部→用 y=i 但轴标签反转
  image(1:k, 1:k, M, col=pal, breaks=brk, axes=FALSE, xlab="", ylab="",
        main="Candidate immune fractions (Spearman)", xlim=c(0.5,k+0.95))
  axis(1, 1:k, cord, las=2)
  axis(2, 1:k, rord, las=1)   # 行1=CD8在底，行5=M0在顶，与图一致
  box()
  for(i in 1:k) for(j in 1:k) if(i >= j){
    rho <- P[i,j]; qq <- PQ[i,j]
    text(j, i, sprintf("%.2f%s", rho, star(qq)), cex=0.82,
         col=ifelse(abs(rho)>0.6,"white","black"))
  }
  # 色标：y 1~k 映射 -1~1
  cb <- seq(-1,1,length.out=200)
  image(c(k+0.55,k+0.78), seq(1,k,length.out=200), matrix(cb,nrow=1),
        col=pal, breaks=brk, add=TRUE, axes=FALSE)
  rect(k+0.55,1,k+0.78,k,border="black")
  axis(4, at=seq(1,k,length.out=5), labels=c("-1.0","-0.5","0.0","0.5","1.0"), las=1, cex.axis=0.8)
  mtext("Spearman ρ", side=4, line=2.6, cex=0.85)
}
pdf("SuppFig_immune_cor.pdf",7.6,7.2,useDingbats=FALSE); draw(); dev.off()
tiff("SuppFig_immune_cor.tiff",2280,2160,res=300,compression="lzw"); draw(); dev.off()
cat("done\n")
cn <- c("T cells CD8","Tregs","Macrophages M2","Macrophages M1","Macrophages M0")
stopifnot(all(cn %in% rownames(cor_mat)), all(cn %in% colnames(q_mat)))
C <- as.matrix(cor_mat[cn,cn]); Q <- as.matrix(q_mat[cn,cn])
rownames(C)<-colnames(C)<-cn; rownames(Q)<-colnames(Q)<-cn

# 视觉行(底→顶)=cn；视觉列(左→右)=rev(cn)
rord <- cn; cord <- rev(cn); k <- 5
# 取数：视觉第i行(底起)、第j列(左起) = 原矩阵[rord[i], cord[j]]
P  <- matrix(NA_real_,k,k); PQ <- matrix(NA_real_,k,k)
for(i in 1:k) for(j in 1:k){ P[i,j]<-C[rord[i],cord[j]]; PQ[i,j]<-Q[rord[i],cord[j]] }

star <- function(q) ifelse(q<0.001,"***",ifelse(q<0.01,"**",ifelse(q<0.05,"*","")))
M <- P; M[upper.tri(M)] <- NA          # 视觉上三角纯白
pal <- colorRampPalette(c("#2166ac","#f7f7f7","#b2182b"))(257)
brk <- seq(-1,1,length.out=258)

draw <- function(){
  par(mar=c(8,8,3,5),mgp=c(3,.8,0),cex.axis=.95)
  image(1:k,1:k,M,col=pal,breaks=brk,axes=FALSE,xlab="",ylab="",
        main="Candidate immune fractions (Spearman)",xlim=c(.5,k+.95))
  axis(1,1:k,cord,las=2); axis(2,1:k,rord,las=1); box()
  for(i in 1:k) for(j in 1:k) if(i>=j){  # 视觉下三角：行号i>=列号j
    rho<-P[i,j]; qq<-PQ[i,j]
    text(j,i,sprintf("%.2f%s",rho,star(qq)),cex=.82,
         col=ifelse(abs(rho)>.6,"white","black"))
  }
  cb<-seq(-1,1,length.out=200)
  image(c(k+.55,k+.78),seq(1,k,length.out=200),matrix(cb,nrow=1),
        col=pal,breaks=brk,add=TRUE,axes=FALSE)
  rect(k+.55,1,k+.78,k,border="black")
  axis(4,at=seq(1,k,length.out=5),labels=c("-1.0","-0.5","0.0","0.5","1.0"),las=1,cex.axis=.8)
  mtext("Spearman ρ",side=4,line=2.6,cex=.85)
}
pdf("SuppFig_immune_cor.pdf",7.6,7.2,useDingbats=FALSE);draw();dev.off()
tiff("SuppFig_immune_cor.tiff",2280,2160,res=300,compression="lzw");draw();dev.off()
cat("done\n")
cn <- c("T cells CD8","Tregs","Macrophages M2","Macrophages M1","Macrophages M0")
stopifnot(all(cn %in% rownames(cor_mat)), all(cn %in% colnames(cor_mat)),
          all(cn %in% rownames(q_mat)), all(cn %in% colnames(q_mat)))
C <- as.matrix(cor_mat[cn,cn]); Q <- as.matrix(q_mat[cn,cn])
rownames(C)<-colnames(C)<-cn; rownames(Q)<-colnames(Q)<-cn

rord <- cn          # 视觉行：底 CD8 → 顶 M0
cord <- rev(cn)     # 视觉列：左 M0 → 右 CD8
k <- 5
P <- matrix(NA_real_,k,k); PQ <- matrix(NA_real_,k,k)
for(i in 1:k) for(j in 1:k){ P[i,j]<-C[rord[i],cord[j]]; PQ[i,j]<-Q[rord[i],cord[j]] }

# 视觉下三角 = i + j >= k + 1 （左下三角，含反对角）
keep <- outer(1:k,1:k,function(i,j) i+j >= k+1)
M <- P; M[!keep] <- NA

star <- function(q) ifelse(q<0.001,"***",ifelse(q<0.01,"**",ifelse(q<0.05,"*","")))
pal <- colorRampPalette(c("#2166ac","#f7f7f7","#b2182b"))(257)
brk <- seq(-1,1,length.out=258)

draw <- function(){
  par(mar=c(8,8,3,5),mgp=c(3,.8,0),cex.axis=.95)
  image(1:k,1:k,M,col=pal,breaks=brk,axes=FALSE,xlab="",ylab="",
        main="Candidate immune fractions (Spearman)",xlim=c(.5,k+.95))
  axis(1,1:k,cord,las=2); axis(2,1:k,rord,las=1); box()
  for(i in 1:k) for(j in 1:k) if(keep[i,j]){
    rho<-P[i,j]; qq<-PQ[i,j]
    text(j,i,sprintf("%.2f%s",rho,star(qq)),cex=.82,
         col=ifelse(abs(rho)>.6,"white","black"))
  }
  cb<-seq(-1,1,length.out=200)
  image(c(k+.55,k+.78),seq(1,k,length.out=200),matrix(cb,nrow=1),
        col=pal,breaks=brk,add=TRUE,axes=FALSE)
  rect(k+.55,1,k+.78,k,border="black")
  axis(4,at=seq(1,k,length.out=5),labels=c("-1.0","-0.5","0.0","0.5","1.0"),las=1,cex.axis=.8)
  mtext("Spearman ρ",side=4,line=2.6,cex=.85)
}
pdf("SuppFig_immune_cor.pdf",7.6,7.2,useDingbats=FALSE);draw();dev.off()
tiff("SuppFig_immune_cor.tiff",2280,2160,res=300,compression="lzw");draw();dev.off()
cat("done\n")
cn <- c("T cells CD8","Tregs","Macrophages M2","Macrophages M1","Macrophages M0")
stopifnot(all(cn %in% rownames(cor_mat)), all(cn %in% rownames(q_mat)))
C <- as.matrix(cor_mat[cn,cn]); Q <- as.matrix(q_mat[cn,cn])
rownames(C)<-colnames(C)<-cn; rownames(Q)<-colnames(Q)<-cn

# 视觉：行顶→底 = M0,M1,M2,Treg,CD8；列左→右 = M0,M1,M2,Treg,CD8
rord <- rev(cn); cord <- cn; k <- 5
P <- matrix(NA_real_,k,k); PQ <- matrix(NA_real_,k,k)
for(i in 1:k) for(j in 1:k){ P[i,j]<-C[rord[i],cord[j]]; PQ[i,j]<-Q[rord[i],cord[j]] }

# 保留视觉上三角 i<=j（含对角），左下纯白
keep <- outer(1:k,1:k,function(i,j) i<=j)
M <- P; M[!keep] <- NA

star <- function(q) ifelse(q<0.001,"***",ifelse(q<0.01,"**",ifelse(q<0.05,"*","")))
pal <- colorRampPalette(c("#2166ac","#f7f7f7","#b2182b"))(257)
brk <- seq(-1,1,length.out=258)

draw <- function(){
  par(mar=c(8,8,3,5),mgp=c(3,.8,0),cex.axis=.95)
  image(1:k,1:k,M,col=pal,breaks=brk,axes=FALSE,xlab="",ylab="",
        main="Candidate immune fractions (Spearman)",xlim=c(.5,k+.95))
  axis(1,1:k,cord,las=2)
  axis(2,k:1,rord,las=1)   # 顶行M0在y=k，底行CD8在y=1
  box()
  for(i in 1:k) for(j in 1:k) if(keep[i,j]){
    rho<-P[i,j]; qq<-PQ[i,j]
    text(j,k-i+1,sprintf("%.2f%s",rho,star(qq)),cex=.82,
         col=ifelse(abs(rho)>.6,"white","black"))
  }
  cb<-seq(-1,1,length.out=200)
  image(c(k+.55,k+.78),seq(1,k,length.out=200),matrix(cb,nrow=1),
        col=pal,breaks=brk,add=TRUE,axes=FALSE)
  rect(k+.55,1,k+.78,k,border="black")
  axis(4,at=seq(1,k,length.out=5),labels=c("-1.0","-0.5","0.0","0.5","1.0"),las=1,cex.axis=.8)
  mtext("Spearman ρ",side=4,line=2.6,cex=.85)
}
pdf("SuppFig_immune_cor_upper.pdf",7.6,7.2,useDingbats=FALSE);draw();dev.off()
tiff("SuppFig_immune_cor_upper.tiff",2280,2160,res=300,compression="lzw");draw();dev.off()
cat("done\n")
install.packages(c("tidyverse","rstatix","ggpubr"))
library(dplyr); library(tidyr); library(ggplot2); library(rstatix); library(ggpubr)
colnames(dat)
library(dplyr); library(tidyr); library(ggplot2); library(rstatix)
# 确认样本对齐：imm_mat 行名 = dat 样本名，或加 sample 列 merge
imm_df <- as.data.frame(imm_mat)
imm_df$sample <- rownames(imm_df)
dat$sample <- rownames(dat)   # 按你实际样本ID列改
dat2 <- dat %>% left_join(imm_df, by="sample")

colnames(dat2)  # 找真实免疫列名
imm <- c("M0","M1","M2","T cells regulatory (Tregs)","CD8 T cells") # 按上面输出改
cn  <- c("巨噬细胞M0","巨噬细胞M1","巨噬细胞M2","调节性T细胞","CD8⁺ T细胞")

dat2$grp <- factor(ifelse(dat2$SPP1 >= median(dat2$SPP1,na.rm=TRUE),"SPP1-High","SPP1-Low"),
                   levels=c("SPP1-Low","SPP1-High"))
long <- dat2 %>% select(grp,all_of(imm)) %>% pivot_longer(-grp,names_to="cell",values_to="frac")
long$cell <- factor(long$cell,levels=imm,labels=cn)
stat <- long %>% group_by(cell) %>% wilcox_test(frac~grp) %>% adjust_pvalue(method="BH") %>%
  mutate(lab=ifelse(p.adjust<0.001,"***",ifelse(p.adjust<0.01,"**",ifelse(p.adjust<0.05,"*","ns"))))
summ <- long %>% group_by(cell,grp) %>% summarise(m=mean(frac),se=sd(frac)/sqrt(n()),.groups="drop")
ymax <- max(summ$m+summ$se)*1.08
p <- ggplot(summ,aes(cell,m,group=grp,color=grp))+geom_line(linewidth=1)+geom_point(size=3)+
  geom_errorbar(aes(ymin=m-se,ymax=m+se),width=.15)+
  scale_color_manual(values=c("SPP1-Low"="#2166ac","SPP1-High"="#b2182b"))+
  labs(title="SPP1高/低组免疫组分相线图",x="免疫细胞",y="组分分数",color="分组")+
  theme_bw(base_size=12)+theme(axis.text.x=element_text(angle=45,hjust=1),text=element_text(family="SimHei"))
for(i in 1:nrow(stat)) p <- p+annotate("text",x=i,y=ymax,label=stat$lab[i],size=4)
ggsave("SuppFig_SPP1_immune.pdf",p,width=7,height=5)
ggsave("SuppFig_SPP1_immune.tiff",p,width=2100,height=1500,res=300)
library(ggplot2); library(ggpubr)

dat$grp <- factor(ifelse(dat$SPP1 >= median(dat$SPP1, na.rm=TRUE),
                         "SPP1-High","SPP1-Low"),
                  levels=c("SPP1-Low","SPP1-High"))

p <- ggplot(dat, aes(grp, score, fill=grp)) +
  geom_boxplot(alpha=0.8, outlier.shape=NA) +
  geom_jitter(width=0.15, size=1.2, color="grey30") +
  stat_compare_means(method="wilcox.test", label="p.signif") +
  scale_fill_manual(values=c("SPP1-Low"="#2166ac","SPP1-High"="#b2182b")) +
  labs(title="SPP1高/低组免疫浸润评分比较", x="", y="Immune score") +
  theme_bw(base_size=12) +
  theme(legend.position="none",
        text=element_text(family="SimHei"))

ggsave("SuppFig_SPP1_immune_score.pdf",  p, width=5, height=4)
ggsave("SuppFig_SPP1_immune_score.tiff", p, width=1500, height=1200, res=300)
print(p)
p <- ggplot(dat, aes(grp, score, fill=grp)) +
  geom_boxplot(alpha=0.8, outlier.shape=NA) +
  geom_jitter(width=0.15, size=1.2, color="grey30") +
  stat_compare_means(method="wilcox.test", label="p.signif") +
  scale_fill_manual(values=c("SPP1-Low"="#2166ac","SPP1-High"="#b2182b")) +
  labs(title="Immune score by SPP1 expression", x="", y="Immune score") +
  theme_bw(base_size=12) + theme(legend.position="none")
print(p)
ggsave("SuppFig_SPP1_immune_score.pdf", p, width=5, height=4)
ggsave("SuppFig_SPP1_immune_score.tiff", p, width=1500, height=1200, res=300)
ggsave("SuppFig_SPP1_immune_score.tiff", p,
       width=5, height=4, units="in", dpi=300)
# 等价于 1500×1200 像素
colnames(dat)
# 或如果对象叫 expr/score/metadata
colnames(score)