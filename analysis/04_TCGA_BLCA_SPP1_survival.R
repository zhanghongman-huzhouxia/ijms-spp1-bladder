setwd("D:/膀胱癌空转")
getwd()
file.exists("TCGA-BLCA.star_tpm.tsv")   # 必须 TRUE
file.exists("TCGA-BLCA.survival.tsv")   # 必须 TRUE
expr <- read.delim("TCGA-BLCA.star_tpm.tsv", row.names=1, check.names=FALSE)
surv <- read.delim("TCGA-BLCA.survival.tsv", check.names=FALSE)
dim(expr)
dim(surv)
head(rownames(expr))
head(colnames(expr))
head(surv)
list.files(pattern="annotation|gtf|ensembl|gene.*sym|tp2gene", ignore.case=TRUE)
rn_base <- sub("\\..*$", "", rownames(expr))
i_spp1 <- match("ENSG00000118785", rn_base)
i_spp1
rownames(expr)[i_spp1]
colnames(expr) <- substr(colnames(expr), 1, 12)
surv$sample <- substr(surv$sample, 1, 12)
expr <- log2(expr + 1)
cat("expr:", dim(expr), " 样本重复:", anyDuplicated(colnames(expr)), "\n")
cat("surv:", nrow(surv), " 样本重复:", anyDuplicated(surv$sample), "\n")
dup_col <- duplicated(colnames(expr))
cat("expr重复列数:", sum(dup_col), "\n")
expr <- expr[, !dup_col]
cat("去重后expr:", dim(expr), " 重复:", anyDuplicated(colnames(expr)), "\n")
dup_surv <- duplicated(surv$sample)
cat("surv重复行数:", sum(dup_surv), "\n")
surv <- surv[!dup_surv, ]
cat("去重后surv:", nrow(surv), " 重复:", anyDuplicated(surv$sample), "\n")
rn_base <- sub("\\..*$", "", rownames(expr))
id2sym <- c(
  "ENSG00000118785"="SPP1",
  "ENSG00000169679"="CD3D", "ENSG00000198851"="CD3E", "ENSG00000153563"="CD8A",
  "ENSG00000129226"="CD68", "ENSG00000172575"="CD163", "ENSG00000136634"="IL10",
  "ENSG00000142765"="FN1",  "ENSG00000107796"="ACTA2", "ENSG00000111450"="DCN",
  "ENSG00000105329"="TGFB1","ENSG00000260314"="MRC1",  "ENSG00000107562"="TAGLN",
  "ENSG00000108821"="COL1A1","ENSG00000280241"="COL1A2"
)
hit <- id2sym %in% rn_base
print(data.frame(id=names(id2sym), sym=unname(id2sym), hit=hit))

i_spp1 <- match("ENSG00000118785", rn_base)
spp1 <- as.numeric(expr[i_spp1, ]); names(spp1) <- colnames(expr)
dat <- merge(data.frame(sample=names(spp1), SPP1=spp1), surv, by="sample")
dat$SPP1_grp <- ifelse(dat$SPP1 > median(dat$SPP1), "SPP1-High", "SPP1-Low")
dim(dat); table(dat$SPP1_grp); summary(dat$SPP1)
# 只保留在 expr 里命中的基因
sig_immune <- c("CD3D","CD3E","CD8A","CD68","CD163","IL10")
sig_stroma <- c("FN1","ACTA2","DCN","TGFB1","TAGLN","COL1A1","COL1A2")

get_sym_rows <- function(vec){
  ids <- names(id2sym)[match(vec, id2sym)]
  ids <- ids[ids %in% rn_base]
  setNames(match(ids, rn_base), vec[match(ids, names(id2sym))])
}
ri <- get_sym_rows(sig_immune); rs <- get_sym_rows(sig_stroma)
cat("免疫命中:", paste(names(ri), collapse=","), "\n")
cat("基质命中:", paste(names(rs), collapse=","), "\n")

zscore <- function(x) as.numeric(scale(x))
score_set <- function(rows){
  mat <- t(expr[rows, , drop=FALSE])
  colnames(mat) <- names(rows)
  apply(mat, 2, zscore) |> rowMeans()
}
dat$ImmuneScore <- score_set(ri)[dat$sample]
dat$StromaScore <- score_set(rs)[dat$sample]
dat$ESTIMATE <- dat$ImmuneScore + dat$StromaScore
summary(dat[,c("ImmuneScore","StromaScore","ESTIMATE")])
score_set <- function(rows){
  mat <- t(expr[rows, , drop=FALSE])   # 样本 × 基因
  zmat <- apply(mat, 2, zscore)        # 每列基因做z
  sc <- rowMeans(zmat)                 # 每样本均值
  names(sc) <- colnames(expr)          # 关键：补样本名
  sc
}
dat$ImmuneScore <- score_set(ri)[dat$sample]
dat$StromaScore <- score_set(rs)[dat$sample]
dat$ESTIMATE <- dat$ImmuneScore + dat$StromaScore
summary(dat[,c("ImmuneScore","StromaScore","ESTIMATE")])
t.test(ImmuneScore ~ SPP1_grp, data=dat)
t.test(StromaScore ~ SPP1_grp, data=dat)
t.test(ESTIMATE    ~ SPP1_grp, data=dat)
cor(dat$SPP1, dat$StromaScore, method="spearman")
cor(dat$SPP1, dat$ImmuneScore, method="spearman")
t.test(ImmuneScore ~ SPP1_grp, data=dat)
t.test(StromaScore ~ SPP1_grp, data=dat)
# 两组均值
aggregate(cbind(ImmuneScore,StromaScore,ESTIMATE) ~ SPP1_grp, dat, mean)
t.test(ImmuneScore ~ SPP1_grp, data=dat)
t.test(StromaScore ~ SPP1_grp, data=dat)

colnames(surv)   # 贴回真实 time/status 列名
library(survival); library(survminer)
# 以下按实际列名替换 time,status
fit <- survfit(Surv(time, status) ~ SPP1_grp, data=dat)
ggsurvplot(fit, data=dat, pval=TRUE, risk.table=TRUE,
           palette=c("#2E86AB","#A23B72"), xlab="Time")
cox1 <- coxph(Surv(time, status) ~ SPP1_grp, data=dat)
cox2 <- coxph(Surv(time, status) ~ SPP1 + ImmuneScore + StromaScore, data=dat)
summary(cox1); summary(cox2)
colnames(dat)
colnames(surv)
t.test(ImmuneScore ~ SPP1_grp, data=dat)
t.test(StromaScore ~ SPP1_grp, data=dat)
# ESTIMATE 前面已出 p<2.2e-16
library(survival); library(survminer)
table(dat$OS, useNA="ifany")   # 确认 0/1 编码
summary(dat$OS.time)

fit <- survfit(Surv(OS.time, OS) ~ SPP1_grp, data=dat)
ggsurvplot(fit, data=dat, pval=TRUE, risk.table=TRUE,
           palette=c("#2E86AB","#A23B72"), xlab="Overall survival (days)")

cox1 <- coxph(Surv(OS.time, OS) ~ SPP1_grp, data=dat)
cox2 <- coxph(Surv(OS.time, OS) ~ SPP1 + ImmuneScore + StromaScore, data=dat)
summary(cox1)
summary(cox2)
library(survminer); library(ggplot2)
fit <- survfit(Surv(OS.time, OS) ~ SPP1_grp, data=dat)
p <- ggsurvplot(fit, data=dat, pval=TRUE, risk.table=TRUE,
                palette=c("#2E86AB","#A23B72"), xlab="Overall survival (days)")
ggsave("D:/膀胱癌空转/KM_SPP1_OS.png", plot=p$plot,
       width=8, height=6, dpi=300)
ggsave("D:/膀胱癌空转/KM_SPP1_OS_full.png", plot=p,
       width=8, height=8, dpi=300)   # 含风险表
library(survival); library(survminer)
dat$SPP1_grp <- factor(dat$SPP1_grp, levels=c("SPP1-High","SPP1-Low"))
fit <- survfit(Surv(OS.time, OS) ~ SPP1_grp, data=dat)

p <- ggsurvplot(
  fit, data=dat,
  pval = TRUE,
  risk.table = TRUE,
  risk.table.height = 0.35,
  risk.table.fontsize = 3.2,
  risk.table.y.text = FALSE,      # 去掉左侧长 Strata 标签，图例已说明分组
  tables.y.text = FALSE,
  palette = c("#2E86AB","#A23B72"),
  xlab = "Overall survival (days)",
  legend.title = "Strata",
  ggtheme = theme_bw(base_size = 12)
)

tiff("D:/膀胱癌空转/KM_SPP1_OS_full.tiff", width=8, height=9, units="in", res=300)
print(p)
dev.off()

ggsave("D:/膀胱癌空转/KM_SPP1_OS.png", plot=p$plot, width=8, height=6, dpi=300)
library(ggplot2); library(ggpubr)
dat$SPP1_grp <- factor(dat$SPP1_grp, levels=c("SPP1-High","SPP1-Low"))

p_imm <- ggboxplot(dat, x="SPP1_grp", y="ImmuneScore",
                   color="SPP1_grp", palette=c("#2E86AB","#A23B72"),
                   add="jitter", ylab="ESTIMATE ImmuneScore",
                   xlab="SPP1 expression group") +
  stat_compare_means(method="wilcox.test", label="p.signif") +
  theme_bw(base_size=12)

p_str <- ggboxplot(dat, x="SPP1_grp", y="StromaScore",
                   color="SPP1_grp", palette=c("#2E86AB","#A23B72"),
                   add="jitter", ylab="ESTIMATE StromalScore",
                   xlab="SPP1 expression group") +
  stat_compare_means(method="wilcox.test", label="p.signif") +
  theme_bw(base_size=12)

library(cowplot)
p_box <- plot_grid(p_imm, p_str, ncol=2, labels=c("A","B"))
ggsave("D:/膀胱癌空转/Immune_Stroma_by_SPP1.png", p_box, width=10, height=5, dpi=300)
tiff("D:/膀胱癌空转/Immune_Stroma_by_SPP1.tiff", width=10, height=5, units="in", res=300)
print(p_box); dev.off()
list.files("D:/膀胱癌空转", pattern="Immune_Stroma_by_SPP1")
library(tidyr); library(ggplot2); library(ggpubr)
# 若 M2Sig / FibroSig 已算好存在 dat 里，直接进向量
cols <- c("ImmuneScore","StromaScore","M2Sig","FibroSig")
cols <- cols[cols %in% colnames(dat)]   # 没算的自动跳过，不报错

dat_long <- dat[, c("SPP1_grp", cols)] |>
  pivot_longer(cols = all_of(cols), names_to = "Signature", values_to = "Score")

p_facet <- ggplot(dat_long, aes(SPP1_grp, Score, color = SPP1_grp)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.8) +
  geom_jitter(width = 0.2, size = 0.4, alpha = 0.35) +
  stat_compare_means(method = "wilcox.test", label = "p.signif",
                     label.y.npc = 0.95) +
  facet_wrap(~ Signature, scales = "free_y", ncol = 2) +
  scale_color_manual(values = c("SPP1-High"="#2E86AB","SPP1-Low"="#A23B72")) +
  labs(x = "SPP1 group", y = "Signature score (z)") +
  theme_bw(base_size = 12) + theme(legend.position = "none")

ggsave("D:/膀胱癌空转/SPP1_multisig_facet.png", p_facet, width = 10, height = 8, dpi = 300)
tiff("D:/膀胱癌空转/SPP1_multisig_facet.tiff", width = 10, height = 8, units = "in", res = 300)
print(p_facet); dev.off()
library(tidyr); library(ggplot2); library(ggpubr)
cols <- intersect(c("ImmuneScore","StromaScore","M2Sig","FibroSig"), colnames(dat))
dat_long <- dat[,c("SPP1_grp",cols)] %>%
  pivot_longer(all_of(cols), names_to="Signature", values_to="Score")
ggplot(dat_long,aes(SPP1_grp,Score,color=SPP1_grp))+
  geom_boxplot(outlier.size=0.3,alpha=.8)+geom_jitter(width=.2,size=.35,alpha=.3)+
  stat_compare_means(method="wilcox.test",label="p.signif",label.y.npc=.95)+
  facet_wrap(~Signature,scales="free_y",ncol=2)+
  scale_color_manual(values=c("SPP1-High"="#2E86AB","SPP1-Low"="#A23B72"))+
  labs(x="SPP1 group",y="Signature score (z)")+theme_bw(12)+theme(legend.position="none")
ggsave("D:/膀胱癌空转/SPP1_multisig_facet.tiff",width=10,height=8,units="in",res=300)
# 先存 png（ggsave 用 dpi）
ggsave("D:/膀胱癌空转/SPP1_multisig_facet.png",
       p_facet, width=10, height=8, dpi=300)

# 再存 tiff（用 tiff 设备）
tiff("D:/膀胱癌空转/SPP1_multisig_facet.tiff",
     width=10, height=8, units="in", res=300)
print(p_facet)
dev.off()
cols <- c("ImmuneScore","StromaScore","M2Sig","FibroSig")
setdiff(cols, colnames(dat))   # 打印出来就是没算的
setdiff(dat$sample, colnames(expr))   # 应为空
setdiff(colnames(expr), dat$sample)   # 应为空
sig_m2    <- c("CD163","MRC1","MS4A7","MSR1","CSF1R")
sig_fibro <- c("COL1A1","COL3A1","ACTA2","FAP","PDGFRB","THY1")

m2_mat  <- get_sym_rows(sig_m2)
fib_mat <- get_sym_rows(sig_fibro)
cat("M2 hit:", nrow(m2_mat), " Fibro hit:", nrow(fib_mat), "\n")

if(nrow(m2_mat)>0)  dat$M2Sig    <- as.numeric(scale(score_set(m2_mat)[dat$sample]))
if(nrow(fib_mat)>0) dat$FibroSig <- as.numeric(scale(score_set(fib_mat)[dat$sample]))

setdiff(c("ImmuneScore","StromaScore","M2Sig","FibroSig"), colnames(dat))
m2_score  <- score_set(m2_mat)    # 向量或矩阵，names = 样本
fib_score <- score_set(fib_mat)

cat("m2 names:", length(names(m2_score)), " fib names:", length(names(fib_score)), "\n")

# 强制转成具名向量，避免矩阵下标陷阱
if(is.matrix(m2_score))  m2_score  <- m2_score[,1]
if(is.matrix(fib_score)) fib_score <- fib_score[,1]

dat$M2Sig    <- as.numeric(scale(m2_score[dat$sample]))
dat$FibroSig <- as.numeric(scale(fib_score[dat$sample]))

setdiff(c("ImmuneScore","StromaScore","M2Sig","FibroSig"), colnames(dat))
library(tidyr); library(ggplot2); library(ggpubr)
cols <- c("ImmuneScore","StromaScore","M2Sig","FibroSig")
dat_long <- dat[,c("SPP1_grp",cols)] %>%
  pivot_longer(all_of(cols), names_to="Signature", values_to="Score")

p_facet <- ggplot(dat_long,aes(SPP1_grp,Score,color=SPP1_grp))+
  geom_boxplot(outlier.size=.3,alpha=.8)+
  geom_jitter(width=.2,size=.35,alpha=.3)+
  stat_compare_means(method="wilcox.test",label="p.signif",label.y.npc=.95)+
  facet_wrap(~Signature,scales="free_y",ncol=2)+
  scale_color_manual(values=c("SPP1-High"="#2E86AB","SPP1-Low"="#A23B72"))+
  labs(x="SPP1 expression group",y="Signature score (z)")+
  theme_bw(base_size=12)+theme(legend.position="none")

ggsave("D:/膀胱癌空转/SPP1_multisig_facet.png",p_facet,width=10,height=8,dpi=300)
tiff("D:/膀胱癌空转/SPP1_multisig_facet.tiff",width=10,height=8,units="in",res=300)
print(p_facet); dev.off()
library(survival); library(survminer)
dat$Immune_grp <- factor(ifelse(dat$ImmuneScore>median(dat$ImmuneScore),
                                "Immune-High","Immune-Low"),
                         levels=c("Immune-High","Immune-Low"))
fit <- survfit(Surv(OS.time,OS)~Immune_grp,data=dat)
p_km <- ggsurvplot(fit,data=dat,pval=TRUE,risk.table=TRUE,
                   risk.table.y.text=FALSE,tables.y.text=FALSE,
                   palette=c("#2E86AB","#A23B72"),xlab="Overall survival (days)")
tiff("D:/膀胱癌空转/KM_ImmuneScore.tiff",width=8,height=9,units="in",res=300)
print(p_km); dev.off()
cor.test(dat$SPP1, dat$ImmuneScore, method="pearson")
cor.test(dat$SPP1, dat$StromaScore, method="pearson")
# 若 dat 无 SPP1 连续值：
# dat$SPP1 <- as.numeric(expr["SPP1", dat$sample])
library(ggplot2)
library(ggpubr)
library(tidyr)

# 1. 确保 SPP1 是连续表达值（若 dat 里只有分组则补回）
if (!"SPP1" %in% colnames(dat) || is.factor(dat$SPP1)) {
  dat$SPP1 <- as.numeric(expr["SPP1", dat$sample])
}
dat$SPP1_z <- as.numeric(scale(dat$SPP1))

# 2. 转长格式
dat_cor <- dat[, c("SPP1_z", "ImmuneScore", "StromaScore")] %>%
  pivot_longer(c(ImmuneScore, StromaScore), names_to = "Score", values_to = "Val")

# 3. 画图
p_cor <- ggplot(dat_cor, aes(x = SPP1_z, y = Val, color = Score)) +
  geom_point(alpha = 0.45, size = 1.1) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.15) +
  stat_cor(method = "pearson", label.x = -2.6, label.y = NULL, size = 3.2) +
  facet_wrap(~Score, scales = "free_y") +
  scale_color_manual(values = c(ImmuneScore = "#2E86AB", StromaScore = "#A23B72")) +
  labs(x = "SPP1 expression (z-score)", y = "ESTIMATE score") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none",
        strip.background = element_rect(fill = "grey90"),
        panel.grid.minor = element_blank())

# 4. 保存
ggsave("D:/膀胱癌空转/SPP1_Immune_Stroma_cor.png", p_cor, width = 9, height = 4.5, dpi = 300)
tiff("D:/膀胱癌空转/SPP1_Immune_Stroma_cor.tiff", width = 9, height = 4.5, units = "in", res = 300)
print(p_cor)
dev.off()
library(ggplot2); library(cowplot); library(ggpubr)

# A 四维箱线：统一 y 轴标签、去掉冗余图例、显著性标 ****
p_box <- p_box +
  labs(x = "SPP1 expression group", y = "Signature / ESTIMATE score") +
  theme_bw(base_size = 11) +
  theme(strip.background = element_rect(fill = "grey92"),
        legend.position = "none",
        panel.grid.minor = element_blank())

# B 散点：r 小写、P 大写科学计数、纵轴加 z、标签不挡点
p_cor <- p_cor +
  labs(x = "SPP1 expression (z-score)", y = "ESTIMATE score (z)") +
  stat_cor(method = "pearson", label.x = -2.8, label.y = c(1.25, 1.25),
           size = 3.4, digits = 2, p.accuracy = 0.001) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none", strip.background = element_rect(fill = "grey92"))

# C KM：坐标、P 值、risk table 紧凑
p_km <- p_km +
  labs(x = "Time (months)", y = "Overall survival probability") +
  theme_bw(base_size = 11) +
  theme(legend.position = c(0.85, 0.85), legend.background = element_rect(fill = "white"))
library(survminer); library(cowplot); library(ggplot2)

# 假设你原来这么生成：g <- ggsurvplot(fit, data=dat, risk.table=TRUE, pval=TRUE)
# 拆出主图与风险表
p_km_main <- g$plot +
  labs(x = "Time (months)", y = "Overall survival probability") +
  theme_bw(base_size = 11) +
  theme(legend.position = c(0.85, 0.85),
        legend.background = element_rect(fill = "white", colour = NA))

p_km_risk <- g$table +
  theme_bw(base_size = 9) +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

# 拼 KM 主图+风险表
p_km <- plot_grid(p_km_main, p_km_risk, ncol = 1,
                  rel_heights = c(3, 1), align = "v")
class(g); str(g)
ls()   # 看 p_km、fit、g 现在各是什么
library(survival); library(survminer); library(cowplot); library(ggplot2)

# 确认分组变量名，按你数据实际改：SPP1_grp / uni_spp1 / spp1 等
grp_var <- "SPP1_grp"   # 若没有就改成 ls() 里实际分组列，如 "uni_spp1"
fit <- survfit(Surv(OS.time, OS) ~ get(grp_var), data = dat)

gkm <- ggsurvplot(fit, data = dat,
                  pval = TRUE, pval.method = TRUE,
                  risk.table = TRUE, risk.table.height = 0.25,
                  risk.table.y.text = FALSE,
                  palette = c("#2E86AB", "#A23B72"),
                  xlab = "Time (months)", ylab = "Overall survival probability",
                  ggtheme = theme_bw(base_size = 11))
stopifnot(inherits(gkm, "ggsurv"))

p_km_main <- gkm$plot +
  theme(legend.position = c(0.86, 0.86),
        legend.background = element_rect(fill = "white", colour = NA))
p_km_risk <- gkm$table +
  theme(axis.title = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), panel.grid = element_blank())
p_km <- plot_grid(p_km_main, p_km_risk, ncol = 1, rel_heights = c(3, 1), align = "v")
p_km_main <- gkm$plot +
  theme(legend.position.inside = c(0.86, 0.86),
        legend.background = element_rect(fill = "white", colour = NA))
p_km <- plot_grid(p_km_main, p_km_risk, ncol = 1,
                  rel_heights = c(3, 1), align = "v")

top_row <- plot_grid(p_box, p_cor, ncol = 2, rel_widths = c(1, 1.15),
                     labels = c("A", "B"), label_size = 14, label_fontface = "bold")
fig1 <- plot_grid(top_row, p_km, nrow = 2, rel_heights = c(1.25, 1),
                  labels = c("", "C"), label_size = 14, label_fontface = "bold")
fig1
ggsave("D:/膀胱癌空转/Figure1_SPP1_ME_OS.png", fig1,
       width = 12, height = 9, dpi = 300, bg = "white")
tiff("D:/膀胱癌空转/Figure1_SPP1_ME_OS.tiff", width = 12, height = 9,
     units = "in", res = 300, compression = "lzw")
print(fig1); dev.off()
library(ggplot2)
library(ggpubr)
library(cowplot)

# ---------- 数据准备 ----------
# dat 需含列：SPP1_grp (SPP1-High/SPP1-Low), FibroSig, ImmuneScore, M2Sig, StromaScore
dat$SPP1_grp <- factor(dat$SPP1_grp, levels = c("SPP1-High", "SPP1-Low"))

# 转长表
dat_long <- tidyr::pivot_longer(
  dat,
  cols = c(FibroSig, ImmuneScore, M2Sig, StromaScore),
  names_to = "score_set",
  values_to = "score_z"
)
dat_long$score_set <- factor(
  dat_long$score_set,
  levels = c("FibroSig", "ImmuneScore", "M2Sig", "StromaScore"),
  labels = c("Fibroblast signature", "Immune score",
             "M2 macrophage signature", "Stroma score")
)

# ---------- 显著性检验（每组内 Wilcoxon） ----------
stat_test <- compare_means(
  score_z ~ SPP1_grp, data = dat_long, group.by = "score_set",
  method = "wilcox.test", p.adjust.method = "none"
)
stat_test$p_label <- ifelse(stat_test$p < 0.0001, "****",
                            ifelse(stat_test$p < 0.001, "***",
                                   ifelse(stat_test$p < 0.01, "**",
                                          ifelse(stat_test$p < 0.05, "*", "ns"))))

# ---------- A 四分面 ----------
p_box <- ggplot(dat_long, aes(x = SPP1_grp, y = score_z, color = SPP1_grp)) +
  geom_jitter(width = 0.18, height = 0, alpha = 0.45, size = 1.1) +
  geom_boxplot(outlier.shape = NA, fill = NA, linewidth = 0.7, width = 0.55) +
  stat_pvalue_manual(
    stat_test, label = "p_label", tip.length = 0.01,
    y.position = function(y) y + 0.35, size = 4.5, inherit.aes = FALSE
  ) +
  facet_wrap(~ score_set, nrow = 2, scales = "free_y",
             strip.background = element_rect(fill = "grey92", colour = NA),
             strip.text = element_text(face = "bold", size = 11)) +
  scale_color_manual(values = c("SPP1-High" = "#2E86AB", "SPP1-Low" = "#A23B72"),
                     guide = guide_legend(title = "SPP1 group")) +
  labs(x = "SPP1 expression group", y = "Signature score (z)") +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 10),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 0, hjust = 0.5)
  )

p_box
library(ggplot2)
library(ggpubr)
library(tidyr)
library(dplyr)

# 数据
dat$SPP1_grp <- factor(dat$SPP1_grp, levels = c("SPP1-High", "SPP1-Low"))
dat_long <- pivot_longer(
  dat, cols = c(FibroSig, ImmuneScore, M2Sig, StromaScore),
  names_to = "score_set", values_to = "score_z"
)
dat_long$score_set <- factor(
  dat_long$score_set,
  levels = c("FibroSig", "ImmuneScore", "M2Sig", "StromaScore"),
  labels = c("Fibroblast signature", "Immune score",
             "M2 macrophage signature", "Stroma score")
)

# 检验
stat_test <- compare_means(
  score_z ~ SPP1_grp, data = dat_long, group.by = "score_set",
  method = "wilcox.test", p.adjust.method = "none"
)
stat_test$p_label <- ifelse(stat_test$p < 0.0001, "****",
                            ifelse(stat_test$p < 0.001, "***",
                                   ifelse(stat_test$p < 0.01, "**",
                                          ifelse(stat_test$p < 0.05, "*", "ns"))))

# 每个分面算 y.position：先 group_by 求 max 和 range，再 merge
y_pos <- dat_long %>%
  group_by(score_set) %>%
  summarise(
    ymax = max(score_z, na.rm = TRUE),
    ymin = min(score_z, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(y.position = ymax + 0.08 * (ymax - ymin))

stat_test <- left_join(stat_test, y_pos %>% select(score_set, y.position),
                       by = "score_set")

# A 四分面
p_box <- ggplot(dat_long, aes(x = SPP1_grp, y = score_z, color = SPP1_grp)) +
  geom_jitter(width = 0.18, height = 0, alpha = 0.45, size = 1.1) +
  geom_boxplot(outlier.shape = NA, fill = NA, linewidth = 0.7, width = 0.55) +
  stat_pvalue_manual(
    stat_test, label = "p_label", y.position = "y.position",
    tip.length = 0.01, size = 4.5, inherit.aes = FALSE
  ) +
  facet_wrap(~ score_set, nrow = 2, scales = "free_y",
             strip.background = element_rect(fill = "grey92", colour = NA),
             strip.text = element_text(face = "bold", size = 11)) +
  scale_color_manual(
    values = c("SPP1-High" = "#2E86AB", "SPP1-Low" = "#A23B72"),
    guide = guide_legend(title = "SPP1 group")
  ) +
  labs(x = "SPP1 expression group", y = "Signature score (z)") +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 0, hjust = 0.5)
  )

p_box
y_pos <- dat_long %>%
  group_by(score_set) %>%
  summarise(ymax = max(score_z, na.rm = TRUE),
            ymin = min(score_z, na.rm = TRUE), .groups = "drop") %>%
  mutate(y.position = ymax + 0.08 * (ymax - ymin))

stat_test <- left_join(stat_test,
                       y_pos %>% select(score_set, y.position),
                       by = "score_set") %>%
  mutate(p_label = ifelse(p < 0.0001, "****",
                          ifelse(p < 0.001, "***",
                                 ifelse(p < 0.01, "**",
                                        ifelse(p < 0.05, "*", "ns")))))

yp <- stat_test$y.position

p_box <- ggplot(dat_long, aes(x = SPP1_grp, y = score_z, color = SPP1_grp)) +
  geom_jitter(width = 0.18, height = 0, alpha = 0.45, size = 1.1) +
  geom_boxplot(outlier.shape = NA, fill = NA, linewidth = 0.7, width = 0.55) +
  stat_pvalue_manual(
    stat_test,
    label = "p_label",
    y.position = yp,
    tip.length = 0.01,
    size = 4.5,
    inherit.aes = FALSE
  ) +
  facet_wrap(~ score_set, nrow = 2, scales = "free_y") +
  scale_color_manual(
    values = c("SPP1-High" = "#2E86AB", "SPP1-Low" = "#A23B72"),
    guide = guide_legend(title = "SPP1 group")
  ) +
  labs(x = "SPP1 expression group", y = "Signature score (z)") +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(hjust = 0.5),
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text = element_text(face = "bold", size = 11)
  )
p_box
ggsave("SPP1_four_facets_A.pdf", p_box, width = 8, height = 7, units = "in", dpi = 300)
ggsave("SPP1_four_facets_A.png", p_box, width = 8, height = 7, units = "in", dpi = 300)
cor_stat$p_label <- sprintf("R = %.2f, p %s", cor_stat$R,
                            ifelse(cor_stat$p < 2.2e-16, "< 2.2e-16",
                                   ifelse(cor_stat$p < 0.001, "< 0.001",
                                          ifelse(cor_stat$p < 0.01, "< 0.01",
                                                 ifelse(cor_stat$p < 0.05, "< 0.05", sprintf("= %.3f", cor_stat$p))))))

p_B <- ggplot(dat_cor, aes(x = SPP1_z, y = score_z, color = score_set)) +
  geom_point(alpha = 0.45, size = 1.1) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.8, alpha = 0.25) +
  geom_text(data = cor_stat, aes(x = -2.8, y = 1.25, label = p_label),
            inherit.aes = FALSE, hjust = 0, size = 3.5, fontface = "italic") +
  facet_wrap(~ score_set, nrow = 1, scales = "free_y") +
  scale_color_manual(values = c("ImmuneScore" = "#2E86AB", "StromaScore" = "#A23B72"),
                     guide = "none") +
  labs(x = "SPP1 expression (z-score)", y = "ESTIMATE score") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text = element_text(face = "bold", size = 11))
p_B

ggsave("SPP1_Immune_Stroma_cor_final.pdf", p_B, width = 8, height = 4, units = "in", dpi = 300)
ggsave("SPP1_Immune_Stroma_cor_final.png", p_B, width = 8, height = 4, units = "in", dpi = 300)
ls()[grep("cor|stat|immune|stroma", ls(), ignore.case = TRUE)]
names(dat_cor)
p_cor$layers
library(ggplot2)

# 1) 只保留点 + lm 回归两层，删掉原两个 stat_cor 文本层
p_B <- p_cor
p_B$layers <- p_B$layers[1:2]

# 2) 规范标注（大写 P、科学计数、斜体、跟随面板色）
label_df <- data.frame(
  Score = c("ImmuneScore", "StromaScore"),
  x = c(-2.85, -2.85), y = c(1.25, 1.25),
  lab = c("R = 0.43, P < 2.2 × 10^-16",
          "R = 0.41, P < 2.2 × 10^-16"),
  col = c("#2E86AB", "#A23B72")
)

p_B <- p_B +
  geom_text(data = label_df,
            aes(x = x, y = y, label = lab, color = col),
            inherit.aes = FALSE, hjust = 0, size = 3.5,
            fontface = "italic") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "none"
  )

p_B

ggsave("SPP1_Immune_Stroma_cor_final.pdf", p_B,
       width = 8, height = 4, units = "in", dpi = 300)
ggsave("SPP1_Immune_Stroma_cor_final.tiff", p_B,
       width = 8, height = 4, units = "in", dpi = 300,
       compression = "lzw")
label_df <- data.frame(
  Score = c("ImmuneScore", "StromaScore"),
  x = c(-2.85, -2.85), y = c(1.25, 1.25),
  lab = c("R = 0.43, P < 2.2e-16",
          "R = 0.41, P < 2.2e-16")
)

p_B <- p_cor
p_B$layers <- p_B$layers[1:2]

p_B <- p_B +
  geom_text(data = label_df,
            aes(x = x, y = y, label = lab),
            inherit.aes = FALSE, hjust = 0, size = 3.5,
            fontface = "italic", colour = "black") +
  labs(x = "SPP1 expression (z-score)", y = "ESTIMATE score") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "none"
  )
p_B

ggsave("SPP1_Immune_Stroma_cor_final.pdf", p_B, width = 8, height = 4, units = "in", dpi = 300)
ggsave("SPP1_Immune_Stroma_cor_final.tiff", p_B, width = 8, height = 4, units = "in", dpi = 300, compression = "lzw")
library(survminer); library(ggplot2)

p_C <- ggsurvplot(
  fit, data = dat,
  palette = c("#2E86AB", "#A23B72"),
  legend.title = "", legend.labs = c("SPP1 High", "SPP1 Low"),
  pval = FALSE,
  risk.table = TRUE, risk.table.y.text = TRUE,
  risk.table.y.text.col = TRUE, tables.height = 0.28,
  xlab = "Overall survival (days)", ylab = "Survival probability",
  ggtheme = theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank())
)

# 大写斜体 P，位置左下
p_C$plot <- p_C$plot +
  annotate("text", x = 0, y = 0.15,
           label = "italic(P) == 0.45", parse = TRUE,
           hjust = 0, size = 3.5, colour = "black")

# risk table 去掉重复 x 轴标题
p_C$table <- p_C$table + labs(x = NULL)

print(p_C)
ggsave("KM_SPP1_OS_final.pdf", print(p_C), width = 4.2, height = 4.8, units = "in", dpi = 300)
ggsave("KM_SPP1_OS_final.tiff", print(p_C), width = 4.2, height = 4.8, units = "in", dpi = 300, compression = "lzw")
# p_C 就是你刚改好、R 窗口里看着对的那个对象
library(patchwork)

final_C <- wrap_plots(p_C$plot, p_C$table, ncol = 1, heights = c(3, 1))

ggsave("KM_SPP1_OS_final.pdf", final_C,
       width = 4.2, height = 4.8, units = "in", device = cairo_pdf)

ragg::agg_tiff("KM_SPP1_OS_final.tiff",
               width = 4.2 * 300, height = 4.8 * 300, res = 300, compression = "lzw")
print(final_C)
dev.off()

file.info(c("KM_SPP1_OS_final.pdf","KM_SPP1_OS_final.tiff"))$size
library(patchwork)
final_C <- wrap_plots(
  p_C$plot + theme(panel.grid.minor = element_blank()),
  p_C$table + theme(text = element_text(size = 10)) + labs(x = NULL),
  ncol = 1, heights = c(3, 1)
)
ggsave("KM_SPP1_OS_final.pdf", final_C, width=4.2, height=4.8,
       units="in", device=cairo_pdf)
ragg::agg_tiff("KM_SPP1_OS_final.tiff", width=1260, height=1440,
               res=300, compression="lzw")
print(final_C); dev.off()
file.info(c("KM_SPP1_OS_final.pdf","KM_SPP1_OS_final.tiff"))$size
library(patchwork)
final_C <- wrap_plots(
  p_C$plot + theme(panel.grid.minor = element_blank()),
  p_C$table + theme(text = element_text(size = 10)) + labs(x = NULL),
  ncol = 1, heights = c(3, 1)
)
ggsave("KM_SPP1_OS_final.pdf", final_C, width=4.2, height=4.8,
       units="in", device=cairo_pdf)
ragg::agg_tiff("KM_SPP1_OS_final.tiff", width=1260, height=1440,
               res=300, compression="lzw")
print(final_C); dev.off()
# 1. 列出当前环境里所有可能是图的对象
objs <- ls(envir = .GlobalEnv)
cand <- objs[grep("spp|km|cor|facet|immune|stroma|os|plot|p_|fig|A$|B$|C$",
                  objs, ignore.case = TRUE)]
cand

# 2. 逐个看类型
for (nm in cand) {
  o <- get(nm, envir = .GlobalEnv)
  cat(nm, "->", class(o)[1], "\n")
}

# 3. ggsurvplot 拆出来的 C 通常是 list(plot, table)
if (exists("p_C")) str(p_C, max.level = 1)
if (exists("km_C")) str(km_C, max.level = 1)
ls(.GlobalEnv)[grep("spp|facet|cor|immune|stroma|p_A|p_B", ls(.GlobalEnv), ignore.case=TRUE)]
library(ggplot2)
library(patchwork)
library(survminer)
library(grid)
library(gridExtra)
library(ragg)
# ---------- 0. 跑前确认（你截图已过，再兜底一次） ----------
stopifnot(exists("p_facet"), exists("p_cor"), exists("p_C"))
stopifnot(!is.null(p_C$plot), !is.null(p_C$table))
# ---------- 1. A / B：内存最终 ggplot，只加 tag ----------
A <- p_facet + labs(tag = "A")
B <- p_cor   + labs(tag = "B")   # 若 B 仍双标注，回 p_cor 删旧 stat_cor 层

# ---------- 2. C：ggsurvplot list -> 两个 ggplotGrob -> 竖排 grob ----------
C_main <- ggplotGrob(p_C$plot + theme(panel.grid.minor = element_blank()))
C_tab  <- ggplotGrob(p_C$table + theme(text = element_text(size = 10)) + labs(x = NULL))
C_body <- arrangeGrob(C_main, C_tab, ncol = 1, heights = c(3, 1))
C_tag  <- arrangeGrob(
  textGrob("C", x = 0.02, y = 0.98, just = c("left", "top"),
           gp = gpar(fontsize = 14, fontface = "bold")),
  C_body, layout_matrix = rbind(c(1), c(2)), heights = c(0.06, 1)
)
# ---------- 3. AB 先合成一个 ggplot 再转 grob，避免混拼报错 ----------
AB_g <- ggplotGrob(A | B)
# ---------- 4. 总拼：左 AB 占 2，右 C 占 1 ----------
fig <- arrangeGrob(AB_g, C_tag, ncol = 2, widths = c(2, 1))
# ---------- 5. 预览（KM 曲线必须在） ----------
grid.newpage(); grid.draw(fig)
# ---------- 6. 导出 ----------
ggsave("SPP1_Figure_ABC.pdf", fig, width = 11, height = 5,
       units = "in", device = cairo_pdf)
ragg::agg_tiff("SPP1_Figure_ABC.tiff", width = 3300, height = 1500,
               res = 300, compression = "lzw")
file.info(c("SPP1_Figure_ABC.pdf", "SPP1_Figure_ABC.tiff"))$size
library(ggplot2); library(patchwork); library(survminer); library(ragg)

# A：修横轴粘连，保留四分面
A <- p_facet +
  scale_x_discrete(labels = c("SPP1 High", "SPP1 Low")) +
  labs(tag = "A") +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 9))

# B：清掉旧 stat_cor/文本层，只留一组标注
B <- p_cor
old_txt <- which(sapply(B$layers, function(l)
  any(c("GeomText","GeomLabel","StatCor") %in% c(class(l$geom), class(l$stat)))))
if (length(old_txt)) B$layers <- B$layers[-old_txt]
B <- B +
  stat_cor(method = "pearson", digits = 2, p.accuracy = 0.001,
           label.x.npc = 0.04, label.y.npc = 0.96, size = 3.5) +
  labs(tag = "B")

# C：ggsurvplot 拆成两个 ggplot，手动打 C 标签，图例收进主图
C_main <- p_C$plot +
  theme(legend.position = c(0.72, 0.92), legend.background = element_rect(fill = NA)) +
  labs(tag = "C")
C_tab <- p_C$table + theme(text = element_text(size = 9)) + labs(x = NULL)
C <- (C_main / C_tab) + plot_layout(heights = c(3, 1))

# 纯 patchwork 横排，A 占略宽，guides 不收集避免 C 图例飞出去
fig <- A | B | C
fig <- fig + plot_layout(widths = c(1.25, 1, 1.05))

print(fig)  # 必须看见 A 四箱线 + B 单标注 + C 左上 C 字

ggsave("SPP1_Figure_ABC.pdf", fig, width = 12, height = 5.2,
       units = "in", device = cairo_pdf)
ragg::agg_tiff("SPP1_Figure_ABC.tiff", width = 3600, height = 1560,
               res = 300, compression = "lzw")
file.info(c("SPP1_Figure_ABC.pdf","SPP1_Figure_ABC.tiff"))$size
library(ggplot2); library(patchwork); library(survminer); library(ragg)

A <- p_facet +
  scale_x_discrete(labels = c("SPP1 High", "SPP1 Low")) +
  labs(tag = "A", x = NULL) +
  theme(axis.text.x = element_text(size = 8.5, angle = 0, hjust = 0.5),
        strip.text = element_text(size = 9))

B <- p_cor
old_txt <- which(sapply(B$layers, function(l)
  any(c("GeomText","GeomLabel","StatCor") %in% c(class(l$geom), class(l$stat)))))
if (length(old_txt)) B$layers <- B$layers[-old_txt]
B <- B +
  stat_cor(method = "pearson", digits = 2, p.accuracy = 0.001,
           label.x.npc = 0.05, label.y.npc = 0.95, size = 3.4) +
  labs(tag = "B") +
  theme(axis.title.x = element_text(size = 10))

C_main <- p_C$plot +
  theme(legend.position = c(0.74, 0.93),
        legend.background = element_rect(fill = NA),
        legend.text = element_text(size = 8)) +
  labs(tag = "C")
C_tab <- p_C$table +
  theme(text = element_text(size = 8.5), plot.margin = margin(2,2,2,2)) +
  labs(x = NULL)
C <- (C_main / C_tab) + plot_layout(heights = c(3, 1))

fig <- A | B | C + plot_layout(widths = c(1.25, 1, 1.05))
print(fig)

ggsave("SPP1_Figure_ABC.pdf", fig, width = 11.5, height = 4.8,
       units = "in", device = cairo_pdf)
ragg::agg_tiff("SPP1_Figure_ABC.tiff", width = 3450, height = 1440,
               res = 300, compression = "lzw")
file.info(c("SPP1_Figure_ABC.pdf","SPP1_Figure_ABC.tiff"))$size
library(ggplot2); library(patchwork); library(survminer); library(ragg)

A <- p_facet +
  scale_x_discrete(labels = c("High", "Low")) +
  labs(tag = "A", x = "SPP1 expression group") +
  theme(axis.text.x = element_text(size = 8.5, angle = 30, hjust = 1),
        axis.title.x = element_text(size = 10, vjust = -0.5),
        strip.text = element_text(size = 9))

B <- p_cor
old_txt <- which(sapply(B$layers, function(l)
  any(c("GeomText","GeomLabel","StatCor") %in% c(class(l$geom), class(l$stat)))))
if (length(old_txt)) B$layers <- B$layers[-old_txt]
B <- B +
  stat_cor(method = "pearson", digits = 2, p.accuracy = 0.001,
           label.x.npc = 0.04, label.y.npc = 0.97, size = 3.2,
           label.fn = function(x,y,r,p,label) {
             sprintf("R = %.2f, p %s 0.001", r, ifelse(p < 0.001, "<", "<"))
           }) +
  labs(tag = "B") +
  theme(axis.title.x = element_text(size = 10))

C_main <- p_C$plot +
  theme(legend.position = c(0.76, 0.93),
        legend.background = element_rect(fill = NA),
        legend.text = element_text(size = 8)) +
  labs(tag = "C")
C_tab <- p_C$table +
  theme(text = element_text(size = 8.5),
        plot.margin = margin(2, 4, 2, 6)) +
  labs(x = NULL)
C <- (C_main / C_tab) + plot_layout(heights = c(3, 1))

fig <- A | B | C + plot_layout(widths = c(1.25, 1, 1.05))
print(fig)   # A四箱线+B单标注+C带表，缺一不导

ggsave("SPP1_Figure_ABC.pdf", fig, width = 11, height = 4.6,
       units = "in", device = cairo_pdf)
ragg::agg_tiff("SPP1_Figure_ABC.tiff", width = 3300, height = 1380,
               res = 300, compression = "lzw")
file.info(c("SPP1_Figure_ABC.pdf","SPP1_Figure_ABC.tiff"))$size
library(ggplot2); library(patchwork); library(survminer); library(ragg)

A <- p_facet +
  scale_x_discrete(labels = c("SPP1 High", "SPP1 Low")) +
  labs(tag = "A", x = "SPP1 expression group") +
  theme(axis.text.x = element_text(size = 8, angle = 0, hjust = 0.5),
        axis.title.x = element_text(size = 10),
        strip.text = element_text(size = 9))

B <- p_cor
B$layers <- B$layers[!sapply(B$layers, function(l)
  any(c("GeomText","GeomLabel","StatCor") %in% c(class(l$geom), class(l$stat))))]
B <- B +
  stat_cor(method = "pearson", digits = 2, p.accuracy = 0.001,
           label.x.npc = 0.04, label.y.npc = 0.98, size = 3.2) +
  labs(tag = "B") + theme(axis.title.x = element_text(size = 10))

C_main <- p_C$plot +
  theme(legend.position = c(0.76, 0.93),
        legend.background = element_rect(fill = NA),
        legend.text = element_text(size = 8)) + labs(tag = "C")
C_tab <- p_C$table +
  theme(text = element_text(size = 8.5), plot.margin = margin(2, 6, 2, 8)) +
  labs(x = NULL)
C <- (C_main / C_tab) + plot_layout(heights = c(3, 1))

fig <- A | B | C + plot_layout(widths = c(1.3, 1, 1.05))
print(fig)

ggsave("SPP1_Figure_ABC.pdf", fig, width = 11, height = 4.6,
       units = "in", device = cairo_pdf)
ragg::agg_tiff("SPP1_Figure_ABC.tiff", width = 3300, height = 1380,
               res = 300, compression = "lzw")
file.info(c("SPP1_Figure_ABC.pdf","SPP1_Figure_ABC.tiff"))$size
library(ggplot2); library(patchwork); library(survminer); library(ragg)

A <- p_facet +
  scale_x_discrete(labels = c("SPP1 High", "SPP1 Low")) +
  labs(tag = "A", x = "SPP1 expression group") +
  theme(axis.text.x = element_text(size = 7.5, angle = 0, hjust = 0.5),
        axis.title.x = element_text(size = 10, vjust = -0.3),
        strip.text = element_text(size = 9),
        panel.spacing = unit(0.6, "lines"))

B <- p_cor
B$layers <- B$layers[!sapply(B$layers, function(l)
  any(c("GeomText","GeomLabel","StatCor") %in% c(class(l$geom), class(l$stat))))]
B <- B +
  stat_cor(method = "pearson", digits = 2, p.accuracy = 0.001,
           label.x.npc = 0.02, label.y.npc = 0.99, size = 3.0) +
  labs(tag = "B") +
  theme(axis.title.x = element_text(size = 10),
        axis.title.y = element_text(margin = margin(r = 6)))

C_main <- p_C$plot +
  theme(legend.position = c(0.78, 0.94),
        legend.background = element_rect(fill = NA),
        legend.text = element_text(size = 8)) + labs(tag = "C")
C_tab <- p_C$table +
  theme(text = element_text(size = 8.5), plot.margin = margin(2, 8, 2, 10)) +
  labs(x = NULL)
C <- (C_main / C_tab) + plot_layout(heights = c(3, 1))

fig <- A | B | C + plot_layout(widths = c(1.35, 1, 1.05))
print(fig)

ggsave("SPP1_Figure_ABC.pdf", fig, width = 11, height = 4.4,
       units = "in", device = cairo_pdf)
ragg::agg_tiff("SPP1_Figure_ABC.tiff", width = 3300, height = 1320,
               res = 300, compression = "lzw")
file.info(c("SPP1_Figure_ABC.pdf","SPP1_Figure_ABC.tiff"))$size
library(ggplot2); library(patchwork); library(survminer); library(ragg)

A <- p_facet +
  scale_x_discrete(labels = c("SPP1 High", "SPP1 Low")) +
  labs(tag = "A", x = "SPP1 expression group") +
  theme(axis.text.x = element_text(size = 7.5, angle = 0, hjust = 0.5),
        axis.title.x = element_text(size = 10, vjust = -0.3),
        strip.text = element_text(size = 9),
        panel.spacing = unit(0.6, "lines"))

B <- p_cor
B$layers <- B$layers[!sapply(B$layers, function(l)
  any(c("GeomText","GeomLabel","StatCor") %in% c(class(l$geom), class(l$stat))))]
B <- B +
  stat_cor(method = "pearson", digits = 2, p.accuracy = 0.001,
           label.x.npc = 0.02, label.y.npc = 0.99, size = 3.0,
           geom = "label", label.size = 0, fill = alpha("white", 0.7)) +
  labs(tag = "B") +
  theme(axis.title.x = element_text(size = 10),
        axis.title.y = element_text(margin = margin(r = 6)))

C_main <- p_C$plot +
  theme(legend.position = c(0.78, 0.94),
        legend.background = element_rect(fill = NA),
        legend.text = element_text(size = 8)) + labs(tag = "C")
C_tab <- p_C$table +
  theme(text = element_text(size = 8.5), plot.margin = margin(2, 8, 2, 10)) +
  labs(x = NULL)
C <- (C_main / C_tab) + plot_layout(heights = c(3, 1))

fig <- A | B | C + plot_layout(widths = c(1.4, 1, 1.05))
print(fig)

ggsave("SPP1_Figure_ABC.pdf", fig, width = 11, height = 4.3,
       units = "in", device = cairo_pdf)
ragg::agg_tiff("SPP1_Figure_ABC.tiff", width = 3300, height = 1290,
               res = 300, compression = "lzw")
file.info(c("SPP1_Figure_ABC.pdf","SPP1_Figure_ABC.tiff"))$size