library(dplyr); library(ggplot2); library(ggpubr)

df_plot <- df_all %>% filter(!is.na(dist_epi), !is.na(SPP1), dist_epi <= 200) %>%
  mutate(near_flag = ifelse(dist_epi <= 20, "Near (0-20 px)", "Distal (20-200 px)"))

pB4 <- ggplot(df_plot, aes(x = near_flag, y = SPP1)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.85, width = 0.55, fill = "#fb8072") +
  geom_jitter(width = 0.12, size = 0.6, alpha = 0.25) +
  labs(x = "Distance to epithelial boundary", y = "SPP1 (log1p)") +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 0, size = 11))

pC2 <- ggplot(df_all %>% filter(!is.na(dist_epi), dist_epi <= 200),
              aes(x = cut(dist_epi, breaks = c(0,20,200), include.lowest = TRUE), y = SPP1)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.85) +
  facet_wrap(~sample) +
  labs(x = "Dist to epi boundary (px, 0-200)", y = "SPP1 (log1p)") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

cd_col <- grep("cd68|myeloid", names(df_all), ignore.case = TRUE, value = TRUE)[1]
cor_test <- cor.test(df_all$stroma_score, df_all$SPP1, method = "spearman")
r_txt <- sprintf("Spearman r = %.2f\np = %.2g", cor_test$estimate, cor_test$p.value)

pD2 <- ggplot(df_all %>% filter(SPP1 > 0),
              aes(x = stroma_score, y = SPP1, color = .data[[cd_col]])) +
  geom_point(alpha = 0.35, size = 1) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey30", linewidth = 0.8) +
  scale_color_gradient(low = "grey90", high = "firebrick3", name = "CD68/Myeloid") +
  annotate("text", x = Inf, y = Inf, label = r_txt, hjust = 1.05, vjust = 1.2, size = 3.5) +
  labs(x = "Stromal score (COL1A1+VIM)", y = "SPP1 (log1p)") +
  theme_classic(base_size = 13)

ggsave(file.path(out_dir,"PanelB.png"), pB4, width=6, height=4.5, dpi=300, bg="white")
ggsave(file.path(out_dir,"PanelC.png"), pC2, width=10, height=5, dpi=300, bg="white")
ggsave(file.path(out_dir,"PanelD.png"), pD2, width=6, height=5, dpi=300, bg="white")

fig17_final <- (pB4 / pC2 / pD2) + plot_layout(heights = c(1.2, 1.4, 1.4))
ggsave(file.path(out_dir,"Fig17_BCD_final.png"), fig17_final, width=10, height=12, dpi=300, bg="white")
out_dir <- "D:/faers_pilot/Fig17"
colnames(df_all) 
grep("strom", colnames(df_all), ignore.case = TRUE, value = TRUE)
library(dplyr)
library(ggplot2)

out_dir <- "D:/faers_pilot/Fig17"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## ---------- 数据准备 ----------
df_plot <- df_all %>%
  filter(!is.na(dist_epi), !is.na(SPP1), dist_epi <= 200) %>%
  mutate(near_flag = ifelse(dist_epi <= 20, "Near (0-20 px)", "Distal (20-200 px)"))

# Wilcoxon 手动算 p
wil_p <- wilcox.test(SPP1 ~ near_flag, data = df_plot)$p.value
p_lab <- ifelse(wil_p < 0.001, "p < 0.001", sprintf("p = %.3g", wil_p))

y_max <- max(df_plot$SPP1, na.rm = TRUE)
y_line <- y_max * 0.92
y_text <- y_max * 0.95

## ---------- Panel B ----------
pB4 <- ggplot(df_plot, aes(x = near_flag, y = SPP1, fill = near_flag)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.85, width = 0.55, show.legend = FALSE) +
  geom_jitter(width = 0.12, size = 0.6, alpha = 0.25) +
  scale_fill_manual(values = c("Distal (20-200 px)" = "grey80",
                               "Near (0-20 px)" = "#fb8072")) +
  annotate("segment", x = 1, xend = 2, y = y_line, yend = y_line) +
  annotate("segment", x = 1, xend = 1, y = y_line*0.98, yend = y_line) +
  annotate("segment", x = 2, xend = 2, y = y_line*0.98, yend = y_line) +
  annotate("text", x = 1.5, y = y_text, label = p_lab, size = 4) +
  labs(x = "Distance to epithelial boundary", y = "SPP1 (log1p)") +
  theme_classic(base_size = 13)

## ---------- Panel C ----------
pC2 <- ggplot(df_all %>% filter(!is.na(dist_epi), dist_epi <= 200),
              aes(x = cut(dist_epi, breaks = c(0, 20, 200), include.lowest = TRUE),
                  y = SPP1)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.85) +
  facet_wrap(~ sample) +
  labs(x = "Dist to epi boundary (px, 0-200)", y = "SPP1 (log1p)") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

## ---------- Panel D ----------
cd_col <- if ("CD68_use" %in% colnames(df_all)) "CD68_use" else "CD68"
cor_test <- cor.test(df_all$stroma_score, df_all$SPP1, method = "spearman")
r_txt <- sprintf("Spearman r = %.2f\np = %.2g",
                 cor_test$estimate, cor_test$p.value)

pD2 <- ggplot(df_all %>% filter(SPP1 > 0),
              aes(x = stroma_score, y = SPP1, color = .data[[cd_col]])) +
  geom_point(alpha = 0.35, size = 1) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey30", linewidth = 0.8) +
  scale_color_gradient(low = "grey90", high = "firebrick3", name = "CD68/Myeloid") +
  annotate("text", x = Inf, y = Inf, label = r_txt,
           hjust = 1.05, vjust = 1.2, size = 3.5) +
  labs(x = "Stromal score (COL1A1+VIM)", y = "SPP1 (log1p)") +
  theme_classic(base_size = 13)

## ---------- 输出 ----------
ggsave(file.path(out_dir, "PanelB.png"), pB4, width = 6, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "PanelC.png"), pC2, width = 10, height = 5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "PanelD.png"), pD2, width = 6, height = 5, dpi = 300, bg = "white")

fig17_final <- (pB4 / pC2 / pD2) + plot_layout(heights = c(1.2, 1.4, 1.4))
ggsave(file.path(out_dir, "Fig17_BCD_final.png"),
       fig17_final, width = 10, height = 12, dpi = 300, bg = "white")

cat("Wilcoxon Near vs Distal SPP1 p =", wil_p, "\n")
print(cor_test)
library(ggplot2)
library(dplyr)
library(patchwork)
# 若没装：install.packages("magick")
library(magick)

base_dir <- "D:/faers_pilot"
out_dir  <- file.path(base_dir, "Fig17")
dir.create(out_dir, showWarnings = FALSE)

## ---------- A 列：T1/T2/T3 SPP1 空间图（从根目录读） ----------
img_T1 <- image_read(file.path(base_dir, "SPP1_T1.png"))
img_T2 <- image_read(file.path(base_dir, "SPP1_T2.png"))
img_T3 <- image_read(file.path(base_dir, "SPP1_T3.png"))

# 转成 ggplot 对象便于 patchwork 拼
pA_T1 <- ggplot() + annotation_custom(rasterGrob(image_raster(img_T1)),
                                      xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=Inf) +
  labs(title="SPP1 T1") + theme_void() + theme(plot.title=element_text(hjust=0.5))
pA_T2 <- ggplot() + annotation_custom(rasterGrob(image_raster(img_T2)),
                                      xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=Inf) +
  labs(title="SPP1 T2") + theme_void() + theme(plot.title=element_text(hjust=0.5))
pA_T3 <- ggplot() + annotation_custom(rasterGrob(image_raster(img_T3)),
                                      xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=Inf) +
  labs(title="SPP1 T3") + theme_void() + theme(plot.title=element_text(hjust=0.5))

pA_col <- pA_T1 / pA_T2 / pA_T3   # 三张竖排

## ---------- B / C / D（沿用你跑通的代码） ----------
df_plot <- df_all %>% filter(!is.na(dist_epi), !is.na(SPP1), dist_epi <= 200) %>%
  mutate(near_flag = ifelse(dist_epi <= 20, "Near (0-20 px)", "Distal (20-200 px)"))

wil_p <- wilcox.test(SPP1 ~ near_flag, data = df_plot)$p.value
y_line <- max(df_plot$SPP1, na.rm=TRUE) * 1.03
y_text <- y_line * 1.02
p_lab  <- sprintf("p = %.4g", wil_p)

pB4 <- ggplot(df_plot, aes(x=near_flag, y=SPP1, fill=near_flag)) +
  geom_boxplot(outlier.size=0.5, alpha=0.85, width=0.55, show.legend=FALSE) +
  geom_jitter(width=0.12, size=0.6, alpha=0.25, show.legend=FALSE) +
  scale_fill_manual(values=c("Distal (20-200 px)"="grey80","Near (0-20 px)"="#fb8072")) +
  annotate("segment", x=1,xend=2,y=y_line,yend=y_line) +
  annotate("segment", x=1,xend=1,y=y_line*0.98,yend=y_line) +
  annotate("segment", x=2,xend=2,y=y_line*0.98,yend=y_line) +
  annotate("text", x=1.5,y=y_text,label=p_lab,size=4) +
  labs(x="Distance to epithelial boundary", y="SPP1 (log1p)") +
  theme_classic(base_size=13) + theme(legend.position="none")

pC2 <- ggplot(df_all %>% filter(!is.na(dist_epi), dist_epi<=200),
              aes(x=cut(dist_epi,breaks=c(0,20,200),include.lowest=TRUE), y=SPP1)) +
  geom_boxplot(outlier.size=0.4, alpha=0.85) +
  facet_wrap(~sample) +
  labs(x="Dist to epi boundary (px, 0-200)", y="SPP1 (log1p)") +
  theme_classic(base_size=11) +
  theme(axis.text.x=element_text(angle=45,hjust=1))

cd_col <- if("CD68_use" %in% colnames(df_all)) "CD68_use" else "CD68"
cor_test <- cor.test(df_all$stroma_score, df_all$SPP1, method="spearman")
r_txt <- sprintf("Spearman r = %.2f\np = %.2g", cor_test$estimate, cor_test$p.value)

pD2 <- ggplot(df_all %>% filter(SPP1>0),
              aes(x=stroma_score,y=SPP1,color=.data[[cd_col]])) +
  geom_point(alpha=0.35,size=1) +
  geom_smooth(method="lm",se=TRUE,colour="grey30",linewidth=0.8) +
  scale_color_gradient(low="grey90",high="firebrick3",name="CD68/Myeloid") +
  annotate("text",x=Inf,y=Inf,label=r_txt,hjust=1.05,vjust=1.2,size=3.5) +
  labs(x="Stromal score (COL1A1+VIM)", y="SPP1 (log1p)") +
  theme_classic(base_size=13)

## ---------- 总拼图：左 A(T1/T2/T3) | 右 B/C/D ----------
fig17_final <- pA_col | (pB4 / pC2 / pD2) + plot_layout(heights=c(1.1,1.3,1.3))

ggsave(file.path(out_dir,"Fig17_ABCD_T123.png"), fig17_final,
       width=15, height=13, dpi=300, bg="white")
cat("Wilcoxon p =", wil_p, "\n"); print(cor_test)
# ========== 完整代码：Fig17 四联图（A=T1/T2/T3空间图, B=近远端, C=分面, D=相关） ==========
# 不依赖 magick / ggpubr，只需 patchwork（没装就 install.packages("patchwork")）

library(dplyr)
library(ggplot2)
library(grid)
library(png)
# 拼图用 patchwork，没装就运行：install.packages("patchwork")
library(patchwork)

# ---------- 路径 ----------
base_dir <- "D:/faers_pilot"
out_dir  <- file.path(base_dir, "Fig17")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------- A列：T1/T2/T3 SPP1 空间图（从根目录读PNG） ----------
make_img_plot <- function(path, title) {
  img <- readPNG(path)
  ggplot() +
    annotation_custom(rasterGrob(img, interpolate = TRUE),
                      xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    labs(title = title) +
    theme_void(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"))
}

pA_T1 <- make_img_plot(file.path(base_dir, "SPP1_T1.png"), "SPP1 T1")
pA_T2 <- make_img_plot(file.path(base_dir, "SPP1_T2.png"), "SPP1 T2")
pA_T3 <- make_img_plot(file.path(base_dir, "SPP1_T3.png"), "SPP1 T3")
pA_col <- pA_T1 / pA_T2 / pA_T3

# ---------- B：近远端 boxplot + 手动 Wilcoxon p ----------
df_plot <- df_all %>%
  filter(!is.na(dist_epi), !is.na(SPP1), dist_epi <= 200) %>%
  mutate(near_flag = ifelse(dist_epi <= 20, "Near (0-20 px)", "Distal (20-200 px)"))

wil_p  <- wilcox.test(SPP1 ~ near_flag, data = df_plot)$p.value
p_lab  <- if (wil_p < 0.001) "p < 0.001" else sprintf("p = %.4g", wil_p)
y_max  <- max(df_plot$SPP1, na.rm = TRUE)
y_line <- y_max * 1.03
y_text <- y_max * 1.06

pB4 <- ggplot(df_plot, aes(x = near_flag, y = SPP1, fill = near_flag)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.85, width = 0.55, show.legend = FALSE) +
  geom_jitter(width = 0.12, size = 0.6, alpha = 0.25, show.legend = FALSE) +
  scale_fill_manual(values = c("Distal (20-200 px)" = "grey80", "Near (0-20 px)" = "#fb8072")) +
  annotate("segment", x = 1, xend = 2, y = y_line, yend = y_line) +
  annotate("segment", x = 1, xend = 1, y = y_line * 0.98, yend = y_line) +
  annotate("segment", x = 2, xend = 2, y = y_line * 0.98, yend = y_line) +
  annotate("text", x = 1.5, y = y_text, label = p_lab, size = 4) +
  labs(x = "Distance to epithelial boundary", y = "SPP1 (log1p)") +
  theme_classic(base_size = 13) +
  theme(legend.position = "none")

# ---------- C：分样本近远端 ----------
pC2 <- ggplot(df_all %>% filter(!is.na(dist_epi), dist_epi <= 200),
              aes(x = cut(dist_epi, breaks = c(0, 20, 200), include.lowest = TRUE), y = SPP1)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.85) +
  facet_wrap(~ sample) +
  labs(x = "Dist to epi boundary (px, 0-200)", y = "SPP1 (log1p)") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# ---------- D：SPP1 ~ stroma_score, CD68 着色 ----------
cd_col  <- if ("CD68_use" %in% colnames(df_all)) "CD68_use" else "CD68"
cor_test <- cor.test(df_all$stroma_score, df_all$SPP1, method = "spearman")
r_txt   <- sprintf("Spearman r = %.2f\np = %.2g", cor_test$estimate, cor_test$p.value)

pD2 <- ggplot(df_all %>% filter(SPP1 > 0),
              aes(x = stroma_score, y = SPP1, color = .data[[cd_col]])) +
  geom_point(alpha = 0.35, size = 1) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey30", linewidth = 0.8) +
  scale_color_gradient(low = "grey90", high = "firebrick3", name = "CD68/Myeloid") +
  annotate("text", x = Inf, y = Inf, label = r_txt, hjust = 1.05, vjust = 1.2, size = 3.5) +
  labs(x = "Stromal score (COL1A1+VIM)", y = "SPP1 (log1p)") +
  theme_classic(base_size = 13)

# ---------- 拼图：左A(T1/T2/T3) | 右(B/C/D) ----------
fig17_final <- pA_col | (pB4 / pC2 / pD2) + plot_layout(heights = c(1.1, 1.3, 1.3))

# ---------- 输出 ----------
ggsave(file.path(out_dir, "PanelA_T123.png"), pA_col, width = 5, height = 12, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "PanelB.png"), pB4, width = 6, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "PanelC.png"), pC2, width = 10, height = 5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "PanelD.png"), pD2, width = 6, height = 5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig17_ABCD_T123.png"), fig17_final, width = 15, height = 13, dpi = 300, bg = "white")

cat("Done!\n")
cat("Wilcoxon p =", wil_p, "\n")
cat("Spearman r =", cor_test$estimate, "p =", cor_test$p.value, "\n")
# C 面板标签整理
pC2 <- ggplot(df_all %>% filter(!is.na(dist_epi), dist_epi <= 200),
              aes(x = factor(ifelse(dist_epi <= 20, "Near 0-20", "Distal 20-200"),
                             levels = c("Near 0-20","Distal 20-200")), y = SPP1)) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.85) +
  facet_wrap(~ sample) +
  labs(x = "Dist to epithelial boundary (px)", y = "SPP1 (log1p)") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# B 降噪
pB4 <- pB4 + geom_jitter(width = 0.10, size = 0.35, alpha = 0.12, show.legend = FALSE)

# D 去线性拟合歧义（保留散点+Spearman文字）
pD2 <- ggplot(df_all %>% filter(SPP1 > 0),
              aes(x = stroma_score, y = SPP1, color = .data[[cd_col]])) +
  geom_point(alpha = 0.3, size = 0.9) +
  geom_smooth(method = "loess", se = TRUE, colour = "grey30", linewidth = 0.7) +
  scale_color_gradient(low = "grey90", high = "firebrick3", name = "CD68/Myeloid") +
  annotate("text", x = Inf, y = Inf, label = r_txt, hjust = 1.05, vjust = 1.2, size = 3.5) +
  labs(x = "Stromal score (COL1A1+VIM)", y = "SPP1 (log1p)") +
  theme_classic(base_size = 13)

# 左列去外层重复标题
make_img_plot <- function(path) {
  img <- readPNG(path)
  ggplot() +
    annotation_custom(rasterGrob(img, interpolate = TRUE),
                      xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    theme_void()
}
pA_T1 <- make_img_plot(file.path(base_dir, "SPP1_T1.png"))
pA_T2 <- make_img_plot(file.path(base_dir, "SPP1_T2.png"))
pA_T3 <- make_img_plot(file.path(base_dir, "SPP1_T3.png"))
pA_col <- pA_T1 / pA_T2 / pA_T3

fig17_final <- pA_col | (pB4 / pC2 / pD2) + plot_layout(heights = c(1.1, 1.3, 1.3))
ggsave(file.path(out_dir, "Fig17_ABCD_T123.png"), fig17_final,
       width = 16, height = 13, dpi = 300, bg = "white")
# ========== Fig17 最终版：一键运行 ==========
# 依赖：dplyr, ggplot2, grid, png, patchwork
# 不依赖 magick / ggpubr

library(dplyr)
library(ggplot2)
library(grid)
library(png)
# 若没装 patchwork：install.packages("patchwork")
library(patchwork)

# ---------- 路径 ----------
base_dir <- "D:/faers_pilot"
out_dir  <- file.path(base_dir, "Fig17")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------- A列：T1/T2/T3 SPP1 空间图（不加外层标题） ----------
make_img_plot <- function(path) {
  img <- readPNG(path)
  ggplot() +
    annotation_custom(rasterGrob(img, interpolate = TRUE),
                      xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    theme_void()
}

pA_T1 <- make_img_plot(file.path(base_dir, "SPP1_T1.png"))
pA_T2 <- make_img_plot(file.path(base_dir, "SPP1_T2.png"))
pA_T3 <- make_img_plot(file.path(base_dir, "SPP1_T3.png"))
pA_col <- pA_T1 / pA_T2 / pA_T3

# ---------- B：近远端 boxplot + 手动 Wilcoxon p（降噪版） ----------
df_plot <- df_all %>%
  filter(!is.na(dist_epi), !is.na(SPP1), dist_epi <= 200) %>%
  mutate(near_flag = ifelse(dist_epi <= 20, "Near (0-20 px)", "Distal (20-200 px)"))

wil_p  <- wilcox.test(SPP1 ~ near_flag, data = df_plot)$p.value
p_lab  <- if (wil_p < 0.001) "p < 0.001" else sprintf("p = %.4g", wil_p)
y_max  <- max(df_plot$SPP1, na.rm = TRUE)
y_line <- y_max * 1.03
y_text <- y_max * 1.06

pB4 <- ggplot(df_plot, aes(x = near_flag, y = SPP1, fill = near_flag)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.9, width = 0.55, show.legend = FALSE) +
  geom_jitter(width = 0.10, size = 0.25, alpha = 0.08, show.legend = FALSE) +
  scale_fill_manual(values = c("Distal (20-200 px)" = "grey80", "Near (0-20 px)" = "#fb8072")) +
  annotate("segment", x = 1, xend = 2, y = y_line, yend = y_line) +
  annotate("segment", x = 1, xend = 1, y = y_line * 0.98, yend = y_line) +
  annotate("segment", x = 2, xend = 2, y = y_line * 0.98, yend = y_line) +
  annotate("text", x = 1.5, y = y_text, label = p_lab, size = 4) +
  labs(x = "Distance to epithelial boundary", y = "SPP1 (log1p)") +
  theme_classic(base_size = 13) +
  theme(legend.position = "none")

# ---------- C：分样本近远端（因子标签整理） ----------
pC2 <- ggplot(df_all %>% filter(!is.na(dist_epi), dist_epi <= 200),
              aes(x = factor(ifelse(dist_epi <= 20, "Near 0-20", "Distal 20-200"),
                             levels = c("Near 0-20", "Distal 20-200")),
                  y = SPP1)) +
  geom_boxplot(outlier.size = 0.3, alpha = 0.85) +
  facet_wrap(~ sample) +
  labs(x = "Dist to epithelial boundary (px)", y = "SPP1 (log1p)") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# ---------- D：SPP1 ~ stroma_score + loess + CD68（降噪） ----------
cd_col  <- if ("CD68_use" %in% colnames(df_all)) "CD68_use" else "CD68"
cor_test <- cor.test(df_all$stroma_score, df_all$SPP1, method = "spearman")
r_txt   <- sprintf("Spearman r = %.2f\np = %.2g", cor_test$estimate, cor_test$p.value)

pD2 <- ggplot(df_all %>% filter(SPP1 > 0),
              aes(x = stroma_score, y = SPP1, color = .data[[cd_col]])) +
  geom_point(alpha = 0.25, size = 0.8) +
  geom_smooth(method = "loess", se = TRUE, colour = "grey30", linewidth = 0.7) +
  scale_color_gradient(low = "grey90", high = "firebrick3", name = "CD68/Myeloid") +
  annotate("text", x = Inf, y = Inf, label = r_txt, hjust = 1.05, vjust = 1.2, size = 3.5) +
  labs(x = "Stromal score (COL1A1+VIM)", y = "SPP1 (log1p)") +
  theme_classic(base_size = 13)

# ---------- 拼图：左A(T1/T2/T3) | 右(B/C/D) ----------
fig17_final <- pA_col | (pB4 / pC2 / pD2) + plot_layout(heights = c(1.1, 1.3, 1.3))

# ---------- 输出：先覆盖单图，再出总图 ----------
ggsave(file.path(out_dir, "PanelB.png"), pB4, width = 6, height = 4.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "PanelC.png"), pC2, width = 10, height = 5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "PanelD.png"), pD2, width = 6, height = 5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "Fig17_ABCD_T123.png"), fig17_final, width = 16, height = 13, dpi = 300, bg = "white")

# ---------- 控制台打印统计值（直接抄进图注） ----------
cat("===== Fig17 Statistics =====\n")
cat("Wilcoxon (Near vs Distal SPP1): p =", wil_p, "\n")
cat("Spearman (SPP1 ~ stroma_score): r =", cor_test$estimate, "p =", cor_test$p.value, "\n")
cat("Output ->", out_dir, "\n")
cat("===========================\n")