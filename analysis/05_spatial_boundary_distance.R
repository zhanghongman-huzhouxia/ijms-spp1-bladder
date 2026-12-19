library(Matrix); library(ggplot2); library(dplyr); library(fields)
library(stringr); library(patchwork)

root <- "D:/膀胱癌空转"
out_dir <- "D:/faers_pilot/Fig17"
dir.create(out_dir, showWarnings = FALSE)

samples <- c("GSE285715_T1","GSE285715_T2","GSE285715_T3")

read_one <- function(s) {
  base <- file.path(root, s)
  mtx_path <- list.files(file.path(base,"filtered_feature_bc_matrix"),
                         pattern="matrix.mtx", full.names=TRUE)[1]
  feat_path <- list.files(file.path(base,"filtered_feature_bc_matrix"),
                          pattern="features.tsv|genes.tsv", full.names=TRUE)[1]
  pos_path <- list.files(file.path(base,"spatial"),
                         pattern="tissue_positions", full.names=TRUE)[1]
  cat("Reading", s, "\n", mtx_path, feat_path, pos_path, "\n")
  
  m <- readMM(mtx_path)
  feat <- read.delim(feat_path, header=FALSE, stringsAsFactors=FALSE)
  genes <- toupper(feat[,2])
  pos <- read.csv(pos_path, header=TRUE, stringsAsFactors=FALSE)
  # 兼容 list 无表头
  if ("V1" %in% colnames(pos)) {
    colnames(pos) <- c("barcode","in_tissue","array_row","array_col",
                       "pxl_row_in_fullres","pxl_col_in_fullres")
  }
  pos <- pos[pos$in_tissue == 1, ]
  rownames(m) <- genes; colnames(m) <- pos$barcode
  
  # 只取所需基因，转 log1p CPM-ish（简单 log1p(count)）
  need <- c("SPP1","EPCAM","KRT7","KRT8","COL1A1","VIM","CD68","C1QA","MRC1","LYZ")
  idx <- intersect(need, rownames(m))
  sub <- as.matrix(m[idx,,drop=FALSE])
  sub <- log1p(sub)
  
  df <- data.frame(
    sample = s,
    barcode = pos$barcode,
    x = pos$pxl_col_in_fullres,
    y = pos$pxl_row_in_fullres,
    stringsAsFactors=FALSE
  )
  for (g in idx) df[[g]] <- as.numeric(sub[g, ])
  for (g in setdiff(need, idx)) df[[g]] <- NA_real_
  df$epi_score <- rowMeans(df[, intersect(c("EPCAM","KRT7","KRT8"), colnames(df))], na.rm=TRUE)
  df$stroma_score <- rowMeans(df[, intersect(c("COL1A1","VIM"), colnames(df))], na.rm=TRUE)
  df$CD68_use <- ifelse(!is.na(df$CD68), df$CD68,
                        rowMeans(df[, intersect(c("C1QA","MRC1","LYZ"), colnames(df))], na.rm=TRUE))
  df
}

df_all <- bind_rows(lapply(samples, read_one))
cat("Total spots:", nrow(df_all), "\n")

# 样本内定义边界 spot（表达 top 25%）+ 最近距离
nearest_dist <- function(df, score_col, q=0.75) {
  out <- rep(NA_real_, nrow(df))
  for (s in unique(df$sample)) {
    ix <- which(df$sample==s); d <- df[ix,]
    tg <- d[d[[score_col]] >= quantile(d[[score_col]], q, na.rm=TRUE), c("x","y")]
    if (nrow(tg)<2) next
    dd <- fields::rdist(as.matrix(d[,c("x","y")]), as.matrix(tg))
    out[ix] <- apply(dd,1,min)
  }
  out
}
df_all$dist_epi <- nearest_dist(df_all,"epi_score")
df_all$dist_str <- nearest_dist(df_all,"stroma_score")

bin50 <- function(d) cut(d, breaks=seq(0,500,50), include.lowest=TRUE)
df_all$bin_epi <- bin50(df_all$dist_epi)

# Panel B
curve_epi <- df_all %>% filter(!is.na(dist_epi)) %>%
  mutate(bin=bin50(dist_epi)) %>% group_by(bin) %>%
  summarise(m=mean(SPP1,na.rm=TRUE),n=n(),.groups="drop") %>% filter(n>=5) %>%
  mutate(boundary="Epithelial",xmid=as.numeric(as.character(bin))+25)
curve_str <- df_all %>% filter(!is.na(dist_str)) %>%
  mutate(bin=bin50(dist_str)) %>% group_by(bin) %>%
  summarise(m=mean(SPP1,na.rm=TRUE),n=n(),.groups="drop") %>% filter(n>=5) %>%
  mutate(boundary="Stromal",xmid=as.numeric(as.character(bin))+25)
curve_dat <- bind_rows(curve_epi,curve_str)

pB <- ggplot(curve_dat,aes(xmid,m,color=boundary))+geom_line(linewidth=1)+geom_point(size=2)+
  labs(x="Distance to expression-defined boundary (coord units)",y="Mean SPP1 (log1p)",color="Boundary")+
  theme_classic(base_size=13)

# Panel C
pC <- ggplot(df_all %>% filter(!is.na(bin_epi)),aes(bin_epi,SPP1,fill=sample))+
  geom_boxplot(outlier.size=.3,alpha=.85)+facet_wrap(~sample,nrow=1)+
  labs(x="Dist to epi boundary",y="SPP1 (log1p)")+theme_classic(base_size=11)+
  theme(legend.position="none",axis.text.x=element_text(angle=45,hjust=1,size=7))

# Panel D
pD <- ggplot(df_all,aes(stroma_score,SPP1,color=CD68_use))+
  geom_point(alpha=.5,size=1)+geom_smooth(method="lm",se=FALSE,color="grey30")+
  scale_color_gradientn(colors=c("#F5F5F5","#FCBBA1","#CB181D"),name="CD68/Myeloid")+
  labs(x="Stromal score (COL1A1+VIM)",y="SPP1 (log1p)")+theme_classic(base_size=13)

ggsave(file.path(out_dir,"PanelB.png"),pB,width=7,height=5,dpi=300,bg="white")
ggsave(file.path(out_dir,"PanelC.png"),pC,width=10,height=4,dpi=300,bg="white")
ggsave(file.path(out_dir,"PanelD.png"),pD,width=6,height=5,dpi=300,bg="white")
fig17 <- (pB / pC / pD)+plot_layout(heights=c(2,1.2,1.5))
ggsave(file.path(out_dir,"Fig17_BCD.png"),fig17,width=10,height=12,dpi=300,bg="white")
cat("DONE ->",out_dir,"\n")