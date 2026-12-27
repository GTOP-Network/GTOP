#==============================================#
# GTOP-eQTL-correlation-SNV #
# Supp-Figure-30#
#==============================================#
library(ggplot2)
library(tidyverse)
library(ggpubr)
library(data.table)
library(corrplot)
library(ragg)
library(ggrastr)
library(cowplot)


setwd("/path/to/GTOP_code/supp/supp_fig30")
# Supp.Fig.30a correlation of eQTL effects between pancreas -----------
blues <- COL1("Blues", 200)[50:200]
dat.w <- fread("./input/Figure S30a.cov.txt")
mat <- as.matrix(dat.w[, -1, with = FALSE])
rownames(mat) <- dat.w$replication_tissue
corrplot(mat, method = "number", is.corr = FALSE,
         col = blues, type = "full", diag = FALSE,
         tl.cex = 0.8, tl.srt = 45, number.cex = 1,
         cl.cex = 0.75, mar = c(0, 0, 1, 0))


scatterdf <- fread("./input/Figure S30a.scatter.txt")
limits <- range(scatterdf$rho, finite = TRUE)
scatter_list <- list()


for (tissuePair in unique(scatterdf$tissuepair)) {
  dat <- scatterdf[tissuepair == tissuePair]
  dis <- dat$discovery_tissue[1]
  rep_tis <- dat$replication_tissue[1]
  rho <- dat$rho[1]
  pval <- dat$pval[1]
  color <- "grey70"
  if (is.finite(rho)) {
    prop <- if (diff(limits) > 0) (rho - limits[1]) / diff(limits) else 0.5
    color <- blues[round(1 + prop * (length(blues) - 1))]
  }

  scatter_list[[tissuePair]] <- ggplot(dat, aes(x = x_var, y = y_var)) +
    rasterise(geom_point(color = color, size = 0.5), dpi = 600, dev = "ragg_png") +
    theme_pubr() +
    ggtitle(sprintf("%.2f %s", rho, tissuePair))+
    theme(plot.title = element_text(size = 5))

  # Additional scatter plots with Spearman rho and P values.
  p_label <- if (is.finite(pval) && pval < 2.2e-16) "p < 2.2e-16" else
    paste("p =", signif(pval, 3))

}

scatter_grid <- list()

ids <- unique(scatterdf[, tissuepair])

scatter_grid <- plot_grid(
  plotlist = scatter_list[ids], ncol = 3, align = "hv"
)

scatter_grid
ggsave(
  filename = "Figure_S30a_scatter.pdf",
  plot = scatter_grid,
  width = 12,
  height = ceiling(length(ids) / 3) * 4,
  units = "in",
  dpi = 600,
  limitsize = FALSE
)
# Supp.Fig.30b rb of eQTL between tissues -----------

df <- fread("./input/Figure S30b.txt")
df[, label := gsub("\\\\n", "\n", label)]

ggplot(df, aes(x = tis1, y = tis2, fill = r_b)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = label), 
            size = 3, 
            color = "black") +
  scale_fill_gradient2(
    high = "#2171B5",
    mid = "#9ECAE1",
    low = "white",
    midpoint = median(df$r_b, na.rm = TRUE),
    name = "Rb"
  )+
  labs(
    x = "Discovery",
    y = "Replication",
  ) +
  theme_pubr() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(hjust = 1),
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right"
  ) +
  coord_fixed(ratio = 1)

