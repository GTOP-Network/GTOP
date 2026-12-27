#==============================================#
# GTOP-GTEX-eQTL-correlation-SNV #
# Supp-Figure-32#
#==============================================#
library(ggplot2)
library(tidyverse)
library(ggpubr)
library(data.table)

setwd("/path/to/GTOP_code/supp/supp_fig32")
# Supp.Fig.32a (GTOP lead to GTEx)correlation of eQTL effects between GTOP and GTEx -----------

spearman_p <- function(x, y) {
  cor.test(x, y, method = "spearman", exact = FALSE)$p.value
}

p_label <- function(p) {
  vapply(p, function(value) {
    if (is.na(value)) return("P = NA")
    if (value < 2.2e-16) return("P < 2.2e-16")
    paste0("P = ", formatC(value, format = "e", digits = 1))
  }, character(1))
}

raster_points <- function(layer) {
  ggrastr::rasterise(layer, dpi = 600, dev = "ragg_png")
}

plotdf <- fread("./input/Figure S32a.txt.gz")
plotdf <- plotdf %>%
  filter(
    is.finite(slope_gtex),
    is.finite(slope_gtop)) %>%
  mutate(
    alignment_sign = if_else(slope_gtop < 0, -1, 1),
    beta_gtex_inc = slope_gtex * alignment_sign,
    beta_gtop_inc = slope_gtop * alignment_sign
  )

cor_results <- plotdf %>%
  group_by(tissuepairs) %>%
  summarise(n = n(),
    rho = cor(beta_gtex_inc, beta_gtop_inc, method = "spearman"),
    p = spearman_p(beta_gtex_inc, beta_gtop_inc),
    .groups = "drop")

combined_stats <- cor_results %>%
  mutate(label = sprintf("rho=%.3f\n%s", rho, p_label(p)))

combined <- ggplot(plotdf, aes(x = beta_gtop_inc, y = beta_gtex_inc)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.2) +
  raster_points(geom_point(aes(color = match_type), size = 0.3, alpha = 0.65)) +
  scale_color_manual(values = c(direct = "#cb9b5e", ld_proxy = "#6B8E9F")) +
  geom_text(data = combined_stats,
    aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE,
    hjust = 1.05, vjust = 1.1, size = 1.55) +
  facet_wrap(~ tissuepairs, nrow = 3, dir = "v") +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  scale_y_continuous(breaks = scales::breaks_pretty(n = 3)) +
  labs(x = "Slope of eQTL from GTOP",
       y = "Slope of eQTL from GTEx", color = NULL) +
  ggpubr::theme_pubr()

combined

# Supp.Fig.32b (GTEx lead to GTOP)correlation of eQTL effects between GTOP and GTEx -----------


plotdf <- fread("./input/Figure S32b.txt.gz")

plotdf <- plotdf %>%
  filter(
    is.finite(slope_gtex),
    is.finite(slope_gtop)) %>%
  mutate(
    alignment_sign = if_else(slope_gtex < 0, -1, 1),
    beta_gtex_inc = slope_gtex * alignment_sign,
    beta_gtop_inc = slope_gtop * alignment_sign
  )

cor_results <- plotdf %>%
  group_by(tissuepairs) %>%
  summarise(n = n(),
    rho = cor(beta_gtex_inc, beta_gtop_inc, method = "spearman"),
    p = spearman_p(beta_gtex_inc, beta_gtop_inc),
    .groups = "drop")

combined_stats <- cor_results %>%
  mutate(label = sprintf("rho=%.3f\n%s", rho, p_label(p)))

combined <- ggplot(plotdf, aes(x = beta_gtex_inc, y = beta_gtop_inc)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.2) +
  raster_points(geom_point(aes(color = match_type), size = 0.3, alpha = 0.65)) +
  scale_color_manual(values = c(direct = "#cb9b5e", ld_proxy = "#6B8E9F")) +
  geom_text(data = combined_stats,
    aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE,
    hjust = 1.05, vjust = 1.1, size = 1.55) +
  facet_wrap(~ tissuepairs, nrow = 3, dir = "v") +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  scale_y_continuous(breaks = scales::breaks_pretty(n = 3)) +
  labs(x = "Slope of eQTL from GTEx",
       y = "Slope of eQTL from GTOP", color = NULL) +
  ggpubr::theme_pubr()

combined

# Supp.Fig.32c rb of eQTL between GTOP and GTEx -----------

df <- fread("./input/Figure S32c.txt")
df$class<-factor(df$class,levels = c("GTOP2GTEx","GTEx2GTOP"))
p <- ggplot(
  df,
  aes(x = xlabel, y = r, color = class)) +
  geom_errorbar( aes(ymin = ci_low, ymax = ci_high), width = 0.15, position = position_dodge(width = 0.45), linewidth = 0.5) +
  geom_point( position = position_dodge(width = 0.45), size = 2.6) +
  scale_color_manual(
    values = c( "GTOP2GTEx" = "#A66A5B", "GTEx2GTOP" = "#4E6E8E")) +
  coord_cartesian(ylim = c(0.78, 0.92)) +
  theme_pubr(base_size = 12) +
  labs( x = NULL, y = expression(R[b]), color = NULL) +
  theme( axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top");p

