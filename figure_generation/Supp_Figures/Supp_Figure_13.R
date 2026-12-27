#===============================================#
# LRS transcript  #
#Supp-Figure-13 #
#===============================================#
library(ggplot2)
library(ggpubr)
library(tidyverse)
library(data.table)

setwd("/path/to/GTOP_code/supp/supp_fig13.R2.6.LRS_saturation/input")
r_plot_data_dir<-"/path/to/GTOP_code/supp/supp_fig13.R2.6.LRS_saturation/input"
# Fig S13a: sampled mean ± SD (left) versus all samples (right).
fig_s13a <- function() {
  d <- read.delim(file.path(r_plot_data_dir, "Fig_S13a.txt"))
  sampled <- subset(d, series == "sampled")
  actual <- subset(d, series == "actual")
  sampled$x <- sampled$n_tissues - .18
  actual$x <- actual$n_tissues + .18
  sampled$label <- paste0(sampled$category, ", sampled (mean ± SD)")
  actual$label <- paste0(actual$category, ", all samples")
  keys <- c(rbind(paste0(c("Annotated", "Novel"), ", sampled (mean ± SD)"),
                  paste0(c("Annotated", "Novel"), ", all samples")))
  palette <- setNames(c("#4C72B0", "#4C72B0", "#C44E52", "#C44E52"), keys)
  xmax <- max(d$n_tissues)
  span <- xmax - 1
  intervals <- seq_len(max(1, min(6, span)))
  intervals <- intervals[span %% intervals == 0]
  step <- max(1, span / if (length(intervals)) max(intervals) else 1)
  ggplot() +
    geom_point(data = actual, aes(x, mean, color = label), shape = 1, size = .75, stroke = .18) +
    geom_line(data = sampled, aes(x, mean, color = label), linewidth = .18) +
    geom_errorbar(data = sampled, aes(x, ymin = mean - std, ymax = mean + std, color = label),
                  width = .45, linewidth = .18) +
    geom_point(data = sampled, aes(x, mean, color = label), size = .45) +
    scale_color_manual(values = palette, breaks = keys) +
    scale_x_continuous(breaks = seq(1, xmax, by = step)) +
    scale_y_continuous(expand = expansion(mult = c(0, .05))) +
    coord_cartesian(xlim = c(1 - .85, xmax + .85), ylim = c(0, NA)) +
    labs(x = "Number of tissues", y = "Proportion of transcripts", color = NULL) +
    theme_classic() + theme(legend.position = "right", legend.text = element_text(size = 8))
}

# Fig S13b: paired annotated/novel transcript saturation increments at cutoff 15.
fig_s13b <- function() {
  d <- read.delim(file.path(r_plot_data_dir, "Fig_S13b.txt"))
  d$group_label <- factor(d$group_label, levels = sort(unique(d$group_label)))
  d$transcript_type <- factor(d$transcript_type, levels = c("Annotated", "Novel"))
  refs <- do.call(rbind, lapply(split(d, d$transcript_type), function(panel) {
    do.call(rbind, lapply(unique(c(max(panel$sample_size), 10)), function(n) {
      part <- panel[panel$sample_size == n, ]
      if (!nrow(part)) return(NULL)
      y <- mean(tapply(part$increment, part$group_label, mean), na.rm = TRUE)
      data.frame(transcript_type = panel$transcript_type[1], x = n, y = y,
                 ref_color = if (n == 10) "#0072B2" else "#D55E00", label = sprintf("%.1f%%", y * 100))
    }))
  }))
  palette <- unique(d[, c("group_label", "group_color")])
  p <- ggplot(d, aes(sample_size, increment, color = group_label, group = group_label)) +
    geom_hline(yintercept = 0, color = "#BBBBBB", linewidth = .3) +
    geom_line() + geom_point(size = 1.5) +
    scale_color_manual(values = setNames(palette$group_color, palette$group_label)) +
    facet_wrap(~transcript_type, nrow = 1) +
    scale_y_continuous(breaks = seq(0, 0.5, by = 0.1), 
                       labels = function(x) sprintf("%.2f", x)) +
    scale_x_continuous(breaks = seq(1, 15, by = 1)) +
    labs(x = "Sample size", y = "Incremental transcript proportion", color = NULL,
         title = "Transcript saturation increment (cutoff=15)") + theme_classic()
  for (color in unique(refs$ref_color)) {
    part <- refs[refs$ref_color == color, ]
    p <- p + geom_segment(data = part, aes(x = min(d$sample_size) - .05 * diff(range(d$sample_size)), xend = x, y = y, yend = y),
                           inherit.aes = FALSE, color = color, linetype = "dashed", linewidth = .4) +
      geom_text(data = part, aes(x = x, y = y, label = label), inherit.aes = FALSE, color = color, vjust = -0.6, size = 2.8)
  }
  p
}

ks_plot_label <- function(p) {
  p <- as.numeric(p)
  value <- format.pval(
    p,
    digits = 2,
    eps = 0
  )
  value[!is.na(p) & p < 2.2e-16] <- "< 2.2e-16"
  paste0(
    "KS test P ",
    ifelse(startsWith(value, "<"), "", "= "),
    value
  )
}

# Fig S13c: expression violin with medians and the saved KS result.
fig_s13c <- function() {
  d <- read.delim(file.path(r_plot_data_dir, "Fig_S13c.txt"))
  required <- c("category", "expression", "half_width", "median", "n", "ks_pvalue", "y_min", "y_max")
  stopifnot(all(required %in% names(d)), nrow(d) > 0)
  d <- d[d$category %in% c("Annotated", "Novel"), ]
  categories <- c("Annotated", "Novel")
  d$position <- match(d$category, categories)
  polygons <- do.call(rbind, lapply(split(d, d$category), function(part) {
    if (nrow(part) < 2) return(NULL)
    data.frame(category = part$category[1],
               x = c(part$position - part$half_width, rev(part$position + part$half_width)),
               y = c(part$expression, rev(part$expression)))
  }))
  if (is.null(polygons)) polygons <- data.frame(category = character(), x = numeric(), y = numeric())
  marks <- do.call(rbind, lapply(split(d, d$category), function(part) {
    width <- if (nrow(part) > 1) approx(part$expression, part$half_width, xout = part$median[1])$y else .2
    data.frame(category = part$category[1], position = part$position[1],
               median = part$median[1], width = width, n = part$n[1])
  }))
  labels <- paste0(categories, "\n(n=", format(marks$n[match(categories, marks$category)], big.mark = ",", trim = TRUE), ")")
  ggplot() +
    geom_polygon(data = polygons, aes(x, y, fill = category, color = category), alpha = .65, linewidth = .35) +
    geom_segment(data = marks, aes(x = position - width, xend = position + width, y = median, yend = median),
                 color = "black", linewidth = .53) +
    scale_fill_manual(values = c(Annotated = "#4C72B0", Novel = "#C44E52")) +
    scale_color_manual(values = c(Annotated = "#4C72B0", Novel = "#C44E52")) +
    scale_x_continuous(breaks = 1:2, labels = labels) +
    coord_cartesian(xlim = c(.4, 2.6), ylim = c(d$y_min[1], d$y_max[1]), expand = FALSE) +
    labs(title = paste("Before matching", ks_plot_label(d$ks_pvalue[1]), sep = "\n"),
         x = NULL, y = "log2(maximum tissue median TPM + 1)") +
    theme_classic() + theme(legend.position = "none")
}

# Fig S13d: expression violin with medians and the saved KS result.
fig_s13d <- function() {
  d <- read.delim(file.path(r_plot_data_dir, "Fig_S13d.txt"))
  required <- c("category", "expression", "half_width", "median", "n", "ks_pvalue", "y_min", "y_max")
  stopifnot(all(required %in% names(d)), nrow(d) > 0)
  d <- d[d$category %in% c("Annotated", "Novel"), ]
  categories <- c("Annotated", "Novel")
  d$position <- match(d$category, categories)
  polygons <- do.call(rbind, lapply(split(d, d$category), function(part) {
    if (nrow(part) < 2) return(NULL)
    data.frame(category = part$category[1],
               x = c(part$position - part$half_width, rev(part$position + part$half_width)),
               y = c(part$expression, rev(part$expression)))
  }))
  if (is.null(polygons)) polygons <- data.frame(category = character(), x = numeric(), y = numeric())
  marks <- do.call(rbind, lapply(split(d, d$category), function(part) {
    width <- if (nrow(part) > 1) approx(part$expression, part$half_width, xout = part$median[1])$y else .2
    data.frame(category = part$category[1], position = part$position[1],
               median = part$median[1], width = width, n = part$n[1])
  }))
  labels <- paste0(categories, "\n(n=", format(marks$n[match(categories, marks$category)], big.mark = ",", trim = TRUE), ")")
  ggplot() +
    geom_polygon(data = polygons, aes(x, y, fill = category, color = category), alpha = .65, linewidth = .35) +
    geom_segment(data = marks, aes(x = position - width, xend = position + width, y = median, yend = median),
                 color = "black", linewidth = .53) +
    scale_fill_manual(values = c(Annotated = "#4C72B0", Novel = "#C44E52")) +
    scale_color_manual(values = c(Annotated = "#4C72B0", Novel = "#C44E52")) +
    scale_x_continuous(breaks = 1:2, labels = labels) +
    coord_cartesian(xlim = c(.4, 2.6), ylim = c(d$y_min[1], d$y_max[1]), expand = FALSE) +
    labs(title = paste("Expression matched", ks_plot_label(d$ks_pvalue[1]), sep = "\n"),
         x = NULL, y = "log2(maximum tissue median TPM + 1)") +
    theme_classic() + theme(legend.position = "none")
}

# Fig S13e: matched All transcript tissue-count distribution.
fig_s13e <- function() {
  d <- read.delim(file.path(r_plot_data_dir, "Fig_S13e.txt"))
  d <- d[order(d$category, d$n_tissues), ]
  labels <- unique(d[, c("category", "denominator")])
  ggplot(d, aes(n_tissues, proportion, color = category, group = category)) + geom_line() + geom_point(size = 1.4) +
    scale_color_manual(values = c(Annotated = "#4C72B0", Novel = "#C44E52"),
      breaks = labels$category, labels = paste0(labels$category, " (n=", format(labels$denominator, big.mark = ",", trim = TRUE), ")")) +
    labs(title = paste("Expression matched", ks_plot_label(d$ks_pvalue[1]), sep = "\n"),
         x = "Number of tissues", y = "Proportion of transcripts", color = NULL) + theme_classic()
}

# Fig S13f: matched Q1-Q4 transcript tissue-count distributions.
fig_s13f <- function() {
  d <- read.delim(file.path(r_plot_data_dir, "Fig_S13f.txt"))
  d <- subset(d, expression_group %in% c("Q1", "Q2", "Q3", "Q4"))
  labels <- unique(d[, c("expression_group", "ks_pvalue")])
  labels$label <- paste(labels$expression_group, ks_plot_label(labels$ks_pvalue), sep = "\n")
  ggplot(d, aes(n_tissues, proportion, color = category, group = category)) + geom_line() + geom_point(size = 1.2) +
    facet_wrap(~expression_group, nrow = 1, labeller = as_labeller(setNames(labels$label, labels$expression_group))) +
    scale_color_manual(values = c(Annotated = "#4C72B0", Novel = "#C44E52")) +
    labs(title = "Expression matched", x = "Number of tissues", y = "Proportion of transcripts", color = NULL) + theme_classic()
}

fig_s13a()
fig_s13b()
fig_s13c()
fig_s13d()
fig_s13e()
fig_s13f()

