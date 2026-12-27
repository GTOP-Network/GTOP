#==============================================#
# simulations #
# Supp-Figure-40#
#==============================================#
library(ggplot2)
library(scales)
library(tidyverse)
library(ggpubr)
library(data.table)
library(dplyr)
library(magrittr)

setwd("/path/to/GTOP_code/supp/supp_fig40")

# Supp.Fig.40a ------------------------------------------------------------
plot_dt<-readRDS("./input/Fig_simulation_CS_detection_plot_data.RDS")
pal <- c(
  "All evaluable simulations" = "#B8C7D5",
  "Simulations with >=1 CS" = "#31688E"
)

pd <- position_dodge(width = 0.82)

p <- ggplot(
  plot_dt,
  aes(
    x = LD_bin,
    y = Count/1000,
    fill = Simulation_type
  )
) +
  
  geom_col(
    position = pd,
    width = 0.75,
    color = "grey25",
    linewidth = 0.2
  ) +
  
  geom_text(
    aes(label = label),
    position = pd,
    vjust = -0.35,
    size = 3.2,
    lineheight = 0.95
  ) +
  
  facet_wrap(
    ~ k_causal,
    nrow = 1
  ) +
  
  scale_fill_manual(
    values = pal
  ) +
  
  scale_y_continuous(
    labels = label_comma(),
    expand = expansion(
      mult = c(0, 0.15)
    )
  ) +
  
  labs(
    x = expression(LD~R^2~bin),
    y = "Number of simulations (x10^3)",
    fill = NULL
  ) +
  
  theme_classic(base_size = 13) +
  
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 13
    ),
    
    axis.text.x = element_text(
      size = 10,
      color = "black"
    ),
    
    axis.text.y = element_text(
      size = 10,
      color = "black"
    ),
    
    axis.title = element_text(
      face = "bold"
    ),
    
    panel.spacing = grid::unit(
      1.3, "lines"
    ),
    
    plot.margin = margin(
      15, 15, 10, 10
    )
  )

print(p)
# Supp.Fig.40b ------------------------------------------------------------

library(ggplot2)

check <- function(ok, msg) {
  if (!isTRUE(all(ok))) {
    stop(msg)
  }
}

key <- function(x){
  paste(x$LD_bin,x$k_causal,sep="|")
}
rate <- function(a,b){
  ifelse(b>0,a/b,NA_real_)
}
pct <- function(x){
  sprintf("%.3f%%",100*x)
}

ld <- c("[0, 0.2)","[0.2, 0.5)","[0.5, 0.8)","[0.8, 1]")
pal <- c("1"="#258578","2"="#D17B49","3"="#7966A6")

c <- readRDS("./input/CS_number.RDS")
j <- readRDS("./input/joint_capture_PIP.RDS")
c$n_zero <- round(c$n_simulations*c$zero_CS_rate)
c$n_one <- round(c$n_simulations*c$one_CS_rate)
c$n_multi <- c$n_simulations-c$n_zero-c$n_one
check(c$n_multi>=0,"Invalid CS count partition")
cs <- aggregate(cbind(n_simulations,n_zero,n_one,n_multi)~LD_bin+k_causal,c,sum)
cs$n_positive <- cs$n_simulations-cs$n_zero
ii <- match(key(cs),key(j))
cs$n_capture <- j$n_multiple_capture[ii]
cs$capture_all <- rate(cs$n_capture,cs$n_simulations)
cs$capture_positive <- rate(cs$n_capture,cs$n_positive)


b <- data.frame(cs[,c("LD_bin","k_causal")],population="At least one CS",rate=cs$capture_positive)
g <- ggplot(b,aes(LD_bin,rate,color=k_causal,group=k_causal))+
  geom_line(linewidth=.7)+geom_point(size=2.7)+
  scale_color_manual(values=pal)+scale_y_continuous(labels=label_percent(),limits=c(0,1))+
  labs(x=expression(LD~R^2~bin),y="Multi-causal capture rate",color="Causal SNVs",
       caption="Different denominators answer different questions; neither measures effect absorption directly.")

print(g)


# Supp.Fig.40c ------------------------------------------------------------

plot_dt <- readRDS("./input/R1_false_prioritization_counts.RDS")
pal <- c(
  "1" = "#4a7c74",
  "2" = "#b87b50",
  "3" = "#6f6398"
)
g <- ggplot(plot_dt,aes(LD_bin,rate,color=k_causal,group=k_causal))+
  geom_line(linewidth=.65)+geom_point(size=2.5)+
  facet_wrap(~metric,scales="free_y",ncol=2)+
  scale_color_manual(values=pal,drop=FALSE)+
  scale_y_continuous(labels=label_percent(accuracy=.01),expand=expansion(mult=c(.03,.12)))+
  labs(x=expression(LD~R^2~bin),y="Fraction of evaluable simulations",color="Causal SNVs",
       caption="Descriptive rates; panel y-axis scales differ. Exact event counts are in the companion table.")

print(g)


# Supp.Fig.40d-e-----------------------------------------------------
k_colors <- c(
  "k = 1" = "#4477AA",
  "k = 2" = "#228833",
  "k = 3" = "#CC6677"
)

dataset_colors <- c(
  "Empirical" = "#AA3377",
  "Simulation" = "#4477AA"
)

class_colors <- c(
  "SVTR" = "#4477AA",
  "SV"   = "#D17B49",
  "TR"   = "#9870AA"
)


theme_pub <- theme_classic(
  base_size = 12
) +
  
  theme(
    
    axis.text = element_text(
      color = "black"
    ),
    
    axis.title = element_text(
      color = "black"
    ),
    
    axis.line = element_line(
      linewidth = 0.5
    ),
    
    axis.ticks = element_line(
      linewidth = 0.5
    ),
    
    legend.position = "top",
    
    legend.title = element_text(
      size = 11
    ),
    
    legend.text = element_text(
      size = 10
    ),
    
    strip.background = element_blank(),
    
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    
    plot.title = element_text(
      face = "bold",
      size = 13
    ),
    
    plot.caption = element_text(
      size = 8,
      color = "grey40",
      hjust = 0
    ),
    
    panel.spacing = grid::unit(
      1,
      "lines"
    )
  )

PIP_cut <- 0.8
ci_caption <- paste(
  "Error bars indicate nominal 95% Fisher CIs.",
  "Unavailable estimates or intervals are omitted;"
)
# load data
df_main <- readRDS("./input/df_main.RDS")
df_LD <- readRDS("./input/df_LD.RDS")
emp <- readRDS("./input/empirical_enrichment.RDS")

s <- df_main[
  variant_class == "SVTR",
  .(
    Group = paste0(
      "Simulation: k = ",
      k_causal
    ),
    
    Dataset = "Simulation",
    
    OR = plot_OR,
    
    CI_low = plot_low,
    
    CI_high = plot_high
  )
]

plot_df <- copy(s)

group_levels <- c(
  "Simulation: k = 1",
  "Simulation: k = 2",
  "Simulation: k = 3"
)

# Add empirical enrichment if available
if (!is.null(emp)) {
  
  e <- emp[
    abs(PIP - PIP_cut) < 1e-8 &
      variant_class == "SVTR",
    .(
      Group = "Empirical GTOP",
      
      Dataset = "Empirical",
      
      OR,
      
      CI_low,
      
      CI_high
    )
  ]
  
  if (nrow(e) > 0) {
    
    plot_df <- rbindlist(
      list(e, s)
    )
    
    group_levels <- c(
      "Empirical GTOP",
      group_levels
    )
  }
}

plot_df[, Group := factor(
  Group,
  levels = rev(group_levels)
)]

# Retain finite ORs
point_df <- plot_df[
  is.finite(OR) &
    OR >= 0
]

# Retain valid confidence intervals
error_df <- point_df[
  is.finite(CI_low) &
    is.finite(CI_high) &
    CI_low >= 0
]



p_e <- ggplot(
  plot_df,
  aes(
    x = OR,
    y = Group,
    color = Dataset
  )
) +
  
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "grey50"
  ) +
  
  geom_errorbar(
    data = error_df,
    aes(
      xmin = CI_low,
      xmax = CI_high
    ),
    orientation = "y",
    width = 0.15,
    linewidth = 0.7
  ) +
  
  geom_point(
    data = point_df,
    shape = 15,
    size = 3
  ) +
  
  scale_color_manual(
    values = dataset_colors
  ) +
  
  scale_y_discrete(
    drop = FALSE
  ) +
  
  labs(
    x = "SV/TR enrichment odds ratio",
    y = NULL,
    caption = ci_caption
  ) +
  
  theme_pub +
  
  theme(
    legend.position = "none"
  )


print(p_e)


# plot
dat_f <- df_LD[
  variant_class == "SVTR"
]

pd <- position_dodge(
  width = 0.35
)
k_colors <- c(
  "k = 1" = "#228833",
  "k = 2" = "#bf7f51",
  "k = 3" = "#7567a1"
)

p_f <- ggplot(
  dat_f,
  aes(
    x = LD_f,
    y = plot_OR,
    color = k_f,
    group = k_f
  )
) +
  
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "grey50",
    linewidth = 0.6
  ) +
  
  geom_line(
    position = pd,
    linewidth = 0.7,
    na.rm = TRUE
  ) +
  
  geom_errorbar(
    aes(
      ymin = plot_low,
      ymax = plot_high
    ),
    position = pd,
    width = 0.12,
    linewidth = 0.6,
    na.rm = TRUE
  ) +
  
  geom_point(
    position = pd,
    size = 2.8,
    na.rm = TRUE
  ) +
  
  scale_color_manual(
    values = k_colors
  ) +
  
  scale_x_discrete(
    drop = FALSE
  ) +
  
  scale_y_continuous(
    limits = c(0, NA)
  ) +
  
  labs(
    x = expression(
      "Target–causal SNV LD (" * R^2 * ")"
    ),
    
    y = "SV/TR enrichment odds ratio",
    
    color = "Number of causal SNVs",
    
    caption = ci_caption
  ) +
  
  theme_pub

print(p_f)


# Fig S40e_lowerpanel
df_ld <- readRDS("./input/LD_distribution_pooled_CS.RDS")
df_plot_ld <- as.data.table(copy(df_ld))

# Original LD bin names
ld_levels <- c(
  "LD_0_02",
  "LD_02_05",
  "LD_05_08",
  "LD_08_10"
)

# Labels for visualization
ld_labels <- c(
  "[0, 0.2)",
  "[0.2, 0.5)",
  "[0.5, 0.8)",
  "[0.8, 1]"
)

# Check LD bin names
stopifnot(
  all(df_plot_ld$LD_bin %in% ld_levels)
)

# Create a separate factor for plotting
df_plot_ld$LD_f <- factor(
  df_plot_ld$LD_bin,
  levels = ld_levels,
  labels = ld_labels
)

# Number of causal SNVs
df_plot_ld$k_f <- factor(
  df_plot_ld$k_causal,
  levels = c(1, 2, 3),
  labels = c("k = 1", "k = 2", "k = 3")
)

# Check factor conversion
stopifnot(
  !anyNA(df_plot_ld$LD_f),
  !anyNA(df_plot_ld$k_f)
)

# Sort plotting data
setorder(df_plot_ld, k_f, LD_f)

print(df_plot_ld)

# ============================================================
# Fig. Rxf: Distribution of eligible CSs across LD strata
# ============================================================

k_colors <- c(
  "k = 1" = "#228833",
  "k = 2" = "#bf7f51",
  "k = 3" = "#7567a1"
)

pd <- position_dodge(width = 0.8)

p_ld_distribution <- ggplot(
  df_plot_ld,
  aes(
    x = LD_f,
    y = proportion,
    fill = k_f
  )
) +
  
  geom_col(
    position = pd,
    width = 0.72
  ) +
  
  geom_text(
    aes(
      label = sprintf("%.1f%%", percentage)
    ),
    position = pd,
    vjust = -0.5,
    size = 3.5
  ) +
  
  scale_fill_manual(
    values = k_colors,
    name = "Number of causal SNVs",
    drop = FALSE
  ) +
  
  scale_x_discrete(
    drop = FALSE
  ) +
  
  scale_y_continuous(
    labels = scales::label_percent(accuracy = 1),
    expand = expansion(mult = c(0, 0.15))
  ) +
  
  labs(
    x = expression(
      "SV/TR~causal SNV LD (" * R^2 * ")"
    ),
    y = "Proportion of eligible CSs"
  ) +
  
  theme_classic(base_size = 13) +
  
  theme(
    axis.text = element_text(color = "black"),
    axis.line = element_line(linewidth = 0.7),
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    plot.margin = margin(10, 10, 10, 10)
  )

print(p_ld_distribution)

cowplot::plot_grid(p_e,cowplot::plot_grid(p_f,p_ld_distribution,ncol=1),ncol=2)


# Supp.Fig.40f-k------------------------------------------------------------
df_condition.sv <- readRDS("./input/df_condition_res.sv.RDS")
df_condition.sv$beta_attenuation <- 1 - abs(df_condition.sv$Beta_1)/abs(df_condition.sv$Beta_0)

df_condition.sv_rev <- readRDS("./input/df_condition_res.sv_rev.RDS")
df_condition.sv_rev$beta_attenuation <- 1 - abs(df_condition.sv_rev$Beta_1)/abs(df_condition.sv_rev$Beta_0)



p1 <- ggplot(df_condition.sv,aes(x=Beta_0,y=Beta_1)) + geom_point() + geom_abline(intercept = 0,slope = 1,linetype="dashed",color="blue") + theme_pubr();p1
p2 <- ggplot(df_condition.sv_rev,aes(x=Beta_0,y=Beta_1)) + geom_point() + geom_abline(intercept = 0,slope = 1,linetype="dashed",color="blue") + theme_pubr();p2

df_condition.sv %<>% filter(beta_attenuation>=0)
df_condition.sv_rev %<>% filter(beta_attenuation>=0)

df_condition.sv$bin_attenuation <- cut(df_condition.sv$beta_attenuation,breaks = c(-0.01,0.2,0.4,0.6,0.8,1.0),labels = c("0~0.2","0.2~0.4","0.4~0.6","0.6~0.8","0.8~1.0"))
df_condition.sv_rev$bin_attenuation <- cut(df_condition.sv_rev$beta_attenuation,breaks = c(-0.01,0.2,0.4,0.6,0.8,1.0),labels = c("0~0.2","0.2~0.4","0.4~0.6","0.6~0.8","0.8~1.0"))

df_condition.sv$sig_persistence <- "NO"
df_condition.sv$sig_persistence[df_condition.sv$Pval_1 < 0.01] <- "YES"

df_condition.sv_rev$sig_persistence <- "NO"
df_condition.sv_rev$sig_persistence[df_condition.sv_rev$Pval_1 < 0.01] <- "YES"

df_stat_att.sv <- as.data.frame(table(df_condition.sv$bin_attenuation,df_condition.sv$sig_persistence))
df_stat_att.sv_rev <- as.data.frame(table(df_condition.sv_rev$bin_attenuation,df_condition.sv_rev$sig_persistence))
df_stat_att.sv$group <- "SV|SNV"
df_stat_att.sv_rev$group <- "SNV|SV"
names(df_stat_att.sv) <- c("bin_attenuation","sig_persistence","Freq","group")
names(df_stat_att.sv_rev) <- c("bin_attenuation","sig_persistence","Freq","group")

df_plot <- rbind(df_stat_att.sv,df_stat_att.sv_rev)
df_plot$group <- factor(df_plot$group,levels = c("SV|SNV","SNV|SV"))
p3 <- ggplot(df_plot,aes(x=bin_attenuation,y=Freq,fill=sig_persistence)) + geom_bar(stat = "identity",width=.8,position = position_stack()) + theme_pubr() + 
  scale_fill_manual(breaks = c("YES","NO"),values = c("#756bb1","#a0b4d0")) + 
  facet_wrap(~group);p3


# load conditional analyses results between TR and SNVs
df_condition.tr <- readRDS("./input/df_condition_res.tr.RDS")
df_condition.tr$beta_attenuation <- 1 - abs(df_condition.tr$Beta_1)/abs(df_condition.tr$Beta_0)

df_condition.tr_rev <- readRDS("./input/df_condition_res.tr.Rev.RDS")
df_condition.tr_rev$beta_attenuation <- 1 - abs(df_condition.tr_rev$Beta_1)/abs(df_condition.tr_rev$Beta_0)

p4 <- ggplot(df_condition.tr,aes(x=Beta_0,y=Beta_1)) + geom_point() + geom_abline(intercept = 0,slope = 1,linetype="dashed",color="blue") + theme_pubr();p4

p5 <- ggplot(df_condition.tr_rev,aes(x=Beta_0,y=Beta_1)) + geom_point() + geom_abline(intercept = 0,slope = 1,linetype="dashed",color="blue") + theme_pubr();p5

df_condition.tr %<>% filter(beta_attenuation>=0)
df_condition.tr_rev %<>% filter(beta_attenuation>=0)

df_condition.tr$bin_attenuation <- cut(df_condition.tr$beta_attenuation,breaks = c(-0.01,0.2,0.4,0.6,0.8,1.0),labels = c("0~0.2","0.2~0.4","0.4~0.6","0.6~0.8","0.8~1.0"))
df_condition.tr_rev$bin_attenuation <- cut(df_condition.tr_rev$beta_attenuation,breaks = c(-0.01,0.2,0.4,0.6,0.8,1.0),labels = c("0~0.2","0.2~0.4","0.4~0.6","0.6~0.8","0.8~1.0"))

df_condition.tr$sig_persistence <- "NO"
df_condition.tr$sig_persistence[df_condition.tr$Pval_1 < 0.01] <- "YES"

df_condition.tr_rev$sig_persistence <- "NO"
df_condition.tr_rev$sig_persistence[df_condition.tr_rev$Pval_1 < 0.01] <- "YES"

df_stat_att.tr <- as.data.frame(table(df_condition.tr$bin_attenuation,df_condition.tr$sig_persistence))
df_stat_att.tr_rev <- as.data.frame(table(df_condition.tr_rev$bin_attenuation,df_condition.tr_rev$sig_persistence))
df_stat_att.tr$group <- "TR|SNV"
df_stat_att.tr_rev$group <- "SNV|TR"
names(df_stat_att.tr) <- c("bin_attenuation","sig_persistence","Freq","group")
names(df_stat_att.tr_rev) <- c("bin_attenuation","sig_persistence","Freq","group")

df_plot <- rbind(df_stat_att.tr,df_stat_att.tr_rev)
df_plot$group <- factor(df_plot$group,levels = c("TR|SNV","SNV|TR"))
p6 <- ggplot(df_plot,aes(x=bin_attenuation,y=Freq,fill=sig_persistence)) + geom_bar(stat = "identity",width=.8,position = position_stack()) + theme_pubr() + 
  scale_fill_manual(breaks = c("YES","NO"),values = c("#756bb1","#a0b4d0")) + 
  facet_wrap(~group);p6

cowplot::plot_grid(p1,p2,p3,p4,p5,p6,ncol=3,align = "hv")
