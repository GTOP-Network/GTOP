#==============================================#
# Joint_Finemap #
# Supp-Figure-39#
#==============================================#
library(ggplot2)
library(tidyverse)
library(ggpubr)
library(data.table)
library(dplyr)
library(magrittr)

setwd("/path/to/GTOP_code/supp/supp_fig39.Joint_Finemap/input")

# Supp.Fig.39a ------------------------------------------------------------

df_cs.filter <- readRDS("./SNV_SVTR_mixed_CS.RDS")
Tissue_List <- unique(df_cs.filter$Tissue)
fit_df <- data.frame()
for(i in 1:length(Tissue_List)){
  df_tissue <- df_cs.filter %>% filter(Tissue == Tissue_List[i])
  fit <- glm(
    svtr_lead ~ offset(offset),
    data = df_tissue,
    family = binomial()
  )
  
  beta <- coef(fit)["(Intercept)"]
  
  se <- summary(fit)$coefficients[
    "(Intercept)", 
    "Std. Error"
  ]
  
  OR <- exp(beta)
  
  CI_low <- exp(beta - 1.96 * se)
  CI_high <- exp(beta + 1.96 * se)
  
  fit_df <- rbind(fit_df,list(oddsratio=OR,CI95_low=CI_low,CI95_high=CI_high))
}

fit_df$Tissue <- Tissue_List

fit_df <- fit_df[order(fit_df$oddsratio),]

fit_df$Tissue <- factor(fit_df$Tissue,levels = fit_df$Tissue)

df_cs.stratified <- readRDS("./SNV_SVTR_mixed_CS.R2_stratified.RDS")
df_cs.ld_high <- df_cs.stratified %>% filter(R2>=0.8)
df_cs.ld_low <- df_cs.stratified %>% filter(R2<0.8)

# fit model and plot
fit_df.high <- data.frame()
for(i in 1:length(Tissue_List)){
  df_tissue <- df_cs.ld_high %>% filter(Tissue == Tissue_List[i])
  fit <- glm(
    svtr_lead ~ offset(offset),
    data = df_tissue,
    family = binomial()
  )
  
  beta <- coef(fit)["(Intercept)"]
  
  se <- summary(fit)$coefficients[
    "(Intercept)", 
    "Std. Error"
  ]
  
  OR <- exp(beta)
  
  CI_low <- exp(beta - 1.96 * se)
  CI_high <- exp(beta + 1.96 * se)
  
  fit_df.high <- rbind(fit_df.high,list(oddsratio=OR,CI95_low=CI_low,CI95_high=CI_high))
}

fit_df.high$Tissue <- Tissue_List

fit_df.low <- data.frame()
for(i in 1:length(Tissue_List)){
  df_tissue <- df_cs.ld_low %>% filter(Tissue == Tissue_List[i])
  fit <- glm(
    svtr_lead ~ offset(offset),
    data = df_tissue,
    family = binomial()
  )
  
  beta <- coef(fit)["(Intercept)"]
  
  se <- summary(fit)$coefficients[
    "(Intercept)", 
    "Std. Error"
  ]
  
  OR <- exp(beta)
  
  CI_low <- exp(beta - 1.96 * se)
  CI_high <- exp(beta + 1.96 * se)
  
  fit_df.low <- rbind(fit_df.low,list(oddsratio=OR,CI95_low=CI_low,CI95_high=CI_high))
}

fit_df.low$Tissue <- Tissue_List

fit_df.high$group <- "High_LD"
fit_df.low$group <- "Low_LD"

fit_df$group <- "unstratificated"

fit_all <- rbind(fit_df,fit_df.high,fit_df.low)
fit_all$group <- factor(fit_all$group,levels = c("unstratificated","High_LD","Low_LD"))

# plot
library(ggplot2)
p <- ggplot(fit_all,aes(x=Tissue,y=oddsratio)) + geom_pointrange(aes(ymin = CI95_low,ymax = CI95_high)) + theme_classic() + 
  geom_hline(yintercept = 0,linetype="dashed") + coord_flip() + facet_wrap(~group);p
# Supp.Fig.39b ------------------------------------------------------------
fit_df <- readRDS("enrichment.mixed_CS.unstratified.RDS")
fit_df.high <- readRDS("enrichment.mixed_CS.HighLD.RDS")
fit_df.low <- readRDS("enrichment.mixed_CS.LowLD.RDS")

fit_all <- rbind(fit_df,fit_df.high,fit_df.low)
fit_all$group <- factor(fit_all$group,levels = c("unstratificated","High_LD","Low_LD"))
p_b <- ggplot(fit_all,aes(x=Tissue,y=oddsratio)) + 
  geom_pointrange(aes(ymin = CI95_low,ymax = CI95_high)) + 
  theme_classic() + 
  geom_hline(yintercept = 0,linetype="dashed") + 
  coord_flip() + 
  facet_wrap(~group)

print(p_b)

# Supp.Fig.39c ------------------------------------------------------------

df_m <- readRDS("./Simulation.enrichment.RDS")

df_real <- readRDS("./observed_enrichment.RDS")

df_real$PIP <- factor(df_real$PIP,levels = c(0,0.2,0.4,0.6,0.8))

library(ggplot2)
df_m$PIP <- factor(df_m$PIP,levels = c(0,0.2,0.4,0.6,0.8))
p1 <- ggplot(df_m,aes(x=PIP,y=OR)) + geom_boxplot(width = 0.35, alpha = 1, outlier.shape = NA,color="#D6D6D6") + 
  geom_jitter(aes(x = PIP, y = OR),color = "#555555",size = 1,width = 0.1,alpha = 1
  ) + geom_point(data = df_real,aes(x = PIP, y = OR),color = "#C76B5A",size = 5,shape = 18) + theme_classic();p1


# Supp.Fig.39d ------------------------------------------------------------

library(data.table)
library(dplyr)
library(magrittr)
rm(list=ls())

extract_tissue <- function(x){
  return(strsplit(x,split = ":",fixed = T)[[1]][1])
}

extract_run <- function(x){
  return(strsplit(x,split = ":",fixed = T)[[1]][2])
}

df_pip0 <- readRDS("downsample_SVTR_enrich_causal_CS.compare_to_SNV.0.RDS")
df_pip2 <- readRDS("downsample_SVTR_enrich_causal_CS.compare_to_SNV.0.2.RDS")
df_pip4 <- readRDS("downsample_SVTR_enrich_causal_CS.compare_to_SNV.0.4.RDS")
df_pip6 <- readRDS("downsample_SVTR_enrich_causal_CS.compare_to_SNV.0.6.RDS")
df_pip8 <- readRDS("downsample_SVTR_enrich_causal_CS.compare_to_SNV.0.8.RDS")

df_pip0$TissueName <- sapply(as.character(df_pip0$Tissue),extract_tissue)
df_pip0$RUN <- sapply(as.character(df_pip0$Tissue),extract_run)

df_pip2$TissueName <- sapply(as.character(df_pip2$Tissue),extract_tissue)
df_pip2$RUN <- sapply(as.character(df_pip2$Tissue),extract_run)

df_pip4$TissueName <- sapply(as.character(df_pip4$Tissue),extract_tissue)
df_pip4$RUN <- sapply(as.character(df_pip4$Tissue),extract_run)

df_pip6$TissueName <- sapply(as.character(df_pip6$Tissue),extract_tissue)
df_pip6$RUN <- sapply(as.character(df_pip6$Tissue),extract_run)

df_pip8$TissueName <- sapply(as.character(df_pip8$Tissue),extract_tissue)
df_pip8$RUN <- sapply(as.character(df_pip8$Tissue),extract_run)

df_pip0$Tissue <- NULL
df_pip2$Tissue <- NULL
df_pip4$Tissue <- NULL
df_pip6$Tissue <- NULL
df_pip8$Tissue <- NULL


df_pip0  <- df_pip0  %>% mutate(PIP_cutoff = 0)
df_pip02 <- df_pip2 %>% mutate(PIP_cutoff = 0.2)
df_pip04 <- df_pip4 %>% mutate(PIP_cutoff = 0.4)
df_pip06 <- df_pip6 %>% mutate(PIP_cutoff = 0.6)
df_pip08 <- df_pip8 %>% mutate(PIP_cutoff = 0.8)

df_all <- bind_rows(
  df_pip0,
  df_pip02,
  df_pip04,
  df_pip06,
  df_pip08
)

df_heatmap <- df_all %>%
  mutate(
    log2OR = log2(OR),
    significant = Pval < 0.05
  ) %>%
  group_by(TissueName, PIP_cutoff) %>%
  summarise(
    median_log2OR = median(log2OR, na.rm = TRUE),
    median_OR = median(OR, na.rm = TRUE),
    n_sig = sum(significant, na.rm = TRUE),
    n_run = n(),
    .groups = "drop"
  )


df_heatmap <- df_heatmap %>%
  mutate(
    PIP_cutoff = factor(
      PIP_cutoff,
      levels = c(0, 0.2, 0.4, 0.6, 0.8),
      labels = c(
        "PIP ≥ 0",
        "PIP ≥ 0.2",
        "PIP ≥ 0.4",
        "PIP ≥ 0.6",
        "PIP ≥ 0.8"
      )
    )
  )


tissue_order <- df_heatmap %>%
  filter(PIP_cutoff == "PIP ≥ 0") %>%
  arrange(median_OR) %>%
  pull(TissueName)

df_heatmap <- df_heatmap %>%
  mutate(
    TissueName = factor(
      TissueName,
      levels = tissue_order
    )
  )


df_heatmap <- df_heatmap %>%
  mutate(
    label = paste0(
      sprintf("%.2f", median_OR),
      "\n",
      n_sig, "/", n_run
    )
  )

# plot
p <- ggplot(
  df_heatmap,
  aes(
    x = PIP_cutoff,
    y = TissueName,
    fill = median_log2OR
  )
) +
  
  geom_tile(
    color = "white",
    linewidth = 0.7
  ) +
  
  geom_text(
    aes(label = label),
    size = 3.2,
    lineheight = 0.9
  ) +
  
  scale_fill_gradient2(
    name = "Median\nlog2(OR)",
    midpoint = 0
  ) +
  
  labs(
    x = NULL,
    y = NULL
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      color = "black"
    ),
    
    axis.text.y = element_text(
      color = "black"
    ),
    
    legend.title = element_text(
      size = 10
    ),
    
    legend.text = element_text(
      size = 9
    ),
    
    axis.ticks = element_blank(),
    
    plot.margin = margin(
      5, 5, 5, 5
    )
  )

p



# Supp.Fig.39e --SV-SNV----------------------------------------------------

df_condition_res <- readRDS("df_condition_res.sv.RDS")
df_condition_res %<>% filter(!is.na(Beta_0)) %>% filter(!is.na(Beta_1))
df_condition_res$Pval0_log <- -log10(df_condition_res$Pval_0)
df_condition_res$Pval1_log <- -log10(df_condition_res$Pval_1)
df_condition_res %<>% mutate(R2=SV_SNV^2)

df_condition_res.rev <- readRDS("df_condition_res.sv_rev.RDS")
df_condition_res.rev %<>% filter(!is.na(Beta_0)) %>% filter(!is.na(Beta_1))
df_condition_res.rev$Pval0_log <- -log10(df_condition_res.rev$Pval_0)
df_condition_res.rev$Pval1_log <- -log10(df_condition_res.rev$Pval_1)
df_condition_res.rev %<>% mutate(R2=SV_SNV^2)

df_plot <- data.frame(Count=c(
  dim(df_condition_res %>% filter(Pval_1<0.01))[1],
  dim(df_condition_res)[1]-dim(df_condition_res %>% filter(Pval_1<0.01))[1],
  dim(df_condition_res.rev %>% filter(Pval_1<0.01))[1],
  dim(df_condition_res.rev)[1]-dim(df_condition_res.rev %>% filter(Pval_1<0.01))[1]),
  Group=c("SV-SNV","SV-SNV","SNV-SV","SNV-SV"),
  Effect=c("Sig","Not_Sig","Sig","Not_Sig"))
df_plot$Group <- factor(df_plot$Group,levels = c("SV-SNV","SNV-SV"))
df_plot$Effect <- factor(df_plot$Effect,levels = c("Sig","Not_Sig"))

p3 <- ggplot(df_plot,aes(x=Group,y=Count,fill=Effect)) + geom_bar(stat="identity",width=.8) + theme_classic() + 
  scale_fill_manual(breaks = c("Not_Sig","Sig"),values = c("#878787","#bdb4ad"));p3


# Supp.Fig.39e TR-SNV ---------------------------------------------------

df_condition_res <- readRDS("df_condition_res.tr.RDS")
df_condition_res %<>% filter(!is.na(Beta_0)) %>% filter(!is.na(Beta_1))
df_condition_res$Pval0_log <- -log10(df_condition_res$Pval_0)
df_condition_res$Pval1_log <- -log10(df_condition_res$Pval_1)
df_condition_res %<>% mutate(R2=TR_SNV^2)
df_condition_res<-df_condition_res[!is.na(df_condition_res$TR_SNV),]

df_condition_res.rev <- readRDS("df_condition_res.tr.Rev.RDS")
df_condition_res.rev %<>% filter(!is.na(Beta_0)) %>% filter(!is.na(Beta_1))
df_condition_res.rev$Pval0_log <- -log10(df_condition_res.rev$Pval_0)
df_condition_res.rev$Pval1_log <- -log10(df_condition_res.rev$Pval_1)
df_condition_res.rev %<>% mutate(R2=TR_SNV^2)

df_plot <- data.frame(Count=c(
  dim(df_condition_res %>% filter(Pval_1<0.01))[1],
  dim(df_condition_res)[1]-dim(df_condition_res %>% filter(Pval_1<0.01))[1],
  dim(df_condition_res.rev %>% filter(Pval_1<0.01))[1],
  dim(df_condition_res.rev)[1]-dim(df_condition_res.rev %>% filter(Pval_1<0.01))[1]),
  Group=c("TR-SNV","TR-SNV","SNV-TR","SNV-TR"),
  Effect=c("Sig","Not_Sig","Sig","Not_Sig"))
df_plot$Group <- factor(df_plot$Group,levels = c("TR-SNV","SNV-TR"))
df_plot$Effect <- factor(df_plot$Effect,levels = c("Sig","Not_Sig"))

p3 <- ggplot(df_plot,aes(x=Group,y=Count,fill=Effect)) + geom_bar(stat="identity",width=.8) + theme_classic() + 
  scale_fill_manual(breaks = c("Not_Sig","Sig"),values = c("#878787","#bdb4ad"));p3


# Supp.Fig.39f-g------------------------------------------------------------
library(data.table)
library(dplyr)
library(ggplot2)

analyses <- c("Original enrichment","Complete-case unmatched",
              "Frequency-matched","Missingness-matched","Joint-matched")
matched <- analyses[3:5]
classes <- c("SVTR","SV","TR")
class_labels <- c(SVTR="SV/TR vs. SNV",SV="SV vs. SNV",TR="TR vs. SNV")
pal <- setNames(c("#657184","#A9B3BE","#37829A","#D58B42","#94376E"),analyses)
group_pal <- c(Focal="#94376E",SNV="#5484A3")
theme_pub <- theme_bw(base_size=11) +
  theme(panel.grid.minor=element_blank(),
        panel.grid.major.y=element_blank(),
        strip.background=element_rect(fill="#F0F2F5",colour=NA),
        strip.text=element_text(face="bold"),
        plot.title=element_text(face="bold",size=13),
        plot.caption=element_text(size=9,hjust=0),
        legend.title=element_blank(),legend.position="bottom",
        plot.margin=margin(8,15,8,8))
log <- data.table(figure=character(),status=character(),detail=character())
record <- function(f,s,d="") {
  log <<- rbind(log,data.table(figure=f,status=s,detail=d))
  message("[",s,"] ",f,": ",d)
}
read_tab <- function(file,cols) {
  p <- file.path(outdir,file)
  if(!file.exists(p)) stop("Missing input: ",file)
  d <- fread(p)
  if(!all(cols %in% names(d))) stop(file,": missing columns: ",
                                    paste(setdiff(cols,names(d)),collapse=", "))
  if(!nrow(d)) stop("Empty input: ",file)
  d
}
save_tab <- function(d,f) fwrite(d,file.path(figdir,f),sep="\t",na="NA")
unique_key <- function(d,cols) {
  if(anyDuplicated(d[,..cols])) stop("Duplicate rows for ",paste(cols,collapse=", "))
}
label_class <- function(x) {
  if(any(!x %in% classes)) stop("Unknown comparison: ",paste(unique(x),collapse=", "))
  factor(unname(class_labels[x]),levels=unname(class_labels[classes]))
}
label_analysis <- function(x) {
  if(any(!x %in% analyses)) stop("Unknown analysis: ",paste(unique(x),collapse=", "))
  factor(x,levels=analyses)
}
save_fig <- function(p,name,w,h) {
  ggsave(file.path(figdir,paste0(name,".pdf")),p,width=w,height=h,units="in",bg="white")
  ggsave(file.path(figdir,paste0(name,".png")),p,width=w,height=h,units="in",dpi=300,bg="white")
}
run <- function(name,fun,w,h) {
  tryCatch({
    p <- fun()
    #    save_fig(p,name,w,h)
    #    record(name,"OK","PDF and PNG")
    p
  },error=function(e) {record(name,"ERROR",conditionMessage(e)); NULL})
}
load <- function(file,cols) tryCatch(read_tab(file,cols),error=function(e) {
  record(file,"INPUT_ERROR",conditionMessage(e)); NULL
})
require_data <- function(d,name) {
  if(is.null(d)) stop(name," unavailable; see input errors.")
  copy(d)
}


# ### Load data
counts <- c("class_lead","class_nonlead","SNV_lead","SNV_nonlead")
en <- readRDS("enrichment_results.RDS")
bal <- readRDS("matching_retention_QC.RDS")
st <- readRDS("matching_strata_counts.RDS")
qc <- readRDS("QC_coverage_by_lead_status.RDS")

if(!is.null(en)) {
  if(uniqueN(en[,.(Tissue,PIP)])!=1L)
    stop("Multiple Tissue/PIP groups in enrichment_results.txt. Use one analysis directory per group.")
  unique_key(en,c("variant_class","Analysis"))
}
context <- if(!is.null(en)) paste0(en$Tissue[1]," | PIP threshold: ",en$PIP[1]) else NULL


# ---- 3. Forest plot -------------------------------------------------------
forest <- run("Fig_frequency_missingness_enrichment",function() {
  d <- require_data(en,"Enrichment table")
  d[, valid := status=="OK" & is.finite(OR) & is.finite(CI_low) &
      is.finite(CI_high) & OR>0 & CI_low>0 & CI_low<=OR & OR<=CI_high]
  d[is.na(valid),valid:=FALSE]
  d <- d[valid==TRUE]
  if(!nrow(d)) stop("No valid estimates.")
  d[, Comparison:=label_class(variant_class)]
  d[, Scenario:=factor(Analysis,levels=rev(analyses))]
  
  ggplot(d,aes(OR,Scenario,colour=Analysis)) +
    geom_vline(xintercept=1,linetype=2,colour="#777777") +
    geom_segment(aes(x=CI_low,xend=CI_high,yend=Scenario),linewidth=.75) +
    geom_point(size=2.8) +
    scale_x_log10() + scale_colour_manual(values=pal,guide="none") +
    facet_grid(Comparison~.) +
    labs(x="Enrichment odds ratio (log scale)",y=NULL,
         title="Enrichment after frequency and missingness adjustment",
         subtitle=context,caption="Points: ORs; bars: nominal 95% confidence intervals.") +
    theme_pub
},8,7)

print(forest)

# ----  Stratum counts: check totals, split joint labels ---------------------
strata_data <- function() {
  d <- require_data(st,"Strata table")
  e <- require_data(en,"Enrichment table")
  unique_key(d,c("variant_class","Analysis","stratum"))
  stopifnot(all(d$Analysis %in% matched))
  if(anyNA(d$shared) || anyNA(d$n_class) || anyNA(d$n_SNV))
    stop("Missing shared indicator or stratum totals.")
  if(any(d$n_class<0|d$n_SNV<0|d$a<0|d$b<0|d$c<0|d$d<0) ||
     any(d$a+d$b!=d$n_class|d$c+d$d!=d$n_SNV) ||
     any(as.logical(d$shared)!=(d$n_class>0 & d$n_SNV>0)))
    stop("Inconsistent stratum counts or shared flag.")
  # This validates the table-cell orientation with actual matched lead counts.
  sums <- d[shared==TRUE,.(class_lead=sum(a),class_nonlead=sum(b),
                           SNV_lead=sum(c),SNV_nonlead=sum(d)),by=.(variant_class,Analysis)]
  check <- merge(sums,e[Analysis %in% matched,c("variant_class","Analysis",counts),with=FALSE],
                 by=c("variant_class","Analysis"),all=TRUE,suffixes=c("",".en"))
  for(k in counts) if(anyNA(check[[k]])||anyNA(check[[paste0(k,".en")]])||
                      any(check[[k]]!=check[[paste0(k,".en")]])) stop("Shared stratum counts mismatch: ",k)
  #  save_tab(check,"strata_count_crosscheck.txt")
  d <- d[Analysis=="Joint-matched"]
  parts <- strsplit(as.character(d$stratum),"|",fixed=TRUE)
  if(any(lengths(parts)!=2L)) stop("Unexpected joint stratum encoding; expected Frequency | Missingness.")
  d[, Frequency:=trimws(vapply(parts,`[[`,character(1),1L))]
  d[, Missingness:=trimws(vapply(parts,`[[`,character(1),2L))]
  if(any(!nzchar(d$Frequency)|!nzchar(d$Missingness))) stop("Empty bin label.")
  d
}
# Only call unfiltered counts 'before' when they reproduce the complete-case totals.
# When the saved stratum table does not include all variants, omit the before panel.
# No CEM weighting is imputed: these are observed, unweighted proportions.
distribution_data <- function(variable) {
  d <- strata_data()
  e <- require_data(en,"Enrichment table")
  base <- e[Analysis=="Complete-case unmatched",
            .(variant_class,Before_focal=class_lead+class_nonlead,
              Before_SNV=SNV_lead+SNV_nonlead)]
  totals <- d[,.(Table_focal=sum(n_class),Table_SNV=sum(n_SNV)),by=variant_class]
  chk <- merge(base,totals,by="variant_class",all=TRUE)
  chk[, Full_before:=!is.na(Before_focal)&!is.na(Before_SNV)&
        !is.na(Table_focal)&!is.na(Table_SNV)&
        Before_focal==Table_focal&Before_SNV==Table_SNV]
  #  save_tab(chk,"distribution_before_count_check.txt")
  before_classes <- chk[Full_before==TRUE,variant_class]
  expand_counts <- function(z,stage) {
    long <- rbindlist(list(
      z[,.(variant_class,Bin=get(variable),Group="Focal",N=n_class)],
      z[,.(variant_class,Bin=get(variable),Group="SNV",N=n_SNV)]))
    q <- long[,.(N=sum(N)),by=.(variant_class,Bin,Group)]
    q[, Stage:=stage]
    q
  }
  # Preserve labels for bins with zero retained variants by including zeros.
  after <- copy(d)
  after[shared==FALSE,`:=`(n_class=0,n_SNV=0)]
  q <- rbindlist(list(expand_counts(d[variant_class %in% before_classes],"Before matching"),
                      expand_counts(after,"After joint matching")),use.names=TRUE)
  q[, Denom:=sum(N),by=.(variant_class,Group,Stage)]
  if(any(q$Denom<=0)) stop("Empty distribution denominator.")
  q[, Proportion:=N/Denom]
  bins <- unique(q$Bin)
  start <- suppressWarnings(as.numeric(sub("^[[(]([^,]+),.*$","\\1",bins)))
  start[tolower(bins)=="exactly zero"] <- -Inf
  q[, Bin:=factor(Bin,levels=bins[order(is.na(start),start,bins)])]
  q[, Comparison:=label_class(variant_class)]
  q[, Stage:=factor(Stage,levels=c("Before matching","After joint matching"))]
  #  save_tab(q,paste0(tolower(variable),"_distribution_plot_data.txt"))
  if(length(before_classes)<length(classes))
    record(paste0(variable,"_before_distribution"),"NOTE",
           "Before panel included only for comparisons whose stratum totals reproduce complete-case counts.")
  q
}
dist_plot <- function(variable) {
  q <- distribution_data(variable)
  ggplot(q,aes(Bin,Proportion,fill=Group)) +
    geom_col(position=position_dodge(width=.85),width=.78) +
    scale_fill_manual(values=group_pal) +
    scale_y_continuous(labels=function(x) paste0(round(100*x),"%")) +
    facet_grid(Comparison~Stage) +
    labs(x=paste(variable,"bin"),y="Proportion of variants",
         title=paste(variable,"distribution by joint-matching stage"),
         subtitle=context,
         caption="Unweighted bin counts. Blank/absent before panels indicate unavailable full pre-matching counts.") +
    theme_pub + theme(axis.text.x=element_text(angle=45,hjust=1,size=9))
}
freq <- run("Fig_frequency_distribution",function() dist_plot("Frequency"),11,8)
miss <- run("Fig_missingness_distribution",function() dist_plot("Missingness"),11,8)


cowplot::plot_grid(cowplot::plot_grid(freq,miss,ncol=2),forest,ncol=1)
