#==============================================#
# ASE-eQTL-correlation #
# Supp-Figure-31#
#==============================================#

library(ggplot2)
library(ggpubr)
library(data.table)
library(tidyverse)
library(cowplot)

setwd("/path/to/GTOP_code/supp/supp_fig31")


# Supp.Fig.31 ASE-eQTL-correlation ----------------------------------------


df_plot <- fread("./input/Figure S31.txt", sep = "\t")


figlist <- list()
for (tis in unique(df_plot$tissue)) {
  df_tmp <- df_plot %>% dplyr::filter(tissue==tis)
  cor_test <- cor.test(df_tmp$slope, df_tmp$logafc,method="spearman")
  rho <- cor_test$estimate[1]
  p_value <- cor_test$p.value[1]

  
  
  figlist[[tis]] <- ggplot(df_tmp)+
    geom_point(aes(x=logafc,y=slope),
               fill="grey", size=2.5, shape=21)+
    geom_text(
      aes(x=0, y=max(slope)-0.5),
      label = paste("rho =", round(rho, 2), ", p =", format(p_value, scientific = TRUE, digits = 3)),
      hjust = 1, vjust = 1, size = 3, color = "black")+
    geom_smooth(aes(x = logafc, y = slope),
                method = "lm", se = FALSE,
                color = "black", size = 0.5, linetype = "dashed") +
    xlab("ASE aFC") + 
    ylab("Tensorqtl slope")+
    theme_pubr()+
    ggtitle(sprintf("%s", tis))
  
}

plot_grid(plotlist = figlist, cols = 3)

# Supp.Fig.31 ASTS-sQTL-correlation ----------------------------------------


df_plot <- fread("./input/ASTS_sQTL.txt", sep = "\t")
stat <- df_plot %>%
  summarise(N=n(),Concordant=sum(Direction=="Concordant"),
            Rate=mean(Direction=="Concordant")*100,.groups="drop") 

ggplot(df_plot,aes(QTL_beta,ASTS_beta,color=Direction))+
  geom_hline(yintercept=0,linetype=2,color="grey55",linewidth=0.4)+
  geom_vline(xintercept=0,linetype=2,color="grey55",linewidth=0.4)+
  geom_point(size=2,stroke=0)+
  geom_text(data=stat,aes(x=-Inf,y=Inf,label=Rate),inherit.aes=FALSE,
            hjust=-0.1,vjust=1.2,size=3.5,lineheight=1.1)+
  scale_color_manual(values=c("Concordant"="#D6604D","Discordant"="grey80"))+
  labs(x=expression("Short-read sQTL effect ("*beta*")"),
       y=expression("Long-read allelic "*Delta*"usage"),color=NULL)+
  theme_classic(base_size=12)+
  theme(strip.background=element_blank(),
        strip.text=element_text(face="bold"),
        legend.position="bottom",
        aspect.ratio=1)





