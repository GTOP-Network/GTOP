#==============================================#
# ASE #
# Extended-Figure-3#
#==============================================#


library(dplyr)
library(data.table)
library(ggplot2)
library(ggpubr)

setwd("/media/london_A/mengxin/GTOP_code/extend/extend_3")
# Extended.Fig.3ab ASE & ASTS ----------------------------------------------
df_plot <- fread("./input/Exfig 3a.txt")
reg <- lm(formula = sig ~ total,data=df_plot)
coeff <- coefficients(reg)
intercept <- coeff[1]
slope <- coeff[2]
p1 <- ggplot(df_plot,aes(x=total,y=sig,color=Abbreviation)) + geom_point(size=3) + theme_pubr() + 
  scale_color_manual(breaks = df_plot$Abbreviation,values = paste0("#",df_plot$Tissue_Color_Code)) + 
  xlab("Number of genes tested") + ylab("Number of significant genes") + 
  geom_abline(intercept = intercept,slope = slope,color="black",linetype="dashed",size=1.5)
p1

# Extended.fig.3b ---------------------------------------------------------

df_plot <- fread("./input/Exfig 3b.txt")
reg <- lm(formula = sig.asts ~ total.asts,data=df_plot)
coeff <- coefficients(reg)
intercept <- coeff[1]
slope <- coeff[2]
p2 <- ggplot(df_plot,aes(x=total.asts,y=sig.asts,color=Abbreviation)) + geom_point(size=3) + theme_pubr() + 
  scale_color_manual(breaks = df_plot$Abbreviation,values = paste0("#",df_plot$Tissue_Color_Code)) + 
  xlab("Number of genes tested") + ylab("Number of significant genes") + 
  geom_abline(intercept = intercept,slope = slope,color="black",linetype="dashed",size=1.5)

cowplot::plot_grid(p1,p2,align = "h",ncol=2)


# Extended.fig.3c  ---------------------------------------------------------
df_plot <- fread("./input/Exfig 3c.txt")
ggplot(df_plot,aes(x=Var1,y=Freq)) + 
  geom_bar(stat = "identity",width=.6, fill="#6c81b1") + 
  scale_x_continuous(breaks = 2:10) +
  xlab("# transcripts per gene")+
  ylab("# Genes")+
  theme_pubr()


# Extended.fig.3d  ---------------------------------------------------------

df_sample.l <- fread("./input/Exfig 3d.txt")%>% 
  mutate(V2=as.character(V2))
ord <- df_sample.l %>%
  group_by(V1) %>%
  summarise(total = sum(V3), .groups = "drop") %>%
  arrange(desc(total), V1)

df_sample.l <- df_sample.l %>%
  mutate(V1 = factor(V1, levels = ord$V1))

p1 <- ggplot(df_sample.l,aes(x=V1,y=V3/1000)) + geom_bar(stat = "identity",aes(fill=V2),position = position_stack()) + theme_classic() + 
  scale_fill_manual(breaks = c(1,0),values = c("#587eb5", "#bebebe"),labels = c("Significant genes", "Non-significant genes"),) + 
  #geom_vline(xintercept = c(50,100,150,200,250,300,350),linetype="dashed") + 
  theme(axis.text.x = element_blank()) + 
  xlab("Samples ranked by # of tested gene")+
  ylab("Number of genes(x1,000)");p1


# Extended.fig.3e  ---------------------------------------------------------
df_sample <- fread("./input/Exfig 3e.txt") %>% 
  mutate(V2=as.character(V2))
ord <- df_sample %>%
  group_by(V1) %>%
  summarise(total = sum(V3), .groups = "drop") %>%
  arrange(desc(total), V1)

df_sample <- df_sample %>%
  mutate(V1 = factor(V1, levels = ord$V1))

p1 <- ggplot(df_sample,aes(x=V1,y=V3/1000)) + geom_bar(stat = "identity",aes(fill=V2),position = position_stack()) + theme_classic() + 
  scale_fill_manual(breaks = c(1,0),values = c("#587eb5", "#bebebe"),labels = c("Significant genes", "Non-significant genes"),) + 
  #geom_vline(xintercept = c(50,100,150,200,250,300,350),linetype="dashed") 
  theme(axis.text.x = element_blank()) + 
  xlab("Samples ranked by # of tested gene")+
  ylab("Number of genes(x1,000)");p1





