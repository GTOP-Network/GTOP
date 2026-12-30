#==============================================#
# SMR #
# Extended-Figure-9#
#==============================================#

setwd("/media/london_A/mengxin/GTOP_code/extend/extend_9/")
library(tidygraph)
library(ggraph)
library(data.table)
library(magrittr)
library(dplyr)
library(stringr)

# Extended.Fig.9 SMR and colocalization ------------------------------------

overall_sim<-fread("./input/Fig_ext_9_input_data.txt",sep="\t")
data_input<-overall_sim %>% dplyr::select(Category,trait=combined,Gene=symbol)%>%unique()
source("multi-circle_function.R")
data_input$ID <- 1

index_level <- c("Category","trait","Gene")
nodes_data_input <- gather_graph_node(data_input,index=index_level,root="eQTL")
nodes_data_input$trait <- nodes_data_input$node.branch
head(nodes_data_input)

edges_data_input <- gather_graph_edge(data_input,index=index_level, root="eQTL")
edges_data_input$trait <- stringr::str_split_i(edges_data_input$from, "/",1)
head(edges_data_input)

graph_data_input <- tbl_graph(nodes_data_input,edges_data_input)

my_col<-c(c(
  "Quantitative_trait" = "#2F4F4F",
  "Circulatory_system" = "#487c51",
  "Dermatologic" = "#7690a4",
  "Digestive" = "#f0d795",
  "Endocrine_metabolic" = "#4682B4",
  "Genitourinary" = "#B0C4DE",
  "Infectious_diseases" = "#9e4832",
  "Mental_disorders" = "#7c776b",
  "Musculoskeletal" = "#DB7093",
  "Neoplasms" = "#7371a3",
  "Neurological" = "#00008B",
  "Respiratory" = "#5192c1",
  "Sense_organs" = "#c4598a",
  "Symptoms" = "#2F4F4F",
  "eQTL" = "#9ac294",
  "sQTL" = "#7b86a7",
  "eQTL,sQTL" = "#bc9cc1", Hematopoietic ="#00bfc4"
))

gm <- ggraph(graph_data_input,layout = 'dendrogram', circular = TRUE)+
  geom_edge_diagonal(aes(color=trait),
                     alpha=1/4,
                     show.legend = F) +
  geom_node_point(aes(size=node.size,
                      color=trait),
                  alpha=1/3,
                  show.legend = T,
  ) +
  guides(size ="none") + 
  coord_fixed() + 
  theme(legend.position = "right",
        panel.background = element_rect(fill = NA, color = NA),
        plot.background = element_rect(fill = NA, color = NA))+
  scale_size(range = c(1,10))+
  scale_color_manual(values = my_col)+        
  ggraph::scale_edge_color_manual(values = my_col)

gm


gene_dat <- filter(gm$data, node.level=="Gene")
gene_dat$node <- gene_dat$node.name
gene_dat%<>%left_join(overall_sim%>%dplyr::select(node,color)%>%unique(),by="node")

gm1<-gm +
  geom_node_text(
    aes(
      x = 1.0175 * x, 
      y = 1.0175 * y,
      label = node.short_name,
      angle = -((-node_angle(x, y) + 90) %% 180) + 90),
    color = gene_dat$color,
    fontface="bold",
    size = 1.55,
    hjust = 'outward',
    data =gene_dat)
gm1



trait_dat <- filter(gm$data, node.level=="trait")
trait_dat$node.short_name<-gsub("_"," ",trait_dat$node.short_name)

gm2 <- gm1+
  geom_node_text(
    aes(x = 1.0175 * x,
        y = 1.0175 * y,
        label=node.short_name,
        angle = -((-node_angle(x, y) + 90) %% 180) + 90),
    color="black",
    size=1.5,
    hjust = 'outward',
    vjust=-0.8,
    family="sans", # 等价于Arial
    data = trait_dat
  )

gm2

gm3 <- gm2 +
  geom_node_text(
    aes(label=gsub("_"," ",node.short_name),
        angle = -((-node_angle(x, y) + 90) %% 180) + 90,
        color=trait),
    fontface="bold",
    show.legend = F,
    size=2.5,
    family="sans",
    data = filter(gm$data, node.level=="Category")
  )

gm3
