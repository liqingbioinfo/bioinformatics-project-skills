library(data.table)
library(ggpubr)
library(ggraph)
library(tidygraph)
library(stringr)
library(grid)
library(patchwork)

all_data <- fread("SCOPE_Network_Data.csv")

pathway <- "hsa03420"

plot_data <- all_data[all_data$`KEGG GeneSet` == pathway,]

gene_level <- fread("SCOPE_Gene_Level.csv")
gene_level <- unique(gene_level[, c("Cancer", "Core Gene", "adj.P.Val_Core")])

plot_data <- merge(plot_data, gene_level)

diff_genes <- nrow(unique(plot_data[adj.P.Val_Core<0.05, "Cancer"]))
n_diff_genes <- nrow(unique(plot_data[adj.P.Val_Core>0.05, "Cancer"]))

max_plots <- max(diff_genes, n_diff_genes) +1

plot_collection <- list()
curr_index <- 1

for(c in unique(plot_data$Cancer)){
  g <- unique(plot_data$`Core Gene`[plot_data$Cancer == c & plot_data$adj.P.Val_Core<0.05])[1]
  if(is.na(g))next
  for(t in c("Tumor", "Normal")){
    curr_plot_data <- plot_data[Cancer == c & `Core Gene` == g,]
    
    curr_nodes_data <- unique(curr_plot_data[, c("Cancer", "Core Gene Name", "Secondary Gene")])
    curr_nodes_data <- melt(curr_nodes_data, id.vars = "Cancer", variable.name = "type", value.name = "name")
    curr_nodes_data$type <- str_split(curr_nodes_data$type, pattern = " ", simplify = TRUE)[,1]
    curr_nodes_data <- unique(curr_nodes_data)
    curr_nodes_data <- setcolorder(curr_nodes_data, c("name", "type", "Cancer"))
    curr_nodes_data$scale <- ifelse(curr_nodes_data$type == "Core", 10, 2)
    
    if(t == "Tumor"){
      curr_edges <- curr_plot_data[, c("Core Gene Name", "Secondary Gene", "Tumor Correlation")]
    }else if(t == "Normal"){
      curr_edges <- curr_plot_data[, c("Core Gene Name", "Secondary Gene", "Normal Correlation")]
    }
    
    colnames(curr_edges) <- c("from", "to", "corr")
    
    curr_graph <- tbl_graph(nodes = curr_nodes_data, edges = curr_edges)
    
    p <- ggraph(curr_graph, layout = "star") +
      geom_edge_link(aes(colour = corr), edge_width = 0.5, show.legend = c(colour = TRUE, edge_width = FALSE))+
      # scale_edge_colour_gradientn(colours = c("red", "white","blue"),
      #                             breaks = c(-1,0,1), limits=c(-1,1),
      #                             guide = "edge_colourbar")+
      scale_edge_colour_gradient2(
        limits = c(-1,1),
        low = "red",
        mid = "white",
        high = "blue",
        guide = "edge_colourbar",
      ) +
      xlim(-1.2, 1.2) + 
      ylim(-1.2, 1.2) +
      geom_node_point(aes(colour = type, size = scale), show.legend = FALSE) +
      scale_color_manual(values = c("Core" = "skyblue", "Secondary" = "grey")) +
      geom_node_text(aes(label=name, 
                         filter = type=="Core", 
                         fontface = "bold"),
                     size = 9/.pt,
                     show.legend = FALSE) + 
      coord_cartesian(clip = "off") +
      theme_void() +
      theme(text = element_text(size = 9),
            legend.title = element_blank(),
            legend.text = element_text(size = 6),
            legend.title.align = 0.5,
            legend.key.height= unit(0.5, 'cm'),
            legend.key.width= unit(0.5, 'cm'),
            plot.margin = margin(t = 0, r = -1, b = 0, l = -1, unit = "cm"),
            panel.spacing = unit(-1, units = "cm"))
    
    if(curr_index == 1){
      p <- p + annotation_custom(grob = textGrob(label = "Tumor", 
                                                 hjust = "center",
                                                 rot = 90,
                                                 gp = gpar(cex = 0.9)),
                                 xmax = -3)
    }
    
    if(curr_index == 2){
      p <- p + annotation_custom(grob = textGrob(label = "Normal", 
                                                 hjust = "center",
                                                 rot = 90,
                                                 gp = gpar(cex = 0.9)),
                                 xmax = -3)
    }
    
    if(curr_index%%3 == 1){
      p <- p + ggtitle(c) +
        theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5))
    }
    
    plot_collection[[curr_index]] <- p
    curr_index <- curr_index + 1
  }
  
  curr_plot_data <- plot_data[Cancer == c & `Core Gene` == g,]
  
  tests <- c()
  tmpx <- curr_plot_data$`Tumor Correlation`
  tmpy <- curr_plot_data$`Normal Correlation`
  tests <- data.table(Cancer = c,
                      group1 = "Tumor",
                      group2 = "Normal",
                      p = signif(ks.test(tmpx, tmpy)$p.value, 3))
  
  boxplot_data <- melt(curr_plot_data[, ], id.vars = c("Secondary Gene"), measure.vars = c("Tumor Correlation", "Normal Correlation"))
  colnames(boxplot_data)[2:3] <- c("Tissue", "Correlation")
  boxplot_data$Tissue <- str_remove(boxplot_data$Tissue, " Correlation")
  
  bxplot <- ggboxplot(boxplot_data, x = "Tissue", y = "Correlation", color = "Tissue",
                      xlab = FALSE, legend = "right", ggtheme = theme_light(),
                      legend.title = "",
                      legend.position = "none",
                      palette = "npg",
                      order = c("Tumor", "Normal"),
                      size = 0.2) +
    stat_pvalue_manual(tests,
                       label.size = 3,
                       y.position = 1.0,
                       label = "p = {p}") +
    scale_y_continuous(limits = c(-1, 1.2)) +
    theme(legend.position = "none")
  
  if(curr_index != 3){
    bxplot <- bxplot + theme(axis.text.y = element_blank(),
                             axis.title.y = element_blank())
  }
  
  plot_collection[[curr_index]] <- bxplot
  curr_index <- curr_index + 1
  
}

for(k in curr_index:((max_plots*3))){
  plot_collection[[k]] <- plot_spacer()
}

plot_collection[[(max_plots*3)-1]] <- guide_area()

pdiff <- wrap_plots(plot_collection, nrow = 3, byrow = FALSE, guides = "collect",
                    widths = c(rep(10, max_plots-1), 2))

plot_collection <- list()
curr_index <- 1

for(c in unique(plot_data$Cancer)){
  g <- unique(plot_data$`Core Gene`[plot_data$Cancer == c & plot_data$adj.P.Val_Core>0.05])[1]
  if(is.na(g))next
  for(t in c("Tumor", "Normal")){
    curr_plot_data <- plot_data[Cancer == c & `Core Gene` == g,]
    
    curr_nodes_data <- unique(curr_plot_data[, c("Cancer", "Core Gene Name", "Secondary Gene")])
    curr_nodes_data <- melt(curr_nodes_data, id.vars = "Cancer", variable.name = "type", value.name = "name")
    curr_nodes_data$type <- str_split(curr_nodes_data$type, pattern = " ", simplify = TRUE)[,1]
    curr_nodes_data <- unique(curr_nodes_data)
    curr_nodes_data <- setcolorder(curr_nodes_data, c("name", "type", "Cancer"))
    curr_nodes_data$scale <- ifelse(curr_nodes_data$type == "Core", 10, 2)
    
    if(t == "Tumor"){
      curr_edges <- curr_plot_data[, c("Core Gene Name", "Secondary Gene", "Tumor Correlation")]
    }else if(t == "Normal"){
      curr_edges <- curr_plot_data[, c("Core Gene Name", "Secondary Gene", "Normal Correlation")]
    }
    
    colnames(curr_edges) <- c("from", "to", "corr")
    
    curr_graph <- tbl_graph(nodes = curr_nodes_data, edges = curr_edges)
    
    p <- ggraph(curr_graph, layout = "star") +
      geom_edge_link(aes(colour = corr), edge_width = 0.5, show.legend = c(colour = TRUE, edge_width = FALSE))+
      # scale_edge_colour_gradientn(colours = c("red", "white","blue"),
      #                             breaks = c(-1,0,1), limits=c(-1,1),
      #                             guide = "edge_colourbar")+
      scale_edge_colour_gradient2(
        limits = c(-1,1),
        low = "red",
        mid = "white",
        high = "blue",
        guide = "edge_colourbar",
      ) +
      xlim(-1.2, 1.2) + 
      ylim(-1.2, 1.2) +
      geom_node_point(aes(colour = type, size = scale), show.legend = FALSE) +
      scale_color_manual(values = c("Core" = "skyblue", "Secondary" = "grey")) +
      geom_node_text(aes(label=name, 
                         filter = type=="Core", 
                         fontface = "bold"),
                     size = 9/.pt,
                     show.legend = FALSE) + 
      coord_cartesian(clip = "off") +
      theme_void() +
      theme(text = element_text(size = 9),
            legend.title = element_blank(),
            legend.text = element_text(size = 6),
            legend.title.align = 0.5,
            legend.key.height= unit(0.5, 'cm'),
            legend.key.width= unit(0.5, 'cm'),
            plot.margin = margin(t = 0, r = -1, b = 0, l = -1, unit = "cm"),
            panel.spacing = unit(-1, units = "cm"))
    
    if(curr_index == 1){
      p <- p + annotation_custom(grob = textGrob(label = "Tumor", 
                                                 hjust = "center",
                                                 rot = 90,
                                                 gp = gpar(cex = 0.9)),
                                 xmax = -3)
    }
    
    if(curr_index == 2){
      p <- p + annotation_custom(grob = textGrob(label = "Normal", 
                                                 hjust = "center",
                                                 rot = 90,
                                                 gp = gpar(cex = 0.9)),
                                 xmax = -3)
    }
    
    if(curr_index%%3 == 1){
      p <- p + ggtitle(c) +
        theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5))
    }
    
    plot_collection[[curr_index]] <- p
    curr_index <- curr_index + 1
  }
  
  curr_plot_data <- plot_data[Cancer == c & `Core Gene` == g,]
  
  tests <- c()
  tmpx <- curr_plot_data$`Tumor Correlation`
  tmpy <- curr_plot_data$`Normal Correlation`
  tests <- data.table(Cancer = c,
                      group1 = "Tumor",
                      group2 = "Normal",
                      p = signif(ks.test(tmpx, tmpy)$p.value, 3))
  
  boxplot_data <- melt(curr_plot_data[, ], id.vars = c("Secondary Gene"), measure.vars = c("Tumor Correlation", "Normal Correlation"))
  colnames(boxplot_data)[2:3] <- c("Tissue", "Correlation")
  boxplot_data$Tissue <- str_remove(boxplot_data$Tissue, " Correlation")
  
  bxplot <- ggboxplot(boxplot_data, x = "Tissue", y = "Correlation", color = "Tissue",
                      xlab = FALSE, legend = "right", ggtheme = theme_light(),
                      legend.title = "",
                      legend.position = "none",
                      palette = "npg",
                      order = c("Tumor", "Normal"),
                      size = 0.2) +
    stat_pvalue_manual(tests,
                       label.size = 3,
                       y.position = 1.0,
                       label = "p = {p}") +
    scale_y_continuous(limits = c(-1.0, 1.2)) +
    theme(legend.position = "none")
  
  if(curr_index != 3){
    bxplot <- bxplot + theme(axis.text.y = element_blank(),
                             axis.title.y = element_blank())
  }
  
  plot_collection[[curr_index]] <- bxplot
  curr_index <- curr_index + 1
  
}

for(k in curr_index:((max_plots*3))){
  plot_collection[[k]] <- plot_spacer()
}

plot_collection[[(max_plots*3)-1]] <- guide_area()

ndiff <- wrap_plots(plot_collection, nrow = 3, byrow = FALSE, guides = "collect",
                    widths = c(rep(10, max_plots-1), 2))

layout <- "
A
B
"

p <- wrap_elements(pdiff) + wrap_elements(ndiff) +
  plot_annotation(tag_levels = 'A') +
  plot_layout(design = layout, guides = "collect") &
  theme_light() &
  theme(text = element_text(size = 9),
        legend.title.align = 0.5,
        panel.spacing = unit(0.2, "cm"),
        strip.text.x = element_text(margin = margin(1, 0, 1, 0)),
        plot.margin = margin(t = 0.1, r = 0.1, b = 0.1, l = 0.1, unit = "cm"),
        plot.tag = element_text(size = 9, face = "bold"))

plot_width = 3*(max_plots-1) + 3

ggsave("Plots/PaperFigures/Figure4.pdf", p, device = "pdf", width = plot_width, height = 21, dpi = 1000, units = c("cm"))
ggsave("Plots/PaperFigures/Figure4.png", p, device = "png", width = plot_width, height = 21, dpi = 1000, units = c("cm"))
ggsave("Plots/PaperFigures/Figure4.svg", p, device = "svg", width = plot_width, height = 21, dpi = 1000, units = c("cm"))