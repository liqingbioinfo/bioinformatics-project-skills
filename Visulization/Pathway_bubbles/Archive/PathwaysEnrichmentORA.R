library(data.table)
#library(DESeq2)
#library(dplyr)
#library(ggplot2)
#library(pheatmap)
#library(RColorBrewer)
library(WebGestaltR)

# expr_data <- fread("TCGA_BRCA_TPM_Regression.csv")
# expr_data <- as.data.frame(expr_data)
# rownames(expr_data) <- expr_data$V1
# expr_data$V1 <- NULL

# #expr_data <- expr_data[expr_data$phen!="Metastatic",]
# expr_data$phen <- ifelse(expr_data$phen == "Primary Tumor", "Primary_Tumor", "Solid_Tissue_Normal")

# sample_info <- data.frame(sample_name = rownames(expr_data),
                          # phen = expr_data$phen)
# print(dim(sample_info)) #1152

# count_data <- as.data.frame(fread("TCGA_BRCA_count_T.csv"))
# rownames(count_data) <- count_data$V1
# count_data$V1 <- NULL

# #count_data <- count_data[count_data$phen!="Metastatic",]
# count_data <- count_data[,colnames(count_data) %in% sample_info$sample_name]
# print(dim(count_data)) #1159 56066

# dds <- DESeqDataSetFromMatrix(countData = count_data,
                                 # colData = sample_info,
                                 # design = ~ phen)

# #Filtering
# keep <- rowSums(counts(dds)) > 1
# dds <- dds[keep,]
# nrow(dds)

# #VSD Transformation
# vsd <- vst(dds, blind = FALSE)
# #head(assay(vsd), 3)

# dds <- estimateSizeFactors(dds)

# df <- bind_rows(
  # as_data_frame(log2(counts(dds, normalized=TRUE)[, 1:2]+1)) %>%
    # mutate(transformation = "log2(x + 1)"),
  # as_data_frame(assay(vsd)[, 1:2]) %>% mutate(transformation = "vst"))

# colnames(df)[1:2] <- c("x", "y")  

# lvls <- c("log2(x + 1)", "vst")

# df$transformation <- factor(df$transformation, levels=lvls)

# # ggplot(df, aes(x = x, y = y)) + geom_hex(bins = 80) +
# #   coord_fixed() + facet_grid( . ~ transformation)  

# sampleDists <- dist(t(assay(vsd)))
# sampleDists

# sampleDistMatrix <- as.matrix( sampleDists )
# rownames(sampleDistMatrix) <- paste( vsd$dex, vsd$cell, sep = " - " )
# colnames(sampleDistMatrix) <- NULL
# colors <- colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)
# # pheatmap(sampleDistMatrix,
# #          clustering_distance_rows = sampleDists,
# #          clustering_distance_cols = sampleDists,
# #          col = colors)


# dds <- DESeq(dds)

# res <- results(dds,alpha=0.05) #alpha default is 0.1

# selected_res <- res[!is.na(res$padj),]
# selected_res <- selected_res[selected_res$padj < 0.05,]

# fwrite(as.data.frame(selected_res), "SelectedRes.csv", row.names = TRUE)

###DiffEx  #BRCA, COAD, KIRC, LUAD, PRAD, THCA
tumor = "BRCA"
setwd(paste0("E:/PHD/Projects/AE/Sharpy_XAI/ALL_Pathway_Genes_results_202212/ALL_Pathways/",tumor,"/KEGG_ORA/DiffEx"))
selected_res <- as.data.frame(fread(paste0("TCGA_", tumor, "_SelectedRes.csv")))
##If enrichMethod is ORA or NTA, interestGene should be an R vector object containing the interesting gene list.
##If enrichMethod is GSEA, interestGene should be an R data.frame object containing two columns: the gene list and the corresponding scores.
enrichment_results <- WebGestaltR(interestGene = c(selected_res$V1),
                                  enrichMethod = "ORA",
                                  organism = "hsapiens",
                                  enrichDatabase="pathway_KEGG",
                                  interestGeneType="ensembl_gene_id", referenceSet = "genome",
                                  referenceGeneType = "ensembl_gene_id", isOutput = TRUE,
                                  projectName = paste0(tumor,"_DiffExprORA"))
out_file_name = paste0(tumor,"_DiffExprAllORA.csv")
fwrite(as.data.frame(enrichment_results), out_file_name, row.names = TRUE)


###EAE4Exp ##Note, we wait for other 5 cancers pathway AE to be finished to complete this part! We also need AE inputs to get critical genes!
setwd(paste0("E:/PHD/Projects/AE/Sharpy_XAI/ALL_Pathway_Genes_results_202212/ALL_Pathways/",tumor,"/KEGG_ORA/XAE4Exp"))
selected_res <- read.table(paste0(tumor, "_sum_SHAP_times_R2_genes_ab0_XAE4Exp.txt"))
#If enrichMethod is ORA or NTA, interestGene should be an R vector object containing the interesting gene list. 
#If enrichMethod is GSEA, interestGene should be an R data.frame object containing two columns: the gene list and the corresponding scores (-log2FC or others).
projectName = paste0(tumor,"_XAE4ExpORA")
enrichment_results <- WebGestaltR(interestGene = c(selected_res$V1),
								enrichMethod = "ORA",
								organism = "hsapiens", 
								enrichDatabase="pathway_KEGG",
								interestGeneType="ensembl_gene_id", referenceSet = "genome",
								referenceGeneType = "ensembl_gene_id", isOutput = TRUE,
								projectName = projectName)
out_file_name = paste0(tumor,"_XAE4ExpORA.csv")
fwrite(as.data.frame(enrichment_results), out_file_name, row.names = TRUE)



###DiffCoEx
#tumor = "BRCA"
#setwd(paste0("E:/PHD/Projects/AE/Sharpy_XAI/ALL_Pathway_Genes_results_202212/ALL_Pathways/",tumor,"/KEGG_ORA/DiffCoEx/modules_7"))
#colors_BRCA = c("blue","purple","turquoise") #leave out "grey"
#colors = colors_BRCA


#tumor = "COAD"
#setwd(paste0("E:/PHD/Projects/AE/Sharpy_XAI/ALL_Pathway_Genes_results_202212/ALL_Pathways/",tumor,"/KEGG_ORA/DiffCoEx/modules_8"))
#colors_COAD = c("sienna2", "moccasin", "orangered", "navajowhite1", "indianred2", 
#                "antiquewhite2", "lightpink1", "coral", "blue3", "antiquewhite4", "lightsteelblue1", "darkslateblue", "lightsteelblue", "bisque4") 
#"grey","tomato", "darkolivegreen2","lightpink2",
#colors = colors_COAD


#tumor = "KIRC"
#setwd(paste0("E:/PHD/Projects/AE/Sharpy_XAI/ALL_Pathway_Genes_results_202212/ALL_Pathways/",tumor,"/KEGG_ORA/DiffCoEx/modules_7"))
#colors_KIRC=c("black","darkorange","greenyellow","grey60","lightcyan","lightgreen","lightyellow","magenta",
#              "midnightblue","paleturquoise","pink","purple","skyblue3","skyblue","steelblue","white","yellowgreen","yellow")
#colors = colors_KIRC

#tumor = "LUAD"
#setwd(paste0("E:/PHD/Projects/AE/Sharpy_XAI/ALL_Pathway_Genes_results_202212/ALL_Pathways/",tumor,"/KEGG_ORA/DiffCoEx/modules_7"))
#colors_LUAD=c("aliceblue","blue2","brown1","chocolate3","cornflowerblue","darkseagreen1","darkseagreen4","floralwhite",
#"green3","greenyellow","grey60","lavenderblush1","lightsteelblue1","lightyellow","magenta3","magenta4","mediumorchid4","mediumorchid","navajowhite"
#,"pink2","pink3","slateblue","tan2","whitesmoke") #"blue1","paleturquoise4","palevioletred1","slateblue1"
#colors = colors_LUAD

#tumor = "PRAD"
#setwd(paste0("E:/PHD/Projects/AE/Sharpy_XAI/ALL_Pathway_Genes_results_202212/ALL_Pathways/",tumor,"/KEGG_ORA/DiffCoEx/modules_8"))
#colors_PRAD=c("black","blue","grey60","tan") #"cyan","lightyellow"
#colors = colors_PRAD

tumor = "THCA"
setwd(paste0("E:/PHD/Projects/AE/Sharpy_XAI/ALL_Pathway_Genes_results_202212/ALL_Pathways/",tumor,"/KEGG_ORA/DiffCoEx/modules_5"))
colors_THCA=c("brown","darkgrey","darkmagenta","darkorange","darkred","darkseagreen4","darkslateblue","darkturquoise","darkviolet","green","greenyellow",
              "magenta","orangered3","palevioletred3","plum","thistle2") 
#"antiquewhite4","bisque4","blue2","brown2","coral1","coral2","darkolivegreen4","darkorange2","firebrick4","honeydew1","indianred4","ivory","lavenderblush3",
#"lightcoral","lightsteelblue1","lightsteelblue","maroon","mediumorchid","mediumpurple2","navajowhite2","orangered4","plum2","plum3","salmon4","sienna3","skyblue1","skyblue2",
#"thistle1","thistle3","thistle","yellow4","yellowgreen"
colors = colors_THCA

all_df = as.data.frame(list("geneSet","description","link","size",	"overlap","expect","enrichmentRatio",	"pValue","FDR","overlapId","userId"))
colnames(all_df) = c("geneSet","description","link","size",	"overlap","expect","enrichmentRatio",	"pValue","FDR","overlapId","userId")

for(i in 1:length(colors)){
  
  selected_res <- read.table(paste0("OutputSpecific_module_", colors[i],".txt"))
  
  #If enrichMethod is ORA or NTA, interestGene should be an R vector object containing the interesting gene list. 
  #If enrichMethod is GSEA, interestGene should be an R data.frame object containing two columns: the gene list and the corresponding scores (-log2FC or others).
  projectName = paste0(colors[i],"_DiffExprORA")
  print(colors[i])
  enrichment_results <- WebGestaltR(interestGene = c(selected_res$V1),
                                    enrichMethod = "ORA",
                                    organism = "hsapiens", 
                                    enrichDatabase="pathway_KEGG",
                                    interestGeneType="ensembl_gene_id", referenceSet = "genome",
                                    referenceGeneType = "ensembl_gene_id", isOutput = TRUE,
                                    projectName = projectName)
  
  out_file_name = paste0(colors[i],"_DiffCoExORA", ".csv")
  color_df = as.data.frame(enrichment_results)
  fwrite(color_df, out_file_name, row.names = TRUE)
  x = rbind(all_df, color_df)
  all_df = x
}

out_file_name = paste0(tumor,"_ALLColorDiffCoExORA.csv")
fwrite(all_df, out_file_name, row.names = TRUE)




###Venn plots for overlapped pathways from 3 methods
set.seed(20221212)
setwd(paste0("E:/PHD/Projects/AE/Sharpy_XAI/ALL_Pathway_Genes_results_202208/ALL_Pathways/",tumor))
XAI4Exp_path = as.data.frame(fread("E:/PHD/Projects/AE/Sharpy_XAI/ALL_Pathway_Genes_results_202208/ALL_Pathways/BRCA/KEGG_ORA/XAE4Exp/BRCA_XAE4ExpORA.csv"))
DiffCoEx_path = as.data.frame(fread("E:/PHD/Projects/AE/Sharpy_XAI/ALL_Pathway_Genes_results_202208/ALL_Pathways/BRCA/KEGG_ORA/DiffCoEx/modules_6/ALL_DiffCoExORA.csv"))
DiffEx_path = as.data.frame(fread("E:/PHD/Projects/AE/Sharpy_XAI/ALL_Pathway_Genes_results_202208/ALL_Pathways/KIRC/KEGG_ORA/DiffEx/DiffExprAllORA.csv"))
x <- list(A = DiffCoEx_path$geneSet,
          B = XAI4Exp_path$geneSet,
          C = DiffEx_path$geneSet)

library("ggVennDiagram")
ggVennDiagram(x,label_alpha=0,label_size=4, edge_size=0.1,category.names=c("DiCoEx","XAE4Exp","DiEx"))+ggplot2::scale_fill_gradient(low="white",high = "red")


