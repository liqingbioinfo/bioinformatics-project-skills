#BiocManager::install("biomaRt")
library(data.table)
library(KEGGREST)
library(stringr)
listDatabases()
library(biomaRt)

##https://blog.csdn.net/leo12354/article/details/106555134
##https://www.cnblogs.com/chenwenyan/p/15064848.html 
#listMarts() 
#biomart                version
#1 ENSEMBL_MART_ENSEMBL      Ensembl Genes 105
#2   ENSEMBL_MART_MOUSE      Mouse strains 105
#3     ENSEMBL_MART_SNP  Ensembl Variation 105
#4 ENSEMBL_MART_FUNCGEN Ensembl Regulation 105
#my_mart=useMart("ENSEMBL_MART_ENSEMBL")
#datasets=listDatasets(my_mart)
#View(datasets)
#listFilters(mart)
#listAttributes(mart)
ensembl=useMart("ENSEMBL_MART_ENSEMBL")

ensembl_hsa = useDataset("hsapiens_gene_ensembl",mart=ensembl)

pathways <- keggLink("pathway", "hsa")

unique_pathways <- unique(pathways)

pathways <- data.table(PathwayID = character(),
                       PathwayClass = character(),
                       PathwayName = character(),
                       All_Genes = character())

for(i in 1:length(unique_pathways)){
  query <- keggGet(unique_pathways[i])
  
  print(paste0("Working on ", query[[1]]$NAME))
  
  genes <- query[[1]]$GENE
  if(is.null(genes))next
  
  gene_names <- genes[seq(2, length(genes), 2)]
  gene_names <- str_split(gene_names, ";", simplify = TRUE)[,1]
  
  #gene_names_ensembl<-getBM(attributes=c("ensembl_gene_id","hgnc_id","hgnc_symbol"),filters="hgnc_symbol",value=gene_names,mart=ensembl_hsa)
  
  pathways <- rbindlist(list(pathways, data.table(PathwayID = query[[1]]$ENTRY,
                                                  PathwayClass = query[[1]]$CLASS,
                                                  PathwayName = query[[1]]$NAME,
                                                  All_Genes = paste0(gene_names, collapse = ";"))))
}

fwrite(pathways, "Pathways.csv")