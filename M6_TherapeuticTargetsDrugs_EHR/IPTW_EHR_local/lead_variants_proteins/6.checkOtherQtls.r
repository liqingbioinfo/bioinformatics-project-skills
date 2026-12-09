library(xQTLbiolinks)
library(data.table)
library(stringr)
#tissueSiteDetailGTExv8

genes=unique(fread("/work/long_lab/qli/Proteomics/Manuscript_Figures_Tables/Fig5/Fig5.csv")$Protein)
tsList=c("Breast - Mammary Tissue","Colon - Transverse","Lung","Ovary","Pancreas","Prostate","Whole Blood")

#for(ts in tsList){
#	sqtlAssos<-xQTLdownload_sqtlAllAsso(genes=genes, geneType = "geneSymbol",  tissue=ts)
#	sqtls_file <- paste0('/work/long_lab/qli/Proteomics/Manuscript_Figures_Tables/Fig5/sQTL.',ts,'.csv')
#	fwrite(sqtlAssos,sqtls_file)
#	aqtlAssos <- xQTLdownload_xqtlAllAsso(genes=genes, tissue=ts)
#	aqtls_file <- paste0('/work/long_lab/qli/Proteomics/Manuscript_Figures_Tables/Fig5/aQTL.',ts,'.csv')
#	fwrite(aqtlAssos,aqtls_file)	
#}

for(ts in tsList){
	df <- data.frame(Date=as.Date(character()),File=character(), User=character(), stringsAsFactors=FALSE) 
	for(gene in genes){
		eqtlAssos <- xQTLdownload_eqtlAllAsso(gene=gene, tissueLabel=ts)
		df=rbind(df,eqtlAssos)}
	eqtls_file <- paste0('/work/long_lab/qli/Proteomics/Manuscript_Figures_Tables/Fig5/eQTL.',ts,'.csv')
	fwrite(df,eqtls_file)
}
