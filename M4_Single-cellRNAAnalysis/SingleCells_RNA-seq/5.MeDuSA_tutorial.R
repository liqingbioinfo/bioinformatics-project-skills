###hPSC: Ref_doc: https://leonsong1995.github.io/MeDuSA/documentation/05_hPSC_Example.html

library('data.table')
library(MeDuSA)

# Load the example bulk RNA-seq data
bulk = readRDS("./hPSC/hPSC_bulk.rds")

# Load the example scRNA-seq data
sce = readRDS("./hPSC/hPSC_sce.rds")
class(sce)

sce@assays$RNA@counts[1:3,1:3]

sce$cell_trajectory[1:3]

sce$cell_type[1:3]


MeDuSA_obj = MeDuSA(bulk,sce,
                  select.ct = 'embry',markerGene = NULL,span = 0.35,
		  resolution = 50,smooth = TRUE,fractional = TRUE,ncpu = 4)	
		  
fwrite(MeDuSA_obj@Estimation$cell_state_abundance, file='MeDuSA_tutorial_Estimation$cell_state_abundance.csv')


####Monocytes
# Load the example bulk RNA-seq data
bulk = readRDS("./monocytes/Monocytes/Monocytes_bulk.rds")

sce = readRDS("./monocytes/Monocytes/Monocytes_sce.rds")

MeDuSA_obj = MeDuSA(bulk,sce,
                  select.ct = 'mon',markerGene = NULL,span = 0.35,
		  resolution = 1,smooth = TRUE,fractional = TRUE,ncpu = 4)

# Load the covariates data
sce_otherCT = readRDS("./monocytes/Monocytes/Monocytes_OtherCell.rds")
cov_otherCT = Seurat::AverageExpression(object = sce_otherCT,group.by = 'cell_type',assays ='RNA',slot='counts')$RNA
remove(sce_otherCT)

# To input the covariates matrix into MeDuSA, users can specify the parameter of fixCov. 
MeDuSA_obj = MeDuSA(bulk,sce,fixCov = cov_otherCT,
		    select.ct = 'mon',markerGene = NULL,span = 0.35,method = "wilcox",
		    resolution = 1,smooth = TRUE,fractional = TRUE,ncpu = 4)	

