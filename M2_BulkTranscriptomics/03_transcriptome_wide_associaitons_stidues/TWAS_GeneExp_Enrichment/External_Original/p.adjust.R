## line for magit test ##
args <- commandArgs(trailingOnly=T)
input <- args[1]
output <- paste0(input,"_Padjusted")
g <- read.table(input,header=F,stringsAsFactors=F,sep="\t")
y1 <- p.adjust(g$V5,method="bonferroni")
y2 <- p.adjust(g$V5,method="BH")
g2 <- as.data.frame(cbind(g,y1,y2))
write.table(g2,output,quote=F,row.names=F,sep="\t")

