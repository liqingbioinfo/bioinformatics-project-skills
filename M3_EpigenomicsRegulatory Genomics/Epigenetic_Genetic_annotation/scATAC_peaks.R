library(data.table)
library(dplyr)
library(tidyr)
prefix="Adenoma" #["Normal","Serrated","Adenoma"]
# Read the file (you need to provide the filename)
df <- data.frame(fread(paste0(prefix, ".csv")))
# Set rownames (make sure 'Cells' column exists)
rownames(df) <- df$Cells
# Remove col Cells
df <- subset(df, select = -Cells)
# Transpose the data frame
df_t <- t(df)
# Write the data frame (use file name; rownames=TRUE is not valid for fwrite)
write.csv(df_t, paste0(prefix, ".t.csv"), row.names = TRUE)

# Reformat and summarize
library(data.table)
library(dplyr)
library(tidyr)
prefix="Serrated" #["Normal","Serrated","Adenoma"]
df_t <- as.data.frame(fread(paste0(prefix, ".t.csv"), header=TRUE))
rownames(df_t) <- df_t[[1]] 
df_t[[1]] <- NULL 
print(dim(df_t))
# Sum across columns
df_matrix <- as.matrix(sapply(df_t, as.numeric))
df_numeric <- as.data.frame(df_matrix)
df_numeric <- df_numeric %>% mutate(SUM = rowSums(across(where(is.numeric))))
print(dim(df_numeric %>% filter(SUM>0)))
# Get row information  
region_info <- data.frame(rowname = rownames(df_t))
region_info <- region_info %>% separate(rowname, into=c("CHR","START","END"), sep = "[-_.]")
df_numeric<- df_numeric %>% mutate (
CHR=region_info$CHR,
START=region_info$START,
END=region_info$END
)
write.table(df_numeric[, c("CHR", "START", "END", "SUM")], file = paste0(prefix, ".t.peakssum.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)