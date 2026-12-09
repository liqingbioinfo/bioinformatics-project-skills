library(sqldf)

args <- commandArgs(trailingOnly=T)
model_prefix <- as.character(args[1])

R2 <- paste0(model_prefix, "_models.csv")
Weight <- paste0(model_prefix, "_weights.csv")
dbfile <- paste0(model_prefix, ".db")

db <- dbConnect(SQLite(), dbname= dbfile)
dbWriteTable(conn = db, name = "extra", value = R2, row.names = FALSE, header = TRUE)
dbWriteTable(conn = db, name = "weights", value = Weight,row.names = FALSE, header = TRUE)


# file_path="/work/long_lab/qli/postdoc/MethExpr/sample_data/DGN-WB_0.5.db"
# query <- "SELECT name FROM sqlite_master WHERE type='table';"
# table_names <- sqldf(query, dbname = file_path)

# extra_data <- read.csv.sql(file_path, "SELECT * FROM extra", dbname = file_path)
# #gene genename pred.perf.R2 n.snps.in.model pred.perf.pval pred.perf.qval

# weights_data <- read.csv.sql(file_path, "SELECT * FROM weights", dbname = file_path)
# #rsid  gene      weight ref_allele eff_allele



file_path="/work/long_lab/qli/postdoc/MethExpr/Expr_CRC_ASIAN/TFTWAS_RES/perCT/CRC_ASIAN_ABS.db"
query <- "SELECT name FROM sqlite_master WHERE type='table';"
table_names <- sqldf(query, dbname = file_path)

extra_data <- read.csv.sql(file_path, "SELECT * FROM extra", dbname = file_path)
# gene genename pred.perf.R2 n.snps.in.model pred.perf.pval pred.perf.qval

weights_data <- read.csv.sql(file_path, "SELECT * FROM weights", dbname = file_path)
# rsid  gene  weight ref_allele eff_allele