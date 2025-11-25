
library(ConsensusTME)
bulkExpMatrix <- as.matrix(read.delim("TCGA_EOCRC.txt", row.names = 1))
results <- ConsensusTME::consensusTMEAnalysis(bulkExpMatrix, cancer = "COAD", statMethod = "ssgsea")
write.csv(results, "TCGA_Average_infiltration(ConsensusTME).csv")

