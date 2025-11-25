library(GSEABase)
library(GSVA)
library(dplyr)
library(tibble)
geneset<-read.table("geneset.txt",sep="\t",header=TRUE)
a <- geneset
set <- colnames(a)
l <- list()
for (i in set) {
  x <- as.character(a[,i])
  x <- x[nchar(x)!=0]
  x <- as.character(x)
  l[[i]] <-x
}
View(l)
dat<-read.table("TCGA_EOCRC.txt",sep="\t",header=TRUE)
View(dat)
rownames(dat)=dat[,1]
View(dat)
dat=dat[,-1]
View(dat)
str(dat[,1])
dat=as.matrix(dat)
View(dat)
ssgsea<- gsva(dat, l, method='ssgsea',kcdf='Gaussian',abs.ranking=TRUE)
write.csv(ssgsea,file="TCGA_EOCRC_KEGG_PATHWAY_Score.csv")
