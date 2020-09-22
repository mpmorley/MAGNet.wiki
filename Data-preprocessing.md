Step 1 of MAGNet is to git clone the MAGNet directory and download the [count file](https://www.dropbox.com/s/i5dthgl5c5ij5gd/Counts.csv?dl=0) into the directory. MAGNet is written in R, so install the newest version of [R](https://cran.r-project.org/doc/manuals/r-release/R-admin.html) and [Rstudio](https://rstudio.com/products/rstudio/download) according to their webpage.
    
In bash:
    
    git clone https://github.com/mpmorley/MAGNet
    cd ~/MAGNet

In R, install the following packages and load the packages into the working directory.
    
    setwd('~/MAGNet')
    library(dplyr)
    library(readr)
    library(ExpressExtras)    
    library(sva)
    library(limma)
    library(edgeR)
    library(DESeq2)

Read in the count file and the phenotype file using the main script [DiffExpressionAnalysis.R](https://github.com/mpmorley/MAGNet/blob/master/bin/DiffExpressionAnalysis.R).
    
    exprs = read_csv('https://www.dropbox.com/s/i5dthgl5c5ij5gd/Counts.csv?dl=0)
    pData <- read_csv('phenoData.csv') %>% arrange(sample_name)

Step 2 is to annotate the genes by ENSEMBL ID.

    genenames <- GeneAnnotate(as.character(rownames(exprs)),organism = "human")
    rownames(genenames)=genenames$ENSEMBL

Step 3 is to create a DGEList object from the table of read counts by incorporating the gene length information for FPKM normalization, compute
counts per million (CPM), and filter out the genes with a low number of counts, only keeping the genes that have expressions in &gt;80% of samples.
    
    len= fread("GeneLengths.txt")
    genes= left_join(genenames, len, by="ENSEMBL")    
    dge <- DGEList(counts=exprs[rownames(exprs) %in% genenames$ENSEMBL,], genes=genes)
    cpms = cpm(dge)
    keep = rowSums(cpms>0) >=.8*dim(dge)[2]
    cpms = cpms[keep,]
        
Step 4 is to normalize and calculate the Fragments Per Kilobase of transcript per Million mapped reads (FPKM) by edgeR.

    FPKM = FPKM[keep,]
    FPKM <- calcNormFactors(FPKM) 
    FPKM <- rpkm(FPKM) 
