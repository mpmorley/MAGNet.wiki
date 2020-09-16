Step 1 of MAGnet is to load the raw count file
(subread\_counts\_allgood.RDS) and phenotype file (phenoData.csv) into
R. The phenotype includes the basic sample information of age, race,
etiology, weight, height, lv\_mass, LVEF, and etc.

    cts.dedup= readRDS('~/dsdata/RNAseq/data/subread_counts_allgood.RDS')
    pData <- read_csv('~/dsdata/RNAseq/data/phenoData.csv') %>% arrange(sample_name)

Step 2 is to annotate the genes by ENSEMBL ID.

    genenames <- GeneAnnotate(as.character(rownames(exprs)),organism = "human")
    rownames(genenames)=genenames$ENSEMBL

Step 3 is to create a DGEList object from the table of counts, compute
counts per million (CPM), and filter out the genes with low number of
counts (only keep the genes which have expressions in &gt;80% of
samples).

    dge <- DGEList(counts=exprs[rownames(exprs) %in% genenames$ENSEMBL,], genes=genenames)
    cpms = cpm(dge)
    keep = rowSums(cpms>0) >=.8*dim(dge)[2]

Step 4 is to calculate the FPKM by edgeR (The gene expression normalized
by gene length )

    len= fread("~/dsdata/RNAseq/data/GeneLengths.txt")
    genes= left_join(genenames, len, by="ENSEMBL")
    y <- DGEList(counts=exprs,genes=genes) 
    y=y[keep,]
    y <- calcNormFactors(y) 
    FPKM <- rpkm(y) #FPKM: normalized by gene length and calculated by edgeR

Including Plots
---------------

You can also embed plots, for example:

![](data_preprocessing_files/figure-markdown_strict/pressure-1.png)

Note that the `echo = FALSE` parameter was added to the code chunk to
prevent printing of the R code that generated the plot.