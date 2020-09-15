The first step of MAGnet is to load the raw count file
(subread\_counts\_allgood.RDS) and phenotype file (phenoData.csv) into
R. The phenotype includes the basic sample information of age, race,
etiology, weight, height, lv\_mass, LVEF, and etc.

    cts.dedup= readRDS('~/dsdata/RNAseq/data/subread_counts_allgood.RDS')
    pData <- read_csv('~/dsdata/RNAseq/data/phenoData.csv') %>% arrange(sample_name)

The second step is to annotate the genes by ENSEMBL ID.

    genenames <- GeneAnnotate(as.character(rownames(exprs)),organism = "human")
    rownames(genenames)=genenames$ENSEMBL

The third step is to create a DGEList object from the table of counts,
compute counts per million (CPM), and filter out the genes with low
number of counts.

    dge <- DGEList(counts=exprs[rownames(exprs) %in% genenames$ENSEMBL,], genes=genenames)
    cpms = cpm(dge)

Including Plots
---------------

You can also embed plots, for example:

![](data_preprocessing_files/figure-markdown_strict/pressure-1.png)

Note that the `echo = FALSE` parameter was added to the code chunk to
prevent printing of the R code that generated the plot.
