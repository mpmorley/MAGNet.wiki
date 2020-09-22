Step 1 of MAGnet is to make a working directory and download the [count file](https://www.dropbox.com/s/i5dthgl5c5ij5gd/Counts.csv?dl=0), the [phenotype file](https://www.dropbox.com/s/eihem5fbnkg7bpm/phenoData.csv?dl=0), and the [gene length file](https://github.com/mpmorley/MAGNet/blob/master/GeneLengths.txt) into the directory. Then read the count file and the phenotype file into R.
    
In bash:

    git clone git@github.com:mpmorley/MAGNet.git
    
    
mkdir ~/MAGnet
    cd ~/MAGnet
    wget https://www.dropbox.com/s/i5dthgl5c5ij5gd/Counts.csv?dl=0    
    wget https://www.dropbox.com/s/eihem5fbnkg7bpm/phenoData.csv?dl=0
    wget https://github.com/mpmorley/MAGNet/blob/master/GeneLengths.txt

In R:

    exprs = read_csv('~/MAGnet/Counts.csv')
    pData <- read_csv('~/MAGnet/phenoData.csv') %>% arrange(sample_name)

Step 2 is to annotate the genes by ENSEMBL ID.

    genenames <- GeneAnnotate(as.character(rownames(exprs)),organism = "human")
    rownames(genenames)=genenames$ENSEMBL

Step 3 is to create a DGEList object from the table of counts, compute
counts per million (CPM), and filter out the genes with low number of
counts, only keeping the genes which have expressions in &gt;80% of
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
