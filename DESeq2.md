We also used DESeq2 to estimate the differential expression genes in MAGNet. Apart from LIMMA, which used a gene-wise linear model linked by a global empirical bayes to capture the shared information between genes, DESeq2 used a negative binomial model to model the gene counts followed by a dispersion shrinkage.

Step 1 is to load the count data and specify the variables that the counts depend on in design. In our case, the count data depends on the race, etiology, gender, age and the interaction between race and etiology (similar to the race_disease variable in LIMMA).

    dds <- DESeqDataSetFromMatrix(countData = dge[["counts"]], colData = pData, design= ~ race + etiology + race:etiology + gender + age )

Step 2 is to perform the differential expression analysis based on the negative binomial distribution and check 

     dds <- DESeq(dds)
