We also used DESeq2 to estimate the differential expression genes in MAGNet. Apart from LIMMA, which used a gene-wise linear model linked by a global empirical bayes to capture the shared information between genes, DESeq2 used a negative binomial model to model the gene counts followed by a dispersion shrinkage.

Step 1 is to load the count data and specify the variables that the counts depend on in design. In our case, the count data depends on the race, etiology, gender, age and the interaction between race and etiology (similar to the race_disease variable in LIMMA).

    dds <- DESeqDataSetFromMatrix(countData = dge[["counts"]], colData = pData, design= ~ race + etiology + race:etiology + gender + age )

Step 2 is to perform the differential expression analysis by DESeq2.

     dds <- DESeq(dds)

Step 3 is to exam the results by specifying the comparison groups. For instance, the DE genes between Caucasian and African American in NF (Non-Failure), HCM and PPCM, or the DE genes between DCM, HCM, PPCM and NF in the population of Caucasian or African American.

     results(dds, contrast=list(c("race_Caucasian_vs_AA","etiologyNF.raceCaucasian")))
     results(dds, contrast=list(c("race_Caucasian_vs_AA","etiologyHCM.raceCaucasian")))
     results(dds, contrast=list(c("race_Caucasian_vs_AA","etiologyPPCM.raceCaucasian")))

     results(dds, contrast=list(c("etiology_NF_vs_DCM","etiologyNF.raceCaucasian")))
     results(dds, contrast=list(c("etiology_HCM_vs_DCM","etiologyHCM.raceCaucasian")))
     results(dds, contrast=list(c("etiology_PP_vs_DCM","etiologyNF.raceCaucasian")))