MAGNet was sequenced in 12 batches. PCA plot shows the batch variations in the first and second principal components. Surrogate variables to
account source of such variations were calculated using the svaseq function from the SVA package. mod is the model matrix for fitting the
data while mod0 is the null model being compared to mod. 24 sva principal components have been used for correcting the batch effect. The final corrected results based on CPMs is stored in [CPMS\_SVA\_corrected.RDS](https://www.dropbox.com/s/mpgbhujqezts998/CPMS_SVA_corrected.RDS?dl=0).

      mod <- model.matrix(~age+etiology+race+gender, pData)
      mod0 <- model.matrix(~1,data=pData) 
      cpms=cpms+1 
      unsup_sva = svaseq(as.matrix(cpms),mod,mod0)
      cpms.corr <- svaBatchCor(cpms,mod,mod0,n.sv=24)$corrected
      saveRDS(cpms.corr,file="data/CPMS_SVA_corrected.RDS")

The correction based on FPKM.

      unsup_sva.fpkm = svaseq(as.matrix(FPKM),mod,mod0)
      fpkm.corr <- svaBatchCor(FPKM,mod,mod0,n.sv=24)$corrected
      saveRDS(fpkm.corr,file="data/FPKM_SVA_corrected.RDS")

Including Plots
---------------

You can also embed plots, for example:

![](data_preprocessing_files/figure-markdown_strict/pressure-1.png)

Note that the `echo = FALSE` parameter was added to the code chunk to
prevent printing of the R code that generated the plot.