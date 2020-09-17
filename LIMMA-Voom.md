Voom is used for transforming RNAseq data ready for linear modeling to estimate the mean-variance relationship in the dataset.
Step 1 is to define the linear model and build the model matrix

      design = model.matrix(~0+pData$age+pData$disease_race+pData$gender + unsup_sva$sv)


Step 2 is to build the design matrix
### Need to make a new variable for RACE and Etiology