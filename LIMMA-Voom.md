Voom is used for transforming RNAseq data ready for linear modeling to estimate the mean-variance relationship in the dataset.

Step 1 is to make a new conjugate variable disease_race in pData to capture the interaction between the two terms in the linear model.

      pData <- pData %>% mutate(disease_race = paste0(race,'_',etiology))

Step 2 is to define the linear regression model and build the design matrix
      
      formula <- as.formula(paste0('~0+pData$age+pData$disease_race+pData$gender + unsup_sva$sv'))
      design = model.matrix(~0+pData$age+pData$disease_race+pData$gender + unsup_sva$sv)



