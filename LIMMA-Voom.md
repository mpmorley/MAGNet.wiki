Voom is used for transforming RNAseq data ready for linear modeling to estimate the mean-variance relationship in the dataset. LIMMA is used for identifying differentially expressed genes between two conditions.

Step 1 is to make a new conjugate variable disease_race in pData to capture the interaction between the two terms in the linear model.

      pData <- pData %>% mutate(disease_race = paste0(race,'_',etiology))

Step 2 is to define the linear regression model and build the design matrix
      
      design = model.matrix(~0+pData$age+pData$disease_race+pData$gender + unsup_sva$sv)

Step 3 is to use Voom to estimate the mean-variance relationship in the dataset.

      v <- voom(dge,design,plot=TRUE) 

Step 4 is to build the contrast matrix for each comparison.
      
      contr.matrix <- makeContrasts(
                      AADCMvsNF = disease_raceAA_DCM-disease_raceAA_NF,
                      CauDCMvsNF = disease_raceCaucasian_DCM-disease_raceCaucasian_NF,
                      CauHCMvsNF = disease_raceCaucasian_HCM-disease_raceCaucasian_NF,
                      CauNFvsAANF=disease_raceCaucasian_NF-disease_raceAA_NF,
                      CauDCMvsAADCM=disease_raceCaucasian_DCM-disease_raceAA_DCM,
                      levels = colnames(design))

Step 5 is to fit the model in LIMMA and smooth out the standard error by empirical Bayes.

      vfit <- lmFit(v, design)
      vfit <- contrasts.fit(vfit, contrasts=contr.matrix)
      efit <- eBayes(vfit) 
      #Return results 
      topTable(efit,coef=1,n=25,p.value=0.05)    