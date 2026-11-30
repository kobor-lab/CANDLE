# Epigenome-wide association study (EWAS)

## Statistical methods

A total of 265,088 CpGs variable in both birth tissues were tested for associations with pre- and postnatal variables. Robust linear regression models were fitted separately for placenta and cord blood using the R package `MASS` and Huber’s M-estimator. Covariates included biological sex, gestational age, estimated cell type proportions, genetic ancestry and Medicaid status as a proxy for socioeconomic status. The example model also includes Sentrix position and plate.

The same model was used for both tissues, except that three cell-type PCs were used for placenta and four for cord blood.

P-values were adjusted using the Benjamini–Hochberg false discovery rate (FDR). The biological effect size threshold was selected to exceed the technical replicate root mean squared error after preprocessing (cord blood: 0.0232–0.0273; placenta: 0.033–0.0336). Significant CpGs were defined by FDR < 0.1 and |Δβ| > 0.035.

## Example: gestational diabetes in placenta

```r
library(MASS)
library(sfsmisc) 

meta <- meta_PLAC_all
meta$M3_GESTATIONAL_DIAB <- factor(meta$M3_GESTATIONAL_DIAB)
betas <- as.matrix(PLAC_SentrixID_adj_betas_variable)

M3_GESTATIONAL_DIAB_rlm <- as.data.frame(t(sapply(seq_len(nrow(betas)), function(x) {
  fit <- rlm(betas[x, ] ~ M3_GESTATIONAL_DIAB + GestAge.y + Predicted_Sex +
    PC1 + PC2 + CellType_PC1 + CellType_PC2 + CellType_PC3 + medicaid +
    Sentrix_Position + Plate, data = meta, psi = psi.huber)
  pval <- f.robftest(fit, var = names(coef(fit))[2])$p.value
  cf <- summary(fit)$coefficients
  c(CpG = rownames(betas)[x], pvalue = pval, coef = cf[2, 1],
    tval = cf[2, 3], stderror = cf[2, 2])
})))

M3_GESTATIONAL_DIAB_PLAC <- M3_GESTATIONAL_DIAB_rlm
colnames(M3_GESTATIONAL_DIAB_PLAC) <- c("CpG", "pvalue", "coef", "tval", "stderror")
M3_GESTATIONAL_DIAB_PLAC$CpG <- as.character(M3_GESTATIONAL_DIAB_PLAC$CpG)
for (v in c("pvalue", "coef", "tval", "stderror")) {
  M3_GESTATIONAL_DIAB_PLAC[[v]] <- as.numeric(as.character(M3_GESTATIONAL_DIAB_PLAC[[v]]))
}
rownames(M3_GESTATIONAL_DIAB_PLAC) <- M3_GESTATIONAL_DIAB_PLAC$CpG
M3_GESTATIONAL_DIAB_PLAC$FDR <- p.adjust(M3_GESTATIONAL_DIAB_PLAC$pvalue, method = "BH")
saveRDS(M3_GESTATIONAL_DIAB_PLAC, file = "M3_GESTATIONAL_DIAB_PLAC.rds")
```

## Effect size: categorical variables

```r
M3_GESTATIONAL_DIAB_PLAC$DB <- as.numeric(sapply(seq_len(nrow(betas)), function(x) {
  Gest_Diab_means <- tapply(betas[x, ], meta$M3_GESTATIONAL_DIAB, mean, na.rm = TRUE)
  Gest_Diab_means["Yes"] - Gest_Diab_means["No"]
}))

significant <- subset(M3_GESTATIONAL_DIAB_PLAC, FDR < 0.1 & abs(DB) > 0.035)
```

## Effect size: continuous variables

The described method multiplies the exposure coefficient from the robust regression by the exposure range between its 5th and 95th percentiles. The supplied birthweight example instead uses an unadjusted ordinary linear regression; it is reproduced below pending confirmation of the intended implementation.

```r
quant_range <- function(y, q_lo, q_hi) {
  quantile(y, probs = q_hi, na.rm = TRUE) - quantile(y, probs = q_lo, na.rm = TRUE)
}

deltabeta <- sapply(seq_len(nrow(betas)), function(x) {
  z <- lm(as.numeric(betas[x, ]) ~ meta$M3_BIRTHWEIGHT_gms)
  slope <- coef(z)[2]
  slope * quant_range(meta$M3_BIRTHWEIGHT_gms, 0.05, 0.95)
})
```

