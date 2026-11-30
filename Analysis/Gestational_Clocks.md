# Gestational epigenetic clocks

## Statistical methods

Epigenetic gestational age (eGA) was estimated in placenta using the Robust Placenta Clock (Lee et al.) and in cord blood using the Haftorn et al. and Knight et al. DNA methylation-based predictors. Gestational epigenetic age acceleration (gEAA) was defined as the residual from a linear regression of eGA on reported gestational age. Reported gestational age was determined by ultrasound or last menstrual period calculations; the participant-specific breakdown of these methods was unavailable.

## Correlation between predicted and recorded gestational age


| Tissue | Clock | Pearson r | 95% CI | Median absolute error(weeks) |
|---|---|---:|---|---:|
| Cord blood | Haftorn (EPIC) | 0.7778 | 0.7425–0.8088 | 0.5108 |
| Cord blood | Knight (450K) | 0.6108 | 0.5557–0.6607 | 0.7050 |
| Placenta | Robust Placenta Clock | 0.5834 | 0.5255–0.6360 | 1.1872 |

All three supplied correlations report p < 2.2 × 10⁻¹⁶ and 549 degrees of freedom.

```r
# Haftorn clock — cord blood
cor.test(ages_PLAC_CORD$GestAge.y, ages_PLAC_CORD$DNAme_GA_Haftorn)
mdae(ages_PLAC_CORD$GestAge.y, ages_PLAC_CORD$DNAme_GA_Haftorn)

# Knight clock — cord blood
cor.test(ages_PLAC_CORD$GestAge.y, ages_PLAC_CORD$DNAme_GA_Knight)
mdae(ages_PLAC_CORD$GestAge.y, ages_PLAC_CORD$DNAme_GA_Knight)

# Robust Placenta Clock — placenta
cor.test(ages_PLAC_CORD$GestAge.y, ages_PLAC_CORD$DNAme_GA_RPC)
mdae(ages_PLAC_CORD$GestAge.y, ages_PLAC_CORD$DNAme_GA_RPC)
```

## Associations with pre- and postnatal variables

Robust linear regression models were used to test associations between gEAA and the investigated variables. Cohen’s effect size estimates were calculated for categorical variables showing significant associations.

### Example: infant emergency visits/hospitalizations at one year (cord blood)

```r
library(MASS)
CORD_meta_all_clock$CV1_HOSP_ER <- factor(CORD_meta_all_clock$CV1_HOSP_ER)
rlm_model <- rlm(residuals_Bohlin ~ CV1_HOSP_ER + GestAge.y + Predicted_Sex +
  Ancestry PC1 + Ancestry PC2 + CellType_PC1 + CellType_PC2 + CellType_PC3 + medicaid +
  Sentrix_Position + Plate, data = CORD_meta_all_clock, psi = psi.huber)

ft <- f.robftest(rlm_model, var = names(coef(rlm_model))[2])
ft$statistic
ft$parameter
ft$p.value

# Effect size: original ordinary linear model specification
lm_model <- lm(residuals_Bohlin ~ GestAge.y + Predicted_Sex + CellType_PC1 +
  CellType_PC2 + CellType_PC3 + medicaid + Ancestry PC1 + Ancestry PC2 + Sentrix_Position + Plate + CV1_HOSP_ER,
  data = CORD_meta_all_clock)
effectsize::cohens_f(lm_model)
```

### Visualization

```r
library(ggplot2)
ggplot(CORD_meta_all_clock, aes(factor(CV1_HOSP_ER), residuals_Bohlin)) +
  geom_boxplot(aes(fill = CV1_HOSP_ER), outlier.shape = NA) +
  scale_fill_manual(values = c("#c3c8c9", "#c3c8c9")) +
  labs(x = "Emergency visits/hospitalization at 1 year",
       y = "Gestational EAA cord blood") +
  theme_article() +
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 18, vjust = -0.3),
        axis.title.y = element_text(size = 18, vjust = 2),
        legend.position = "none")
```
