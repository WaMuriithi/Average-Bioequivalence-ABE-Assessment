# Average Bioequivalence: 2x2 Crossover Study Analysis in R and Python
A project to analyse summarized bioequivalence data (Area under the concentration-time curve -AUC and maximum concentration -Cmax) using open source tools (R and Python) and Minitab to validate the open source tools outputs to industry standard SAS
The analysis follows the steps provided in the the textbook: Bioequivalence and Statistics in Clinical Pharmacology, 2nd Edition by [Patterson and Jones.](https://www.routledge.com/Bioequivalence-and-Statistics-in-Clinical-Pharmacology/Patterson-Jones/p/book/9780367782443)

![alt text](image-1.png)
## Motivation for the Project
Kenya's Pharmacy and Poison's Board (PPB) implemented new requirements for Marketing Authorization Holders (MAHs) to provide in-vivo bioequivalence data for biopharmaceutical classification system (BCS) Class II, III, and IV products in 2024. All new applications for covered products have to provide the data in Module 5 of the dossier and also a standard report of the study in the Bioequivalence Trial Information Form (BTIF). A transitional arrangement for already registered products was agreed with the industry, allowing most MAHs to provide the data during re-registration but was abandoned following concerns by the World Health Organization, shifting the deadline for all to December 31st, 2026. These changes require MAHs and regulatory affairs professionals to develop new competencies in Average Bioequivalence (ABE) bioequivalence data analysis. For small MAHs, proficiency in SAS is lacking and SAS subscriptions are out of reach. R and Python are more widely used open source scripting software with a wide variety of packages for the statistical models required by strict regulatory authorities.
## Project Steps
```
1. Copy the sample data
            ⬇
2. Reshape data to long format
            ⬇
3. Visualize untransformed data (Subject Profiles, Paired Plots)
            ⬇
4. Statistical modelling (Linear Mixed Effects)
            ⬇
5. Extract estimates (variances and geometric mean ratios)
            ⬇
6. Assemble BTIF tables and assess bioequivalence
```
## Tech Stack
+ Python - Pandas, Numpy, Matplotlib, StatsModels, Scipy
+ R - lmerTest, ggplot2, emmeans, patchwork
+ Minitab v.2022
## Visualization
1. Subject Profile Plots
![Subject-Profile Plot](image-2.png)
+ Across the two sequences, vertical spread between subjects vary widely (about 7.2 - 8.3 for AUC and 5.1 - 6.8 for Cmax), suggesting significant between subject variance ($\sigma^2_B$).
+ Values generally slope downwards from Period 1 to Period 2, especially for AUC, suggesting a period effect. However, the right-ward slope is not entirely consistent to suggest a formulation effect as there are frequent crossings, and a matted appearance in the Cmax plots. In the AUC plot, connecting lines are tightly clustered and mostly parallel, suggesting a tight 90% confidence interval across the geometric mean ratio.
+ Both sequences occupy similar exposure bands for each pharmacokinetic metric, suggesting no sequence/carryover effects.
2. Paired Agreement Plots
![Paired-Agreement Plot](image-3.png)
+ The paired-agreement plot for formulation show a tight agreement, with clusters along the equality/identity line ($Y=X$) and a balance between sequences - coral for ```RT``` and teal for ``TR``. The visual symmetry, especially for ``logAUC`` suggests low within-subject variability and narrow confidence interval around the GMR. ``logCmax`` shows a wider scatter consistent with the observed subject profile plot.
+ Period-agreement shows a downward shift - most points cluster below the identity line, indicating lower values in Period 2 compared to Period 1.
## Statistical Analysis
- A linear fixed effects model was fitted using lmerTest package (R) and Statsmodels (Python) as recommended by FDA and EMA. Sequence, period, and formulation were the fixed effects, with ``sequence:subject`` as the random effect to account for between subject variances in the two sequences (``RT|TR``)
```r
fit <- lmer(value + sequence + period + formulation +
    (1|sequence:subject),
    data = data,
    REML = TRUE
)
```
+ Least squares (estimated marginal means) were extracted using the ``emmeans`` package and used to calculate GMR and its 90% confidence interval.
+ The calculated 90% confidence interval was compared with the lower and upper limits (0.8 - 1.25)
## Results
+ Sequence and Period Effects: No statistically significant carryover effect was observed ($p=0.674$ for ``logAUC``), confirming adequate washout period in the study. A statistically significant period effect was observed for ``logAUC`` ($\hat{\Delta}_{Period 2 - Period 1} = -0.08734, p=0.0024$) but this is accounted for in the model as period is a fixed effect.
+ Variances: ``logAUC`` between-subject variance ($\sigma^2_B = 0.052, SD=0.227$) accounted for most of the observed variability. Residual (within-subject) variance ($\sigma^2_W = 0.011, SD = 0.105$) yielded a low intra-subject coefficient of variation ($`CV = 10.52\%`$)
+ Analysis: Two one-sided tests (TOST) at $\alpha = 0.05$ significance level were performed by constructing two-sided 90% confidence intervals for the GMR ($`GMR = \exp(\hat{\mu}_T - \hat{\mu}_R)`$) using model-adjusted least-square means with degree of freedom (Kenward-Roger) of 30.

|Parameter |$\hat{\mu}_T - \hat{\mu}_R$ | SE | df | GMR | 90% CI | 
|----------|----------------------------|:----:|----|:-----:|:--------:|
| AUC | -0.01655 | 0.02627 | 30 | 98.36% (0.98) | 94.07% - 102.84% <br>(0.94 - 1.03) |
| Cmax | -0.03219 | 0.04773 | 30 | 96.83% (0.97) | 89.3% - 105.00% <br>(0.9 - 1.06)|
+ Estimates: GMR 90% confidence interals were well within the lower and upper limits of 80%(0.8) - 125%(1.25) to conclude that Test product is bioequvalent to Reference product. As observed from the paired agreement plot, ``logAUC`` showed a narrower confidence interval and a GMR closer to the 1 (100%).
## Conclusion
R (lmerTest, emmeans) and Python (StatsModels) replicate SAS PROC MIXED linear mixed effects model, with R estimates matching SAS outputs exactly and Python approximating the outputs to hundredths. The two open source programs provide an accessible option for under-resourced MAHs and regulatory authorities but may present a steeper learning curve. Minitab's Stat -> Equivalence Tests -> 2x2 Crossover Design provides a point and click interface with the shortest learning curve. However, it is less flexible and may still be inaccessible to players in under-resourced countries. 
  
