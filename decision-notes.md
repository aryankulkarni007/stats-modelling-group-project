## 3 December 2026 – Farokh

- Prepared and uploaded a preliminary report draft for Question 1 using the group's existing analyses.
- Ran binomial logistic regression models using the player dataset.
- Investigated an additional model treating training load as a categorical variable.
- Compared models using AIC and likelihood ratio tests.
- Calculated odds ratios and confidence intervals.
- Produced an exploratory graph of injury rates by previous injuries.
- Saved and uploaded the R script, graph and statistical results.
- Documented the preliminary model selection decision.

- ## 9 December 2026 – Farokh

- Selected ordinal logistic regression for Question 2 because match outcomes have a natural ordering.
- Compared null, single-predictor, additive and interaction models using AIC and likelihood ratio tests.
- Selected the additive model containing venue and opponent rank because it achieved the lowest AIC (90.87).
- Excluded the interaction term because it did not significantly improve model fit (p = 0.600).
- Used a nominal effects test to assess the proportional odds assumption. The test returned a result for venue but not opponent rank.
- Used 999 opponent-clustered bootstrap resamples to account for potential dependence between fixtures against the same opponent.
- Retained the additive ordinal regression model as the preliminary model for Question 2.
- Used AI assistance to develop the analysis and preliminary report draft.
  - Fitted separate binary logistic regression models for the two cumulative outcome thresholds to further investigate the proportional odds assumption.
- Both predictors showed consistent directions of association, although coefficient magnitudes differed between thresholds.
- Retained the additive ordinal regression model as a preliminary simplification, acknowledging the limitations of the proportional odds assumption.
