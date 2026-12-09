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

## 9 December 2026 – Farokh – Question 3

- Used normal linear regression to investigate factors associated with player playing time.
- Compared candidate models using AIC and F-tests, following the module lecture materials.
- Retained the additive model containing position and training load because it achieved the lowest AIC among the candidate linear models.
- Investigated nonlinear age effects, categorical training load and interactions, finding insufficient evidence to retain these additional terms.
- Assessed model fit using studentised residuals, Q-Q plots, leverage and Cook's distance.
- Investigated the sensitivity of the estimated coefficients to four potentially influential observations.
- Fitted a club random-intercept model and a club fixed-effects model to investigate the impact of club membership.
- Retained the simpler linear model for preliminary reporting because the mixed model produced similar estimates and had a comparable AIC.
- Investigated injury status as an additional explanatory variable.
- Acknowledged potential non-constant residual variance, the observed upper boundary in playing time and the limited explanatory power of the model.
- Used Ai assistance to develop the analysis and preliminary report draft.
