# Question 3: Player playing time

## Preliminary report draft — 9 December 2026

### Research question

What determines a player's playing time?

### Exploratory analysis

The dataset contains 620 players across 24 clubs, with no missing values. Average playing time differed considerably between positions. Goalkeepers played the most minutes on average (3335), followed by defenders (2711), midfielders (2407) and forwards (2108). Average playing time also increased with training load, from 2109 minutes at level 1 to 2803 minutes at level 5.

### Model choice and selection

Normal linear regression was initially selected because playing time is a quantitative response, and the model allows differences in expected playing time to be interpreted directly in minutes.

The additive model containing position and training load achieved the lowest AIC among the candidate linear models (9707.76).

Including age, previous injuries and BMI did not significantly improve model fit (p = 0.910). There was also insufficient evidence to support an interaction between position and training load (p = 0.184) or treating training load as categorical rather than numerical (p = 0.750).

Additional analysis investigated a potential nonlinear relationship between age and playing time. Including linear and quadratic age terms did not significantly improve the additive model (p = 0.260). The simpler additive model was therefore retained.

### Results and interpretation

Holding position constant, each one-unit increase in training load was associated with an estimated increase of 144 minutes of playing time (95% CI: 96–191).

Compared with defenders at the same training load:

- Midfielders played approximately 322 fewer minutes (95% CI: 206–437 fewer).
- Forwards played approximately 622 fewer minutes (95% CI: 492–752 fewer).
- Goalkeepers played approximately 578 additional minutes (95% CI: 407–750).

The model explained approximately 28.0% of the variation in playing time, indicating that other factors not included in the model may also be important.

### Model diagnostics and limitations

The normal Q-Q plot indicated approximately normally distributed residuals, with some departures at the tails. The residuals-versus-fitted plot suggested some non-constant variance, particularly at higher fitted values.

No observations had absolute studentised residuals exceeding three. Four potentially influential observations were identified using Cook's distance. Refitting the model without these observations produced similar position coefficients, while the estimated training load coefficient decreased from 144 to 130 minutes. The original observations were retained.

A further limitation was that 16 players recorded the observed maximum of 3960 minutes, including 12 goalkeepers. This concentration at the upper boundary may contribute to departures from the linear model assumptions.

### Accounting for differences between clubs

A linear mixed-effects model containing a random intercept for club was fitted to investigate potential dependence between players from the same club.

The mixed model achieved an AIC of 9707.97, compared with 9707.76 for the ordinary linear regression model. The difference was negligible.

The estimated between-club standard deviation was 85.6 minutes, compared with a residual standard deviation of 598.6 minutes. The intraclass correlation coefficient was approximately 0.020, suggesting that around 2% of the remaining modelled variation was attributable to differences between clubs.

The estimated training load association remained similar at 141 minutes per unit (95% CI: 93–188). An additional model treating clubs as fixed effects also produced comparable results.

The simpler linear regression model was retained for preliminary reporting, with the mixed-effects model supporting the robustness of the main findings.

### Additional injury status analysis

Including injury status during the season did not significantly improve the model (p = 0.948). The estimated difference was approximately four fewer minutes for injured players, with a wide confidence interval ranging from 128 fewer to 120 additional minutes.

This provides little evidence of an association after adjusting for position and training load. However, the dataset does not establish the timing or duration of injuries, limiting interpretation.

### Conclusion

Playing position and training load were the main predictors identified for playing time. Goalkeepers generally played more minutes, while forwards played fewer minutes. Higher training load was associated with increased playing time, and these findings remained similar after accounting for club-level differences.

However, the model explained only 28% of the observed variation, and the findings should be interpreted as associations rather than causal relationships.

### Sources

This preliminary write-up builds on the existing group analyses in Aryan's branch and the methods covered in the Week 1 and Week 10 lecture materials. Additional nonlinear age testing, influential observation sensitivity analysis, club-adjusted model comparisons and injury status analysis were performed in question3_farokh.R with Ai assistance.
