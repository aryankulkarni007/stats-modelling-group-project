# Question 2: Venue and opponent strength

## Preliminary report draft — 9 December 2026

### Research question

How much do venue and opponent strength shape Ashford's results?

### Exploratory analysis

The dataset contains 46 league matches, consisting of 23 home and 23 away fixtures, with no missing values. Ashford won 65.2% of their home matches compared with 30.4% of their away matches. The observed loss rate was also considerably higher away (43.5%) than at home (13.0%), suggesting an association between venue and match performance. Higher numerical opponent ranks represent weaker opponents.

### Model choice and selection

An ordinal logistic regression model was selected because match outcomes form three naturally ordered categories: loss, draw and win. This approach retains information about drawn matches that would otherwise be lost in a binary logistic regression model.

The additive model containing venue and opponent rank achieved the lowest AIC (90.87), compared with models containing venue alone (95.82) or opponent rank alone (96.50).

Likelihood ratio tests supported retaining both venue (p = 0.0058) and opponent rank (p = 0.0084). Including an interaction between the two variables did not significantly improve the model (p = 0.600), increasing AIC to 92.60. The additive model was therefore selected.

### Results and interpretation

Holding opponent rank constant, playing at home was associated with approximately 5.25 times the odds of achieving a more favourable match outcome compared with playing away (OR = 5.25, 95% CI: 1.60–19.10).

Each additional place lower in the league table was associated with a 12.5% increase in the odds of achieving a more favourable outcome, holding venue constant (OR = 1.13, 95% CI: 1.03–1.24).

Against an opponent ranked 12th, the estimated probability of winning was 64.3% at home compared with 25.5% away.

### Model diagnostics and limitations

The observed and expected frequencies of wins, draws and losses were similar across both venues. A nominal effects test provided insufficient evidence of a violation of the proportional odds assumption for venue (p = 0.878), although the test did not return a result for opponent rank.

Following the approach of comparing cumulative logits, separate binary logistic regression models were fitted for avoiding defeat and winning. The estimated coefficients for venue were 2.010 and 1.587, respectively, while those for opponent rank were 0.163 and 0.088. Both predictors showed consistent directions of association across the two thresholds, although differences in coefficient magnitudes suggest that proportional odds may not hold exactly. The additive ordinal model was retained as a useful preliminary simplification.

As each opponent was played twice, an opponent-clustered bootstrap sensitivity analysis was performed using 999 resamples. The resulting 95% confidence intervals for venue (1.46–28.21) and opponent rank (1.03–1.27) both excluded one, supporting the positive estimated associations after accounting for potential dependence between fixtures against the same opponent.

However, the small sample size and wide confidence interval for venue indicate considerable uncertainty. Opponent strength was measured using final league position, which may not reflect strength at the time of each match.

The findings represent associations rather than causal relationships.

### Conclusion

Ashford were more likely to achieve favourable match outcomes when playing at home and against weaker opponents. Both venue and opponent strength appear to be important predictors of match performance, although the magnitude of the home advantage remains uncertain.

### Sources

This preliminary write-up builds on the existing group analyses in Aryan's branch, with additional model comparisons, interaction testing, proportional odds diagnostics and opponent-clustered bootstrap sensitivity analysis performed in question2_farokh.R 
