# Question 1: Player injury risk and training load

## Preliminary report draft — 3 December 2026

### Research question

Which players are most at risk of injury, and does the association between training load and injury risk vary with age?

### Exploratory analysis

The dataset contains 620 players from 24 clubs, of whom 115 (18.5%) sustained an injury during the season. Injury history appears to be an important predictor, with observed injury rates increasing from 10.8% among players with no previous injuries to 42.9% among those with four previous injuries. Among players aged 29–36, the observed injury rate increased from 12% at low training loads to 48% at high training loads.

### Model choice and selection

A binomial generalised linear model with a logit link was selected because injury status is a binary response. Age, training load and previous injuries were included as explanatory variables. Likelihood ratio tests indicated that position and BMI did not significantly improve the model (p = 0.551).

Including an interaction between age and training load significantly improved the model (p = 0.0002), reducing AIC from 547.27 to 535.30.

### Results and interpretation

Each additional previous injury was associated with 69% higher odds of sustaining an injury, holding age and training load constant (OR = 1.69, 95% CI: 1.41–2.03).

The association between training load and injury varied with age. For a 30-year-old player, a one-unit increase in training load was associated with more than double the odds of injury (OR = 2.17, 95% CI: 1.54–3.05). For a 20-year-old player, the corresponding confidence interval included one (OR = 0.71, 95% CI: 0.47–1.07), indicating insufficient evidence of an association at that age.

### Model diagnostics and limitations

Only one of the 20 binned residuals exceeded its two-standard-error bounds. Sensitivity analysis excluding 14 potentially influential observations did not reverse the estimated associations.

However, the interaction model underestimated injuries among younger players with high training loads. An alternative model allowing the training load association to vary above age 25 achieved a lower AIC of 532.35. Further discussion is required before selecting the final model, particularly because this alternative was developed after inspecting the diagnostics.

The findings represent associations rather than causal relationships.

### Conclusion

Players with previous injuries and older players exposed to higher training loads appear to be particularly vulnerable. These findings could inform targeted injury monitoring and training management.

### Sources and remaining work

This preliminary write-up is based on the existing group analyses in Aryan's Week 4, Week 5 and Week 11 files


