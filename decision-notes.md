# Decision notes

# 17 Nov 2026: Week 5, Choice of model for goals scored (Ozair)
1. What I found: Adding home/away (p = 0.009) and opponent rank (p = 0.004) each improved the model significantly (likelihood ratio tests). Adding an interaction between them did not (p = 0.55). AIC was lowest for the model with home/away + opponent rank (133.4).
2. What I decided: Use goals_scored ~ home_away + opponent_rank (Poisson).
3. Why: Both the LRTs and AIC point to the same model, and there is no evidence that the home advantage depends on opponent strength.

#19 Nov 2026: Week 5, Dispersion (Ozair)
1. What I found: Home goals had variance (2.93) well above the mean (1.74), but without the 8-0 match the variance fell to 1.12. The fitted model's dispersion estimate was 0.99 and the deviance goodness-of-fit test gave p = 0.22.
2. What I decided: Keep the ordinary Poisson model; quasi-Poisson not needed.
3. Why: Dispersion is close to 1, so the Poisson standard errors are reliable.

# 19 Nov 2026: Week 5, 8-0 match (Ozair)
1. What I found: One match (home 8-0 vs the rank-24 team, row 8) was the only influential observation (Cook's distance above 4/n). Refitting without it, both effects kept the same direction but became smaller: the home rate ratio fell from 2.00 (p = 0.011) to 1.71 (p = 0.061), and the rank rate ratio from 1.056 (p = 0.005) to 1.034 (p = 0.105), so neither was significant at the 5% level.
2. What I decided: Keep the match in the main model, and report the sensitivity analysis without it alongside the main results.
3. Why: It is a genuine result, not a data error, so there is no justification for deleting it. But because the evidence for both effects depends heavily on this one match, the club should treat the size of the home and opponent-rank effects with caution.

#20 Nov 2026: Week 5, Goals conceded and Underdispersion (Ozair)
1. What I found: The same model as for goals scored was selected (home/away + opponent rank). Ashford conceded about half as many goals at home (rate ratio 0.52, 95% CI 0.26 to 1.00) and about 5% fewer per place lower the opponent ranked (0.949, 0.905 to 0.994). The dispersion was 0.57, so goals conceded were underdispersed.
2. What I decided: Report the standard Poisson model rather than the quasi-Poisson.
3. Why: Because the dispersion is below 1, the quasi-Poisson adjustment would shrink the standard errors and make the effects look more certain (home p = 0.015 instead of 0.056). We cannot be sure this adjustment is accurate with only 46 matches, so the more cautious Poisson model avoids giving the club misleading information.

# 20 Nov 2026: Week 5, Negative binomial and offset (Ozair)
1. What I found: A negative binomial model for goals scored gave almost identical coefficients to the Poisson (home 0.691 vs 0.693; rank 0.0536 vs 0.0543). Theta was estimated at 34 with a standard error of 144, so the data cannot distinguish it from the Poisson (theta → infinity). AIC was higher for the negative binomial (135.4 vs 133.4).
2. What I decided: Keep the Poisson model, and do not use an offset.
3. Why: The negative binomial adds an extra parameter but does not improve the fit, which agrees with the dispersion estimate of 0.99 (no overdispersion). No offset is needed because every observation is a single match of the same length, so exposure is equal for all matches.

# 1-3 Dec 2026: Weeks 4-5, Age x training load interaction in the injury model (Ozair)
1. What I found: Adding an age x training load interaction to injured ~ age + training_load + prev_injuries improved the model strongly (LRT 14.0 on 1 df, p = 0.0002). No other term was needed (BMI, minutes played, position, team, quadratic terms all p > 0.1). The interaction stayed significant after removing the most influential players, in a Poisson rate model for injury counts (p = 0.016), and in a three-way contingency table (p = 0.004).
2. What I decided: Use injured ~ age_c * load_c + prev_injuries (age centred at 25, load at 3).
3. Why: Every method gives the same answer, so the interaction is not an artefact of one model or a few players. Older players on high load have much higher injury risk, while for young players high load is not linked to more injuries.

# 1-3 Dec 2026: Week 5, Limitation of the injury model (Ozair)
1. What I found: Binned residuals looked fine (1 of 20 bins outside the limits), but the Hosmer-Lemeshow p-value changed from 0.02 to 0.79 depending on the number of groups. The lowest-risk group had about 8 injuries observed against 3.4 expected, mostly young players on high load.
2. What I decided: Keep the model, and report this as a limitation.
3. Why: The pattern is confined to one small group and no extra term fixed it, so changing the model is not justified. But the model probably overstates how protected young high-load players are.

# 1-3 Dec 2026: Weeks 8-9, Is the load-injury link the same across positions? (Ozair)
1. What I found: In the injured x load x position table, the association was the same in every position (homogeneity p = 0.55). In the injured x load x age table it was not (three-way interaction p = 0.004): the odds ratio for high vs lower load was 0.46 for ages 17-23 but 2.9 and 3.5 for older players.
2. What I decided: Treat position as not modifying the load-injury link, and report age as an effect modifier.
3. Why: The table can be collapsed over position but not over age, so a single position-free odds ratio is fine, while a single age-free odds ratio would be misleading.

# 1-3 Dec 2026: Weeks 9-10, Checking the home advantage in goals scored (Ozair)
1. What I found: Ashford played each opponent once at home and once away. Comparing the two matches against the same opponent, Ashford scored 40 goals at home and 20 away (rate ratio 2.0), the same as the Poisson model, without needing a model for opponent strength. An ordinal model for goals (0/1/2/3+) gave similar predictions to the Poisson model.
2. What I decided: Keep the Poisson model as the main analysis, and report the matched-pairs and ordinal results as robustness checks.
3. Why: Methods with different assumptions agree on the size of the home advantage, which makes the Poisson result more convincing.

# 1-3 Dec 2026: Week 11, Grouping in the data (Ozair)
1. What I found: Adding a random club effect to the injury model gave a club variance of zero, so the results were identical to the ordinary logistic model. For Ashford's goals, a random opponent effect was not needed once opponent rank was in the model (p = 0.14), and the home rate ratio stayed at 2.0.
2. What I decided: Keep the models without random effects, and mention the mixed models as a check.
3. Why: Accounting for clubs and opponents does not change any conclusion, so the simpler models are adequate.

# 6 Dec 2026: Workspace organisation (Ozair)
1. What I found: My weekly scripts were in notes/Week N folders, unlike the rest of the group, who use code/weekN.
2. What I decided: Move the weekly scripts to code/week2 to code/week11 and the figures to outputs. Keep the original starter scripts at the top of code/.
3. Why: A consistent layout makes the workspace easier for the group and the lecturer to follow. The starter scripts are kept because the brief asks us to keep all our work, including early versions.
