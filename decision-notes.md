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

## Week 2 - Normal Linear Regression 13 December 

### Exploratory analysis
- Explored both the league player dataset (620 observations) and Ashford match dataset (46 observations).
- Classified variables by type, checked for missing values and produced summary statistics and exploratory plots.
- Selected minutes played as an approximately continuous response variable for normal linear regression.

### Model selection
- Fitted a simple linear regression model using age, followed by multiple regression models incorporating player characteristics.
- Compared six candidate models using nested F-tests and AIC.
- Removing age, previous injuries and BMI did not significantly worsen model fit (p = 0.908).
- Injury status provided insufficient evidence of an additional association with playing time (p = 0.948).
- Retained position and training load in the preferred additive model, which had the lowest AIC (9707.76).
- Tested the interaction between position and training load but found insufficient evidence to retain it (p = 0.184).
- Compared numerical and categorical representations of training load. Retained the numerical representation for parsimony (p = 0.750).

### Main findings
- The preferred model explained approximately 28.0% of the variation in playing time.
- Relative to defenders, midfielders played approximately 322 fewer minutes, forwards played 622 fewer minutes and goalkeepers played 578 more minutes, after adjusting for training load.
- A one-unit increase in training load was associated with approximately 144 additional minutes played (95% CI: 96 to 191 minutes), holding position constant.

### Diagnostics and limitations
- Investigated residuals, normality, constant variance, leverage and Cook's distance.
- Identified four potentially influential observations and conducted a sensitivity analysis, retaining all observations in the primary model.
- Investigated a Box-Cox transformation. The estimated lambda was 1.15, with an approximate 95% profile likelihood interval of 0.96 to 1.36. As this included 1, the original response scale was retained.
- Calculated confidence intervals for expected playing time and prediction intervals for individual players.
- Identified bounded playing time and potential dependence between players belonging to the same team as limitations.
- Team-level dependence can be investigated further using mixed-effects models.

### Relevance to the group project
- Supports Question 3 concerning the factors associated with player playing time.
- Provides additional exploratory analysis, model comparisons and diagnostic evidence for the final group report.
- R code and analytical workflow were developed with AI assistance and executed in RStudio.

## Week 3 - Introduction to Generalised Linear Model - 13 December 

### Response variables and model choice
- Investigated appropriate response distributions and link functions for both group project datasets.
- Identified Gaussian regression with an identity link as a candidate for playing time, binomial regression with a logit link for injury status, and Poisson regression with a log link for goal counts.
- Examined response distributions and their mean-variance relationships.
- The overall injury rate was 18.55%.
- Goals scored had a mean of 1.304 and variance of 1.994, while goals conceded had a mean of 0.826 and variance of 0.636.

### Comparison of linear models and GLMs
- Confirmed that normal linear regression and a Gaussian GLM with an identity link produce equivalent coefficient estimates and fitted values.
- Compared normal linear regression with binomial logistic regression for injury status.
- The linear injury model generated 20 invalid fitted probabilities, with a minimum of -0.0695.
- The binomial GLM produced fitted probabilities between 0.0303 and 0.6913, all within the valid probability range.
- Compared normal linear regression with Poisson regression for goals scored.
- The Poisson log link ensures positive fitted expected goal counts.

### Preliminary dispersion assessment
- The Pearson dispersion estimate for goals scored was 0.9904, consistent with the Poisson variance assumption.
- The corresponding estimate for goals conceded was 0.5750, suggesting possible underdispersion.
- These findings require further diagnostic assessment before finalising the count models.

### Iteratively Reweighted Least Squares (IWLS)
- Implemented the Poisson IWLS algorithm manually using the Ashford match dataset.
- Estimated regression coefficients using successive weighted least squares updates.
- Used the Fisher information matrix to calculate coefficient standard errors.
- Compared manual estimates and standard errors against R's glm() output.
- Examined convergence history and the score equations at convergence.
- Retained glm() as the practical fitting method for subsequent analyses.

### Relevance to the group project
- Provides statistical justification for the binomial model in Question 1 and the Poisson models in Question 2.
- Confirms the relationship between normal linear regression and Gaussian GLMs for Question 3.
- Identifies possible underdispersion in goals conceded for further investigation.
- R code and analytical workflow were developed with AI assistance and executed in RStudio.

## Week 5 - Residuals and Diagnostics - 13 December


### Model selection and nonlinear effects
- Revisited the Week 4 binomial logistic regression analysis of player injury risk.
- Centred age at 25 years and training load at 3 to improve coefficient interpretation.
- Compared additive and interaction models using a likelihood ratio test and AIC.
- Found strong evidence supporting the age and training load interaction (p = 0.000185).
- The interaction model reduced AIC from 547.270 to 535.297.
- Investigated quadratic terms for age, training load and previous injuries.
- Found insufficient evidence to retain quadratic age (p = 0.652), quadratic training load (p = 0.460) or quadratic previous injuries (p = 0.472).
- A joint likelihood ratio test for all three quadratic terms also provided insufficient evidence of improvement (p = 0.732).
- Retained the original interaction model for parsimony.

### Residual diagnostics and calibration
- Examined Pearson, deviance and standardised deviance residuals.
- Recognised that individual binary observations produce structured residual patterns, limiting the interpretation of conventional residual plots.
- Constructed binned residual plots for the additive and interaction models using groups of similar fitted probabilities.
- Compared observed injury proportions with predicted probabilities using a calibration plot.
- Calculated Brier scores to compare in-sample prediction accuracy.
- The Brier score improved from 0.1346 for the additive model to 0.1305 for the interaction model.
- Recognised that in-sample calibration and prediction accuracy do not establish performance on unseen observations.

### Influence and sensitivity analysis
- Investigated observation leverage and Cook's distance.
- Examined the five most influential observations.
- Temporarily excluded the three most influential observations to assess coefficient stability.
- The age and training load interaction coefficient remained positive, changing from approximately 0.1113 to 0.1182.
- The main findings were therefore reasonably stable under this sensitivity analysis.
- Retained all observations in the primary analysis rather than excluding potentially influential observations without justification.

### Team-level structure
- Compared observed and predicted injury rates across the 24 teams.
- Identified team-level residual variation as a potential area for further investigation.
- Recommended investigating within-team dependence using mixed-effects models in Week 11.

### Relevance to the group project
- Provides additional model selection and diagnostic evidence supporting Question 1.
- Supports retaining the age and training load interaction without additional polynomial terms.
- Calculated age-specific training load odds ratios and corresponding 95% confidence intervals.
- Produced reproducible R code, diagnostic figures and numerical results.
- R code and analytical workflow were developed with AI assistance and executed in RStudio.

## Week 6 - Poisson Regression - 13 December 


### Exploratory analysis
- Investigated goals scored and goals conceded across Ashford United's 46 league matches.
- Selected Poisson regression because both response variables are non-negative counts.
- Ashford scored an average of 1.739 goals at home compared with 0.870 away.
- Ashford conceded an average of 0.565 goals at home compared with 1.087 away.
- Centred opponent rank at 12.5 and expressed it in five-position units to improve interpretation.

### Model selection
- Fitted intercept-only, venue-only, rank-only, additive, interaction and quadratic Poisson models for both response variables.
- Compared candidate models using likelihood ratio tests and AIC.
- Found insufficient evidence to retain the venue and opponent rank interaction for goals scored (p = 0.548) or goals conceded (p = 0.715).
- The quadratic goals-scored model had a slightly lower AIC (131.98) than the additive model (133.43), although the likelihood ratio test gave p = 0.0633.
- Retained the additive model as the primary analysis for parsimony, while acknowledging uncertainty regarding the functional form of opponent rank.
- Compared log and square-root link functions.
- Retained the log link because of its convenient multiplicative interpretation and competitive model fit.

### Rate ratios and interpretation
- After adjusting for opponent rank, the expected number of goals scored at home was twice that away (rate ratio = 2.000, 95% CI: 1.169 to 3.421).
- A five-position increase in opponent rank was associated with a 31.2% increase in expected goals scored (95% CI for rate ratio: 1.085 to 1.587).
- The expected number of goals conceded at home was approximately 48% lower than away (rate ratio = 0.520, 95% CI: 0.266 to 1.016). However, the confidence interval includes one.
- A five-position increase in opponent rank was associated with a 22.8% reduction in expected goals conceded (rate ratio = 0.772, 95% CI: 0.611 to 0.974).
- These results represent statistical associations rather than causal effects.

### Dispersion and goodness of fit
- Calculated residual deviance, Pearson statistics and dispersion estimates.
- Goals scored had a Pearson dispersion estimate of 0.9904, close to the Poisson assumption.
- Goals conceded had a dispersion estimate of 0.5750, suggesting possible underdispersion.
- Fitted quasi-Poisson models to investigate the sensitivity of standard errors and statistical inference to dispersion.
- Implemented simulation-based goodness-of-fit checks using 999 simulated datasets per response.
- Recognised the limitations of asymptotic chi-squared goodness-of-fit tests when expected counts are small.
- Negative binomial regression was not prioritised because it addresses overdispersion rather than underdispersion.

### Exposure offsets
- Aggregated goal counts by venue and fitted Poisson models with the logarithm of matches played as an exposure offset.
- Recognised that individual match-level observations have equal exposure when the unit of analysis is one match.

### Influence and sensitivity analysis
- Examined standardised deviance residuals, Pearson residuals, leverage and Cook's distance.
- Identified the eight-goal home match against the lowest-ranked opponent as particularly influential.
- Temporarily excluded this observation to assess the stability of the scoring model.
- The home scoring rate ratio decreased from 2.000 to approximately 1.706.
- The five-position opponent rank rate ratio decreased from 1.312 to approximately 1.182.
- Both associations remained positive, but their statistical evidence weakened, indicating sensitivity to this observation.
- Retained all matches in the primary analysis because there was no evidence that the influential observation was erroneous.

### Relevance to the group project
- Provides additional model selection, diagnostic and uncertainty evidence for Question 2.
- Generated expected goal-count curves with 95% confidence intervals.
- Identified influential observations, possible underdispersion and the limited sample size as important limitations.
- Developed the R code and analytical workflow with AI assistance and executed the analysis in RStudio.

- ## Week 8 Farokh - Contingency Tables I - 13 December 


### Exploratory contingency tables
- Investigated associations between injury status, previous injuries, training load and playing position.
- Categorised previous injuries into none, one, and two or more.
- Constructed contingency tables and calculated observed frequencies, expected frequencies and row percentages.
- Calculated the Pearson chi-squared statistic manually and compared it with the R implementation.

### Statistical tests
- Found strong evidence of an association between previous injury history and current injury status (X-squared = 31.392, df = 2, p = 1.525e-7).
- Found evidence of an association between training load and injury status (p = 0.00718).
- Found insufficient evidence of a marginal association between playing position and injury status (p = 0.22334).
- Investigated Monte Carlo tests because small expected frequencies can affect the reliability of asymptotic tests.
- Calculated Cramer's V to assess association strength.
- Applied Holm correction to account for multiple exploratory comparisons.
- Injury history and training load remained statistically significant after Holm correction.

### Injury history and risk
- Observed injury rates increased with previous injury history:
  - No previous injuries: 10.85%.
  - One previous injury: 19.30%.
  - Two or more previous injuries: 32.47%.
- Relative to players without previous injuries, players with one previous injury had an estimated odds ratio of 1.965 (95% CI: 1.159 to 3.333).
- Players with two or more previous injuries had an estimated odds ratio of 3.951 (95% CI: 2.400 to 6.504).
- These estimates are unadjusted associations and should not be interpreted causally.
- Calculated exact binomial confidence intervals for injury proportions.

### Log-linear modelling
- Fitted intercept-only, main-effect, independence and saturated Poisson log-linear models.
- Compared models using likelihood ratio tests and AIC.
- Investigated fitted and expected cell frequencies.
- Examined interaction coefficients using differences of fitted log-means.
- Verified the equivalence between logistic regression coefficients and corresponding log-linear interaction coefficients.
- Compared numerical and categorical representations of previous injuries.
- The likelihood ratio test provided insufficient evidence of departure from a linear logit relationship (p = 0.8293).
- Retaining previous injuries as a numerical predictor is therefore a reasonable parsimonious option.

### Match venue and outcomes
- Classified match outcomes as wins, draws or losses.
- Ashford won 15 of 23 home matches compared with 7 of 23 away matches.
- The unadjusted Pearson test indicated an association between venue and match outcome (p = 0.03389).
- This association did not remain statistically significant after Holm correction.
- Investigated the odds of winning at home compared with away using Fisher's exact test.

### Limitations and relevance
- Two-way contingency tables describe marginal associations without controlling for other explanatory variables.
- Categorisation may discard information from numerical predictors.
- Potential within-team dependence may affect the independence assumption.
- Conditional associations will be investigated in Week 9.
- Provides supporting exploratory evidence for Questions 1 and 2.
- R code and analytical workflow were developed with AI assistance and executed in RStudio.

## Week 9 Farokh - Contingency Tables II - 13 December 


### Higher-order contingency tables
- Constructed three-way contingency tables involving training load, injury status, age group and previous injury history.
- Categorised age into 24 and under, 25-29, and 30 and over.
- Classified training load scores 1-3 as low and 4-5 as high.
- Recognised that these exploratory categorisation decisions may discard useful information.

### Marginal and conditional associations
- The marginal odds ratio for high versus low training load was 2.095 (95% CI: 1.391 to 3.155).
- Calculated age-specific odds ratios:
  - Age 24 and under: 1.167 (95% CI: 0.559 to 2.438).
  - Age 25-29: 2.722 (95% CI: 1.471 to 5.035).
  - Age 30 and over: 2.891 (95% CI: 1.108 to 7.544).
- The estimated association between training load and injury was stronger among older players, although the individual confidence intervals do not establish significant differences between age groups.

### Mantel-Haenszel analysis
- Calculated a common age-adjusted odds ratio of 2.075 (95% CI: 1.369 to 3.144).
- Adjusting for previous injury history separately produced an odds ratio of 2.104 (95% CI: 1.386 to 3.195).
- Recognised that common odds ratios summarise associations across strata under an assumption of approximate homogeneity.

### Hierarchical log-linear modelling
- Compared complete independence, joint independence, conditional independence, homogeneous association and saturated models.
- The likelihood ratio test comparing conditional independence with homogeneous association gave p = 0.000619.
- Found evidence of an association between training load and injury after accounting for age group.
- The homogeneous association model had the lowest AIC among the conditional independence, homogeneous association and saturated models:
  - Conditional independence: 97.922.
  - Homogeneous association: 88.203.
  - Saturated: 88.576.
- The homogeneous association model had a residual deviance of 3.627 on two degrees of freedom (p = 0.163).
- Found insufficient evidence to retain the three-way interaction in the grouped analysis.
- Examined observed and fitted cell frequencies and Pearson residuals.
- Produced a pairwise association graph, recognising that the graph alone does not distinguish homogeneous association from the saturated model.

### Logistic regression equivalence
- Compared log-linear interaction coefficients with corresponding logistic regression coefficients.
- Investigated adjustment for age and previous injury history simultaneously.
- The grouped age-training load interaction adjusted for injury history gave p = 0.115.
- Examined marginal and conditional associations for evidence of Simpson's paradox.
- No reversal of association was found in either stratification.
- Recognised that changes in odds ratios do not necessarily establish confounding because odds ratios are non-collapsible.

### Comparison with the original continuous model
- Revisited the original logistic regression using numerical age, training load and previous injury counts.
- The original age-training load interaction received substantially stronger statistical support (p = 0.000185).
- The continuous-predictor interaction model had an AIC of 535.297 compared with 551.757 for the grouped interaction model adjusted for grouped injury history.
- Retained the original numerical predictors for the primary Question 1 analysis.
- Recognised that grouping predictors can reduce information and statistical power.

### Limitations and relevance
- Categorisation thresholds were exploratory rather than externally established.
- The oldest age group has relatively few observations, contributing to wider confidence intervals.
- Associations should not be interpreted causally.
- Potential within-team dependence remains an important limitation.
- Provides additional justification for retaining the original continuous-variable injury model in Question 1.
- R code and analytical workflow were developed with AI assistance and executed in RStudio.

- ## Week 10 - Specialised Models - 13 December 


### Ordinal response modelling
- Classified match outcomes into three naturally ordered categories: loss, draw and win.
- Selected proportional odds logistic regression to exploit the ordering of match outcomes.
- Ashford won 15 of 23 home matches compared with 7 of 23 away matches.
- Centred opponent rank at 12.5 and expressed it in five-position units.

### Model selection
- Compared venue-only, rank-only, additive, interaction and quadratic proportional odds models.
- The additive model had the lowest AIC among the candidate models:
  - Venue only: 95.816.
  - Rank only: 96.498.
  - Additive: 90.873.
  - Interaction: 92.597.
  - Quadratic: 92.860.
- Found insufficient evidence to retain the venue-rank interaction (p = 0.600).
- Found insufficient evidence to retain the quadratic rank term (p = 0.910).
- Retained the additive proportional odds model for parsimony and interpretation.
- Compared the ordinal model with multinomial logistic regression (AIC = 93.115).
- The ordinal model achieved a lower AIC while requiring fewer parameters.

### Odds ratios and interpretation
- Home matches were associated with higher odds of achieving a better outcome after adjustment for opponent rank.
- The estimated proportional odds ratio for home versus away was 5.253 (95% CI: 1.538 to 17.940).
- A five-position increase in opponent rank was associated with an odds ratio of 1.804 (95% CI: 1.140 to 2.855).
- Higher numerical opponent rank represents a weaker opponent.
- Recognised the substantial uncertainty associated with the relatively small match dataset.
- Calculated predicted probabilities of losses, draws and wins across opponent ranks.

### Proportional odds assumption
- Fitted separate binary logistic models for avoiding defeat and winning.
- Compared threshold-specific coefficients with the proportional odds estimates.
- Recognised that the threshold-specific estimates are correlated because they use the same observations.
- Treated these comparisons as descriptive diagnostics rather than a formal test of proportional odds.
- Calculated ranked probability scores for the ordinal and multinomial models.
- Recognised that in-sample prediction scores do not establish performance on unseen matches.

### Matched-pair analysis
- Verified that each of the 23 opponents was played once at home and once away.
- Matched fixtures using opponent rank.
- Eleven opponents were beaten only at home, while three were beaten only away.
- The exact McNemar test for wins versus non-wins gave p = 0.05737.
- The estimated matched odds ratio was 3.667.
- Compared all ordered match outcomes:
  - Better outcome at home: 12 opponents.
  - Worse outcome at home: 3 opponents.
  - Unchanged outcome: 8 opponents.
- The exact paired sign test gave p = 0.03516.
- Recognised that the two tests address different hypotheses and reported both results.
- The paired analyses provide supplementary evidence of home advantage, although statistical evidence depends on the outcome definition.

### Symmetry and bootstrap analysis
- Fitted a Poisson log-linear symmetry model to paired match outcomes.
- Implemented a simulation-based symmetry test to address sparse cell frequencies.
- Implemented 499 opponent-level bootstrap resamples, retaining home and away fixtures together.
- Used bootstrap intervals to investigate sensitivity to potential within-opponent dependence.
- Recognised the limitations of having only 23 opponent clusters.

### Limitations and relevance
- Ordinal outcomes discard information about the number of goals scored and conceded.
- Opponent rank is measured at the end of the season and should not be interpreted as an independent causal determinant.
- Multiple exploratory tests require cautious interpretation.
- A full Bradley-Terry league ranking was not attempted because the dataset contains only Ashford's fixtures rather than all league contests.
- The specialised models provide supplementary evidence for Question 2 without replacing the primary Poisson regression analysis.
- R code and analytical workflow were developed with AI assistance and executed in RStudio.

## Week 11 - Generalised Linear Mixed Models - 13 December 


### Motivation
- Investigated potential dependence between players belonging to the same team.
- Extended previous injury risk and playing-time models to account for team-level clustering.
- Compared ordinary regression models with mixed-effects alternatives rather than assuming that more complex models are necessarily preferable.

### Question 1 - Injury risk
- Revisited the logistic regression model incorporating age, training load, their interaction and previous injuries.
- Fitted binomial mixed-effects models with team-specific random intercepts.
- Compared additive and interaction models.
- Examined AIC, variance components and model singularity.
- Calculated the latent-scale intraclass correlation coefficient.
- Compared fixed-effect estimates and standard errors between ordinary and mixed-effects logistic regression.
- Investigated whether accounting for team membership changes the substantive conclusions.

### Cluster-adjusted inference
- Implemented team-clustered sandwich standard errors as an additional sensitivity analysis.
- Applied a finite-sample correction and used 23 degrees of freedom for approximate inference.
- Calculated age-specific training load odds ratios with cluster-adjusted 95% confidence intervals.
- Recognised that estimating a near-zero random-effect variance would not establish complete independence.

### Mixed-model predictions
- Compared conditional predictions incorporating team random effects with predictions for a typical team.
- Calculated population-averaged injury probabilities through numerical integration over the random-effect distribution.
- Examined predicted team-level random intercepts.

### Question 3 - Playing time
- Revisited the linear regression model incorporating playing position and training load.
- Fitted random-intercept and random-slope linear mixed models.
- Investigated whether the relationship between training load and playing time varies across teams.
- Used maximum likelihood for AIC comparisons.
- Refitted the random-intercept model using restricted maximum likelihood to estimate variance components.
- Calculated between-team and within-team variance and intraclass correlation.
- Compared ordinary and mixed-model coefficient estimates.

### Partial pooling and diagnostics
- Investigated shrinkage of team-level adjustments through partial pooling.
- Examined residuals against fitted values, residual distributions by position and normal QQ plots.
- Investigated random-effect distributions where the estimated variance permitted meaningful assessment.
- Recognised that singular fits and convergence warnings require statistical interpretation.

### Limitations and model selection
- Only 24 team clusters are available.
- Testing zero random-effect variance involves a boundary parameter and requires non-standard inference.
- Cluster-adjusted standard errors remain approximate.
- Prefer parsimonious models unless the numerical results and diagnostics justify additional complexity.
- Final model selection should be confirmed against the saved numerical results.
- Associations should not be interpreted causally.

### Relevance to the group project
- Provides evidence for assessing team-level dependence in Questions 1 and 3.
- Extends previous analyses through mixed-effects modelling and sensitivity analysis.
- Produced reproducible code, diagnostic figures and numerical results.
- R code and analytical workflow were developed with AI assistance and executed in RStudio.

## Week 12 - Preliminary Results Review - Farokh (13 December 2026)

### Verification of previous analyses

- Reviewed the saved R scripts, numerical results and selected diagnostic figures with AI assistance.
- Compared the principal numerical findings against the existing decision notes.

### Question 1 - Injury risk

- The logistic interaction model achieved an AIC of 535.297 compared with 547.270 for the additive model.
- The team random-intercept model estimated zero between-team variance and achieved an AIC of 537.297.
- The age-training load interaction remained statistically significant using team-clustered standard errors (p = 0.000771).
- At age 30, a one-unit increase in training load was associated with an estimated odds ratio of 2.17 (cluster-adjusted 95% CI: 1.51 to 3.11).
- At age 20, the corresponding odds ratio was 0.71 (95% CI: 0.47 to 1.07).
- The interaction model remains a reasonable preliminary choice, subject to comparison with alternative models investigated by other group members.

### Question 2 - Match performance

- The Poisson model for goals scored had a Pearson dispersion estimate of 0.9904.
- The simulation-based Pearson goodness-of-fit test gave p = 0.978 for goals scored.
- Goals conceded exhibited evidence of underdispersion, with a dispersion estimate of 0.5750 and simulation-based Pearson p-value of 0.008.
- Quasi-Poisson results provide an additional sensitivity analysis.
- All 499 opponent-level ordinal regression bootstrap fits completed successfully.
- The bootstrap confidence interval for the home venue odds ratio was 1.64 to 27.77.
- The group should agree whether ordinal match outcomes or goal counts are the primary response for the final report.

### Question 3 - Playing time

- The ordinary linear model achieved an AIC of 9707.756, compared with 9707.969 for the random-intercept model and 9711.818 for the random-slope model.
- The random-slope model was singular.
- The estimated intraclass correlation from the random-intercept model was approximately 2%.
- The training load coefficient remained similar between ordinary linear regression and the REML random-intercept model (143.54 and 140.65 minutes respectively).
- Retain the ordinary linear model as a preliminary choice, using mixed-effects models to demonstrate robustness.
- Acknowledge potential non-constant residual variance and the bounded playing-time response.

### Proposed report strategy

- Prioritise clear model justification, effect estimates, confidence intervals and diagnostic evidence.
- Use supplementary analyses selectively because of the four-page report limit.
- Discuss the final model choices with the group before submission.
- Retain exploratory and discarded analyses in the shared workspace for transparency.
- Interpret results as associations rather than causal relationships.

These are preliminary recommendations for group discussion, not agreed collective decisions.
