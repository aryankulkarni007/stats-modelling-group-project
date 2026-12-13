## 3 December 2026 – Farokh

- Prepared a preliminary report draft for Question 1 based on the group's existing statistical analyses.
- Ran binomial logistic regression models for player injury risk.
- Investigated an alternative model treating training load as a categorical variable.
- Compared the models using AIC and likelihood ratio tests.
- Calculated odds ratios and 95% confidence intervals.
- Produced an exploratory graph showing injury rates by previous injuries.
- Uploaded the R script, graph and statistical results.
- Documented preliminary model selection decisions and findings.

## 9 December 2026 – Farokh

- Prepared and uploaded a preliminary report draft for Question 2, building on the group's existing analyses with Ai assistance.
- Ran ordinal logistic regression models in RStudio to investigate the association between venue, opponent rank and match outcomes.
- Compared alternative models using AIC and likelihood ratio tests.
- Investigated an interaction between venue and opponent rank.
- Calculated odds ratios, confidence intervals and predicted match outcome probabilities.
- Ran proportional odds diagnostics and an opponent-clustered bootstrap sensitivity analysis.
- Generated two graphs showing observed match outcomes and predicted win probabilities.
- Uploaded the R script, statistical results and graphs.
- Documented preliminary model selection decisions, findings and limitations.
-  Reviewed the Question 2 analysis against the module lecture materials with Ai assistance.
- Ran an additional proportional odds diagnostic using separate binary logistic regression models and updated the R script, statistical outputs and preliminary report draft.

- ## 9 December 2026 – Farokh – Question 3

- Prepared a preliminary report draft for Question 3 with Ai assistance.
- Ran linear regression and mixed-effects models in RStudio.
- Compared candidate models using AIC and F-tests.
- Investigated nonlinear age effects and alternative representations of training load.
- Ran regression diagnostics and influential observation sensitivity analysis.
- Investigated club-level differences using random-intercept and fixed-effects models.
- Conducted an additional analysis of injury status and playing time.
- Generated exploratory, predictive and diagnostic graphs.
- Uploaded the R script, statistical results, graphs and preliminary report draft.
- Documented the modelling decisions, findings and limitations.

## Week 2 - Farokh (13 December 2026)

- Completed the Week 2 normal linear regression catch-up analysis using AI-assisted R code.
- Conducted exploratory analysis of both group project datasets, including variable classification, descriptive statistics and missing value checks.
- Produced exploratory visualisations for player characteristics and match outcomes.
- Fitted six candidate normal linear regression models for player playing time.
- Compared models using AIC and nested F-tests.
- Investigated interaction effects and alternative representations of training load.
- Conducted residual diagnostics, leverage checks, Cook's distance analysis and sensitivity analysis.
- Investigated the suitability of a Box-Cox transformation.
- Calculated coefficient confidence intervals and confidence and prediction intervals for playing time.
- Generated a reproducible R script, five figures and a numerical results file.
- Documented model selection, statistical findings and limitations relevant to Question 3.

## Week 3 - Farokh (13 December 2026)

- Completed the introduction to generalised linear models catch-up analysis using AI-assisted R code.
- Investigated suitable response distributions and link functions for both datasets.
- Compared normal linear regression with Gaussian GLMs.
- Compared linear probability models with binomial logistic regression.
- Fitted Poisson regression models for goals scored and conceded.
- Investigated preliminary Pearson dispersion estimates.
- Implemented the Poisson IWLS algorithm manually.
- Compared coefficient estimates and standard errors against R's glm() implementation.
- Examined convergence and the score equations.
- Generated a reproducible R script, three figures and a numerical results file.
- Documented findings relevant to all three group research questions.

- ## Week 5 - Farokh (13 December 2026)

- Completed the Week 5 residuals and diagnostics catch-up analysis using AI-assisted R code.
- Revisited the Week 4 logistic regression models for player injury risk.
- Compared additive, interaction and quadratic models using likelihood ratio tests and AIC.
- Investigated nonlinear relationships involving age, training load and previous injuries.
- Produced Pearson and deviance residual plots.
- Implemented binned residual analysis using base R.
- Investigated model calibration and calculated Brier scores.
- Examined observation leverage, Cook's distance and potentially influential observations.
- Conducted a sensitivity analysis to assess the stability of regression coefficients.
- Investigated differences between observed and predicted injury rates across teams.
- Calculated age-specific training load odds ratios with 95% confidence intervals.
- Generated a reproducible R script, five diagnostic figures and a numerical results file.
- Documented additional statistical evidence and limitations relevant to Question 1.

- ## Week 6 - Farokh (13 December 2026)

- Completed the Week 6 Poisson regression catch-up analysis using AI-assisted R code.
- Investigated distributions of goals scored and goals conceded.
- Compared home and away scoring and conceding rates.
- Fitted competing Poisson regression models incorporating venue, opponent rank, interactions and quadratic terms.
- Conducted model selection using likelihood ratio tests and AIC.
- Compared log and square-root link functions.
- Calculated adjusted rate ratios and 95% confidence intervals.
- Investigated conditional dispersion and fitted quasi-Poisson sensitivity models.
- Implemented Poisson exposure-offset models using aggregated match counts.
- Conducted residual diagnostics, leverage checks and Cook's distance analysis.
- Investigated the sensitivity of regression estimates to influential matches.
- Implemented simulation-based goodness-of-fit checks using 999 simulations per response.
- Generated expected goal-count predictions with confidence intervals.
- Produced a reproducible R script, six figures and a numerical results file.
- Documented additional statistical findings and limitations relevant to Question 2.

## Week 8 - Farokh (13 December 2026)

- Completed the Week 8 contingency tables catch-up analysis using AI-assisted R code.
- Constructed contingency tables for injury history, training load, playing position and match outcomes.
- Manually calculated expected frequencies and Pearson chi-squared statistics.
- Conducted Pearson, likelihood ratio and Monte Carlo association tests.
- Calculated Cramer's V and Holm-adjusted p-values.
- Investigated standardised cell residuals.
- Fitted competing Poisson log-linear models.
- Examined interactions using differences of fitted log-means.
- Verified the equivalence of logistic and log-linear coefficient estimates.
- Calculated injury odds ratios and 95% confidence intervals.
- Compared numerical and categorical representations of previous injuries.
- Calculated injury probabilities with exact binomial confidence intervals.
- Investigated associations between match venue and match outcomes.
- Produced a reproducible R script, four figures and a numerical results file.
- Documented statistical findings and limitations relevant to Questions 1 and 2.

## Week 9 - Farokh (13 December 2026)

- Completed the Week 9 higher-order contingency tables catch-up analysis using AI-assisted R code.
- Constructed three-way contingency tables involving age, training load, injury status and previous injury history.
- Investigated marginal and conditional associations.
- Calculated stratum-specific odds ratios and 95% confidence intervals.
- Conducted Mantel-Haenszel tests and calculated adjusted odds ratios.
- Fitted hierarchical Poisson log-linear models.
- Investigated complete, joint and conditional independence structures.
- Compared homogeneous association and saturated models using likelihood ratio tests and AIC.
- Examined fitted cell frequencies and residual diagnostics.
- Investigated the equivalence between logistic and log-linear model coefficients.
- Examined potential Simpson's paradox reversals.
- Compared grouped and original numerical-predictor logistic regression models.
- Investigated the limitations of categorising numerical predictors.
- Produced a reproducible R script, four figures and a numerical results file.
- Documented additional statistical evidence supporting Question 1.

## Week 10 - Farokh (13 December 2026)

- Completed the Week 10 specialised models catch-up analysis using AI-assisted R code.
- Classified football match outcomes as ordered categories.
- Fitted competing proportional odds regression models.
- Conducted model selection using AIC and likelihood ratio tests.
- Calculated adjusted proportional odds ratios and 95% confidence intervals.
- Investigated the proportional odds assumption using threshold-specific logistic regression models.
- Compared ordinal and multinomial logistic regression.
- Calculated predicted match outcome probabilities and ranked probability scores.
- Verified and constructed matched home-away opponent pairs.
- Conducted McNemar and exact paired sign tests.
- Calculated matched odds ratios and confidence intervals.
- Investigated symmetry using log-linear modelling and simulation.
- Implemented opponent-level bootstrap sensitivity analysis.
- Assessed the suitability and limitations of Bradley-Terry modelling for the available dataset.
- Produced a reproducible R script, four figures and a numerical results file.
- Documented additional statistical findings and limitations relevant to Question 2.

## Week 11 - Farokh (13 December 2026)

- Completed the Week 11 mixed-effects modelling catch-up analysis using AI-assisted R code.
- Investigated potential within-team dependence.
- Fitted binomial random-intercept models for player injury risk.
- Compared ordinary and mixed-effects logistic regression.
- Investigated random-effect variance and model singularity.
- Calculated latent-scale intraclass correlation.
- Implemented team-clustered standard errors.
- Calculated age-specific odds ratios with cluster-adjusted confidence intervals.
- Investigated conditional and population-averaged predictions.
- Fitted random-intercept and random-slope models for playing time.
- Investigated maximum likelihood and restricted maximum likelihood estimation.
- Examined variance components and partial pooling.
- Produced mixed-model residual and QQ diagnostics.
- Investigated the limitations of mixed-effects modelling.
- Produced a reproducible R script, four figures and a numerical results file.
- Documented additional statistical evidence relevant to Questions 1 and 3.
