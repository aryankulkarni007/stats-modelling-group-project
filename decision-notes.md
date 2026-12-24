# Decision notes: Final Group Report

## Question 1: Which players are most at risk of injury, and does training load matter equally at all ages?

- **Decision:** logistic regression with training load, age, previous injuries and a load x age interaction.
- **Why:** the response is injured or not. Adding the interaction clearly improved the model (likelihood ratio test 13.97 on 1 df, p < 0.001; AIC 547.3 to 535.3).
- **Not added:** BMI, position and minutes played (p = 0.77), and club (p = 0.57). Curved age and factor versions of load and previous injuries did not improve the model either.
- **Decision:** keep the simpler model instead of adding load x previous injuries.
- **Why:** the evidence for the extra term was weak (p = 0.061) and the main estimates barely changed. The larger model did fit better in the Hosmer-Lemeshow test, so we report it as a check.
- **Limitation we report:** the chosen model shows lack of fit with ten risk groups (p = 0.003), mostly among young players on moderate to heavy loads. We do not read the result as heavy training protecting young players.
- **Difference from Aryan's draft:** His draft used an age threshold model in which training load mattered above age 25 (AIC 532.4). The final report instead uses a continuous load × age interaction, which allows the relationship between training load and injury odds to vary gradually with age.

## Question 2: How are venue and opponent strength related to Ashford's goals?

- **Decision:** separate Poisson models for goals scored and goals conceded, each with venue and opponent rank.
- **Why:** goals are counts, and every match is the same length, so no offset is needed. Both terms were worth keeping for goals scored (venue p = 0.009, rank p = 0.004) and conceded (p = 0.0496 and 0.027).
- **Not added:** a venue x rank interaction (p = 0.55 scored, 0.72 conceded) or a curved rank effect for goals scored (p = 0.063, and no sign of it without the 8-0 match).
- **Decision:** keep the 8-0 win in the main model and also report the results without it.
- **Why:** it is a genuine result, but it is very influential. Without it, the home rate ratio for goals scored falls from 2.00 to 1.71 (p = 0.058).
- **Decision:** do not use a chi-squared test of the deviance.
- **Why:** all the fitted counts are below 5, so the test is unreliable. We used dispersion, residuals and zero counts instead.
- **Decision:** use quasi-Poisson only as a check for goals conceded.
- **Why:** goals conceded look underdispersed (0.57), but 46 matches is too few to be sure. The Poisson intervals are the more cautious choice.
- **Extra check:** comparing home and away goals against the same opponents also gave a rate ratio of 2.00.

## Question 3: What is playing time linked to?

- **Decision:** a normal linear model with position and training load.
- **Why:** minutes played is continuous and roughly symmetric. Age, age squared, previous injuries, BMI and injury could be removed together (p = 0.70).
- **Not added:** a position x load interaction (p = 0.18), load as separate levels (p = 0.75) or club (p = 0.054).
- **Limitation we report:** the model explains 28% of the variation, so it describes averages and not individual players. It also fits poorly near the maximum possible minutes.

## All questions

- **Decision:** use likelihood ratio tests (F-tests for Question 3) at the 5% level, with AIC as support only.
- **Decision:** report models without random effects, and use random intercepts for club or opponent as checks.
- **Why:** the club variance was zero for injury and small for minutes (about 2%), and the opponent effect did not change the home rate ratio for goals scored.
- **Decision:** describe the results as associations, not causes, because the data are observational and simulated.
