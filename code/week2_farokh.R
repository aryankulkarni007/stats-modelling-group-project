# MTH6134 Statistical Modelling II
# Group Project - Week 2
# Normal Linear Regression
# Farokh
# Catch-up analysis - 13 December 2026

# 1. Import the datasets

players <- read.csv("league_players.csv")
matches <- read.csv("ashford_matches.csv")

# 2. Explore the datasets

head(players)
head(matches)

dim(players)
dim(matches)

str(players)
str(matches)

summary(players)
summary(matches)

# Check for missing values

colSums(is.na(players))
colSums(is.na(matches))

# 3. Classify variables

# Nominal: team, position, home_away
# Ordinal: training_load, opponent_rank
# Binary: injured
# Discrete numerical: age, minutes_played,
# prev_injuries, goals_scored, goals_conceded
# Continuous: bmi

players$team <- factor(players$team)

players$position <- factor(
  players$position,
  levels = c("DEF", "MID", "FWD", "GK")
)

matches$home_away <- factor(matches$home_away)

# 4. Summary statistics

mean(players$age)
mean(players$minutes_played)
sd(players$minutes_played)

table(players$position)
table(players$injured)
table(matches$home_away)

tapply(players$minutes_played,
       players$position, mean)

tapply(matches$goals_scored,
       matches$home_away, mean)

# 5. Exploratory plots

par(mfrow = c(2, 2))

hist(players$minutes_played,
     main = "Distribution of playing time",
     xlab = "Minutes played",
     col = "lightblue")

boxplot(minutes_played ~ position,
        data = players,
        main = "Playing time by position",
        xlab = "Position",
        ylab = "Minutes played",
        col = "lightblue")

plot(players$age, players$minutes_played,
     main = "Playing time against age",
     xlab = "Age (years)",
     ylab = "Minutes played",
     pch = 16,
     col = "steelblue")

boxplot(minutes_played ~ training_load,
        data = players,
        main = "Playing time by training load",
        xlab = "Training load",
        ylab = "Minutes played",
        col = "lightblue")

par(mfrow = c(1, 1))

# 6. Simple linear regression

model1 <- lm(minutes_played ~ age,
             data = players)

summary(model1)
confint(model1)

plot(players$age, players$minutes_played,
     main = "Simple linear regression",
     xlab = "Age (years)",
     ylab = "Minutes played",
     pch = 16,
     col = "steelblue")

abline(model1, col = "red", lwd = 2)

# 7. Multiple linear regression

# Full model including all available player characteristics

model2 <- lm(minutes_played ~ age + position +
               training_load + prev_injuries +
               bmi + injured,
             data = players)

summary(model2)
confint(model2)

# Test the contribution of each explanatory variable

drop1(model2, test = "F")

# 8. Model selection

# Remove age, previous injuries and BMI

model3 <- lm(minutes_played ~ position +
               training_load + injured,
             data = players)

summary(model3)

# Compare the reduced and full models

anova(model3, model2)

# Investigate whether injury status is needed

model4 <- lm(minutes_played ~ position +
               training_load,
             data = players)

anova(model4, model3)

summary(model4)
confint(model4)

# Compare models using AIC

AIC(model1, model2, model3, model4)

# 9. Investigate an interaction

# Does the relationship between training load and
# playing time differ according to playing position?

interaction.plot(
  players$training_load,
  players$position,
  players$minutes_played,
  xlab = "Training load",
  ylab = "Mean minutes played",
  trace.label = "Position",
  col = c("blue", "red", "darkgreen", "purple"),
  lwd = 2
)

model5 <- lm(minutes_played ~
               position * training_load,
             data = players)

summary(model5)

# F-test for the interaction

anova(model4, model5)

# Compare all five models

AIC(model1, model2, model3, model4, model5)

# Examine coefficients and confidence intervals
# for the simpler additive model

summary(model4)
confint(model4)

# 10. Check training load as a categorical variable

model6 <- lm(minutes_played ~ position +
               factor(training_load),
             data = players)

summary(model6)
anova(model4, model6)

AIC(model1, model2, model3,
    model4, model5, model6)

# 11. Preferred model

final_model <- model4

summary(final_model)
confint(final_model)

# 12. Model diagnostics

par(mfrow = c(2, 2))

plot(final_model, which = c(1, 2, 3, 5))

par(mfrow = c(1, 1))

# Studentised residuals, leverage and Cook's distance

n <- nobs(final_model)
p <- length(coef(final_model))

student_res <- rstudent(final_model)
leverage <- hatvalues(final_model)
cook <- cooks.distance(final_model)

# Identify potentially unusual observations

outliers <- which(abs(student_res) > 3)
high_leverage <- which(leverage > 2 * p / n)
influential <- which(cook > 8 / (n - 2 * p))

outliers
high_leverage
influential

players[influential, ]

# Cook's distance plot

plot(cook,
     type = "h",
     main = "Cook's distance",
     xlab = "Observation",
     ylab = "Cook's distance")

abline(h = 8 / (n - 2 * p),
       col = "red", lty = 2)

# 13. Sensitivity analysis

# Check whether influential observations substantially
# change the estimated regression coefficients.
# Retain all observations in the primary analysis.

sensitivity_model <- lm(
  minutes_played ~ position + training_load,
  data = players,
  subset = !(seq_len(nrow(players)) %in% influential)
)

cbind(
  Original = coef(final_model),
  Sensitivity = coef(sensitivity_model)
)

# 14. Box-Cox transformation

# Calculate the profile log-likelihood across lambda
# values using the Box-Cox transformation.

y <- players$minutes_played
X <- model.matrix(final_model)

lambda_grid <- seq(-0.5, 2.5, by = 0.01)

profile_ll <- sapply(lambda_grid, function(lambda) {

  if (abs(lambda) < 0.000001) {
    transformed_y <- log(y)
  } else {
    transformed_y <- (y^lambda - 1) / lambda
  }

  rss <- sum(lm.fit(X, transformed_y)$residuals^2)

  -length(y) / 2 * log(rss / length(y)) +
    (lambda - 1) * sum(log(y))
})

best_lambda <- lambda_grid[which.max(profile_ll)]

cutoff <- max(profile_ll) -
  qchisq(0.95, df = 1) / 2

lambda_CI <- range(
  lambda_grid[profile_ll >= cutoff]
)

best_lambda
lambda_CI

plot(lambda_grid, profile_ll,
     type = "l",
     lwd = 2,
     main = "Box-Cox profile log-likelihood",
     xlab = expression(lambda),
     ylab = "Profile log-likelihood")

abline(h = cutoff, col = "red", lty = 2)
abline(v = 1, col = "darkgreen", lty = 2)
abline(v = best_lambda, col = "blue", lty = 2)

# If the confidence interval includes lambda = 1,
# retaining the original scale is reasonable.

# 15. Confidence and prediction intervals

new_players <- data.frame(
  position = factor(
    c("DEF", "MID", "FWD", "GK"),
    levels = levels(players$position)
  ),
  training_load = rep(3, 4)
)

# Confidence intervals for mean playing time

mean_predictions <- predict(
  final_model,
  newdata = new_players,
  interval = "confidence",
  level = 0.95
)

# Prediction intervals for individual players

individual_predictions <- predict(
  final_model,
  newdata = new_players,
  interval = "prediction",
  level = 0.95
)

cbind(new_players, round(mean_predictions, 2))

cbind(new_players,
      round(individual_predictions, 2))

# 16. Additional model limitations

# Examine the observed bounds of playing time

range(players$minutes_played)

sum(players$minutes_played ==
      max(players$minutes_played))

range(fitted(final_model))

# Compare residual variation across positions

tapply(residuals(final_model),
       players$position, sd)

# Explore possible differences between teams

team_residuals <- tapply(
  residuals(final_model),
  players$team,
  mean
)

sort(team_residuals)

# Team-level dependence will be investigated
# later using mixed-effects models.

# 17. Save exploratory figures

dir.create("outputs", showWarnings = FALSE)

png("outputs/week2_exploration_farokh.png",
    width = 1800, height = 1400, res = 180)

par(mfrow = c(2, 2))

hist(players$minutes_played,
     main = "Distribution of playing time",
     xlab = "Minutes played",
     col = "lightblue",
     border = "white")

boxplot(minutes_played ~ position,
        data = players,
        main = "Playing time by position",
        xlab = "Position",
        ylab = "Minutes played",
        col = "lightblue")

plot(players$age, players$minutes_played,
     main = "Playing time and age",
     xlab = "Age (years)",
     ylab = "Minutes played",
     pch = 16,
     col = adjustcolor("steelblue", 0.5))

abline(model1, col = "red", lwd = 2)

boxplot(minutes_played ~ training_load,
        data = players,
        main = "Playing time by training load",
        xlab = "Training load",
        ylab = "Minutes played",
        col = "lightblue")

dev.off()

# 18. Save model diagnostic plots

png("outputs/week2_diagnostics_farokh.png",
    width = 1800, height = 1400, res = 180)

par(mfrow = c(2, 2))

plot(final_model, which = c(1, 2, 3, 5))

dev.off()

# 19. Save Box-Cox profile

png("outputs/week2_boxcox_farokh.png",
    width = 1400, height = 1000, res = 180)

plot(lambda_grid, profile_ll,
     type = "l",
     lwd = 2,
     main = "Box-Cox profile log-likelihood",
     xlab = expression(lambda),
     ylab = "Profile log-likelihood")

abline(h = cutoff, col = "red", lty = 2)
abline(v = 1, col = "darkgreen", lty = 2)
abline(v = best_lambda, col = "blue", lty = 2)

legend("bottomright",
       legend = c("95% cutoff",
                  "Original scale",
                  "Estimated lambda"),
       col = c("red", "darkgreen", "blue"),
       lty = 2,
       bty = "n")

dev.off()

# 20. Save interaction plot

png("outputs/week2_interaction_farokh.png",
    width = 1400, height = 1000, res = 180)

interaction.plot(
  players$training_load,
  players$position,
  players$minutes_played,
  xlab = "Training load",
  ylab = "Mean minutes played",
  trace.label = "Position",
  col = c("blue", "red", "darkgreen", "purple"),
  lwd = 2
)

dev.off()

# 21. Explore and save match data plots

png("outputs/week2_matches_farokh.png",
    width = 1800, height = 1400, res = 180)

par(mfrow = c(2, 2))

barplot(table(matches$goals_scored),
        main = "Goals scored",
        xlab = "Number of goals",
        ylab = "Frequency",
        col = "lightblue")

barplot(table(matches$goals_conceded),
        main = "Goals conceded",
        xlab = "Number of goals",
        ylab = "Frequency",
        col = "lightblue")

boxplot(goals_scored ~ home_away,
        data = matches,
        main = "Goals scored by venue",
        xlab = "Venue",
        ylab = "Goals scored",
        col = "lightblue")

plot(matches$opponent_rank,
     matches$goals_scored,
     main = "Goals and opponent rank",
     xlab = "Opponent rank",
     ylab = "Goals scored",
     pch = 16,
     col = "steelblue")

dev.off()

# 22. Save numerical results

writeLines(capture.output({

  cat("MTH6134 - WEEK 2\n")
  cat("Author: Farokh\n")
  cat("Normal Linear Regression\n\n")

  cat("DATASET DIMENSIONS\n")
  print(dim(players))
  print(dim(matches))

  cat("\nMISSING VALUES\n")
  print(colSums(is.na(players)))
  print(colSums(is.na(matches)))

  cat("\nPLAYER SUMMARY\n")
  print(summary(players))

  cat("\nMATCH SUMMARY\n")
  print(summary(matches))

  cat("\nSIMPLE MODEL\n")
  print(summary(model1))

  cat("\nFULL MODEL\n")
  print(summary(model2))
  print(drop1(model2, test = "F"))

  cat("\nMODEL SELECTION\n")
  print(anova(model3, model2))
  print(anova(model4, model3))
  print(anova(model4, model5))
  print(anova(model4, model6))

  print(AIC(model1, model2, model3,
            model4, model5, model6))

  cat("\nFINAL MODEL\n")
  print(summary(final_model))

  cat("\n95% CONFIDENCE INTERVALS\n")
  print(confint(final_model))

  cat("\nDIAGNOSTICS\n")
  cat("Potential outliers:\n")
  print(outliers)

  cat("High leverage observations:\n")
  print(high_leverage)

  cat("Potentially influential observations:\n")
  print(influential)

  cat("\nSENSITIVITY ANALYSIS\n")
  print(cbind(
    Original = coef(final_model),
    Sensitivity = coef(sensitivity_model)
  ))

  cat("\nBOX-COX TRANSFORMATION\n")
  cat("Estimated lambda:", best_lambda, "\n")
  cat("Approximate 95% confidence interval:\n")
  print(lambda_CI)

  cat("\nMEAN PREDICTIONS\n")
  print(cbind(new_players,
              round(mean_predictions, 2)))

  cat("\nINDIVIDUAL PREDICTIONS\n")
  print(cbind(new_players,
              round(individual_predictions, 2)))

  cat("\nMODEL LIMITATIONS\n")
  cat("Observed playing time range:\n")
  print(range(players$minutes_played))

  cat("Number at observed maximum:\n")
  print(sum(players$minutes_played ==
              max(players$minutes_played)))

  cat("Residual SD by position:\n")
  print(tapply(residuals(final_model),
               players$position, sd))

  cat("Mean residual by team:\n")
  print(sort(team_residuals))

  cat("\nSESSION INFORMATION\n")
  print(sessionInfo())

}), "outputs/week2_results_farokh.txt")

# 23. Confirm files have been saved

list.files("outputs", pattern = "^week2_")

cat("\nWeek 2 analysis completed successfully.\n")

