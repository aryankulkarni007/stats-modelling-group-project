# MTH6134 Statistical Modelling II
# Question 3: Player playing time
# Farokh

library(lme4)

# 1. Load and prepare the data

players <- read.csv("league_players.csv")

players$position <- factor(
  players$position,
  levels = c("DEF", "MID", "FWD", "GK")
)

players$team <- factor(players$team)
players$age_c <- players$age - 25

# 2. Exploratory analysis

print(dim(players))
print(summary(players))
print(colSums(is.na(players)))

position_summary <- aggregate(
  minutes_played ~ position,
  data = players,
  FUN = mean
)

training_summary <- aggregate(
  minutes_played ~ training_load,
  data = players,
  FUN = mean
)

ceiling_table <- table(
  players$position,
  players$minutes_played == 3960
)

print(position_summary)
print(training_summary)
print(ceiling_table)

# 3. Fit linear regression models

model_null <- lm(
  minutes_played ~ 1,
  data = players
)

model_full <- lm(
  minutes_played ~ position + training_load +
    age_c + prev_injuries + bmi,
  data = players
)

model_add <- lm(
  minutes_played ~ position + training_load,
  data = players
)

model_int <- lm(
  minutes_played ~ position * training_load,
  data = players
)

model_cat <- lm(
  minutes_played ~ position + factor(training_load),
  data = players
)

# 4. Additional analysis: nonlinear age

model_age_linear <- lm(
  minutes_played ~ position + training_load + age_c,
  data = players
)

model_age_quad <- lm(
  minutes_played ~ position + training_load +
    age_c + I(age_c^2),
  data = players
)

# 5. Model selection using AIC and F-tests

aic_results <- AIC(
  model_null,
  model_full,
  model_add,
  model_int,
  model_cat,
  model_age_linear,
  model_age_quad
)

full_test <- anova(model_add, model_full)
interaction_test <- anova(model_add, model_int)
categorical_test <- anova(model_add, model_cat)
age_test <- anova(model_add, model_age_quad)
quadratic_test <- anova(
  model_age_linear, model_age_quad
)

print(aic_results)
print(full_test)
print(interaction_test)
print(categorical_test)
print(age_test)
print(quadratic_test)

# 6. Selected linear regression model

print(summary(model_add))
print(confint(model_add))

# 7. Diagnostics following Week 1 lectures

student_residuals <- rstudent(model_add)
leverage <- hatvalues(model_add)
cooks_d <- cooks.distance(model_add)

n <- nrow(players)
p <- length(coef(model_add))

cook_threshold <- 8 / (n - 2 * p)

influential <- which(
  cooks_d > cook_threshold
)

outliers <- which(
  abs(student_residuals) > 3
)

high_leverage <- which(
  leverage > 2 * p / n
)

residual_sd <- aggregate(
  residuals(model_add),
  by = list(position = players$position),
  FUN = sd
)

names(residual_sd)[2] <- "Residual_SD"

print(cook_threshold)
print(influential)
print(outliers)
print(high_leverage)
print(residual_sd)

# 8. Sensitivity analysis for influential observations

model_sensitivity <- lm(
  minutes_played ~ position + training_load,
  data = players[
    !seq_len(nrow(players)) %in% influential, ]
)

influence_comparison <- cbind(
  Original = coef(model_add),
  Sensitivity = coef(model_sensitivity)
)

print(influence_comparison)

# 9. Club random-intercept model
# Following Week 10 lectures

model_mixed_ml <- lmer(
  minutes_played ~ position + training_load +
    (1 | team),
  data = players,
  REML = FALSE
)

mixed_aic <- AIC(model_add, model_mixed_ml)

# Refit using REML for variance estimation

model_mixed <- update(
  model_mixed_ml,
  REML = TRUE
)

mixed_comparison <- cbind(
  Linear = coef(model_add),
  Mixed = fixef(model_mixed)
)

mixed_ci <- confint(
  model_mixed,
  parm = "beta_",
  method = "Wald"
)

variance_components <- as.data.frame(
  VarCorr(model_mixed)
)

club_variance <- variance_components$vcov[
  variance_components$grp == "team"
]

residual_variance <- sigma(model_mixed)^2

icc <- club_variance /
  (club_variance + residual_variance)

print(mixed_aic)
print(summary(model_mixed))
print(mixed_comparison)
print(mixed_ci)
print(variance_components)
print(icc)
print(isSingular(model_mixed))

# 10. Additional sensitivity analysis
# Treat clubs as fixed effects

model_team <- lm(
  minutes_played ~ position + training_load + team,
  data = players
)

team_test <- anova(model_add, model_team)

team_comparison <- cbind(
  Original = coef(model_add),
  Club_adjusted = coef(model_team)[
    names(coef(model_add))
  ]
)

print(team_test)
print(team_comparison)

# 11. Additional exploratory analysis
# Association with injury during the same season

model_injury <- lm(
  minutes_played ~ position + training_load + injured,
  data = players
)

injury_test <- anova(model_add, model_injury)

print(injury_test)
print(confint(model_injury))

# 12. Predicted mean playing time

new_players <- expand.grid(
  position = levels(players$position),
  training_load = c(1, 3, 5)
)

prediction_results <- cbind(
  new_players,
  round(predict(
    model_add,
    newdata = new_players,
    interval = "confidence"
  ), 1)
)

print(prediction_results)

# 13. Create output folder

dir.create("outputs", showWarnings = FALSE)

# 14. Exploratory graph

png(
  "outputs/question3_minutes_position_farokh.png",
  width = 900,
  height = 650
)

boxplot(
  minutes_played ~ position,
  data = players,
  col = "steelblue",
  xlab = "Playing position",
  ylab = "Minutes played",
  main = "Playing time by player position"
)

abline(
  h = 3960,
  col = "indianred",
  lty = 2
)

dev.off()

# 15. Diagnostic plots following Week 1

png(
  "outputs/question3_diagnostics_farokh.png",
  width = 1200,
  height = 1000
)

par(mfrow = c(2, 2))

plot(
  players$minutes_played,
  fitted(model_add),
  xlab = "Observed minutes",
  ylab = "Fitted minutes",
  main = "Observed versus fitted"
)

abline(0, 1, col = "red")

plot(
  fitted(model_add),
  student_residuals,
  xlab = "Fitted values",
  ylab = "Studentised residuals",
  main = "Residuals versus fitted"
)

abline(h = 0, col = "red")

qqnorm(
  student_residuals,
  main = "Normal Q-Q plot"
)

qqline(student_residuals, col = "red")

plot(
  cooks_d,
  type = "h",
  xlab = "Observation number",
  ylab = "Cook's distance",
  main = "Influential observations"
)

abline(
  h = cook_threshold,
  col = "red",
  lty = 2
)

dev.off()

# 16. Predicted playing time graph

png(
  "outputs/question3_predictions_farokh.png",
  width = 900,
  height = 650
)

plot(
  NA,
  xlim = c(1, 5),
  ylim = c(1500, 4200),
  xlab = "Training load",
  ylab = "Predicted mean minutes played",
  main = "Predicted playing time by position"
)

position_colours <- c(
  "steelblue",
  "darkgreen",
  "indianred",
  "purple"
)

for (i in seq_along(levels(players$position))) {

  pos <- levels(players$position)[i]

  prediction_data <- data.frame(
    position = factor(
      rep(pos, 5),
      levels = levels(players$position)
    ),
    training_load = 1:5
  )

  lines(
    1:5,
    predict(model_add, newdata = prediction_data),
    col = position_colours[i],
    lwd = 3
  )
}

abline(h = 3960, lty = 2, col = "grey50")

legend(
  "topleft",
  legend = levels(players$position),
  col = position_colours,
  lwd = 3,
  bty = "n"
)

dev.off()

# 17. Mixed model diagnostics

png(
  "outputs/question3_mixed_diagnostics_farokh.png",
  width = 1200,
  height = 500
)

par(mfrow = c(1, 3))

plot(
  fitted(model_mixed),
  residuals(model_mixed, type = "pearson"),
  xlab = "Fitted values",
  ylab = "Pearson residuals"
)

abline(h = 0, col = "red")

qqnorm(
  residuals(model_mixed, type = "pearson"),
  main = "Residual Q-Q plot"
)

qqline(
  residuals(model_mixed, type = "pearson")
)

club_effects <- ranef(model_mixed)$team[, 1]

qqnorm(
  club_effects,
  main = "Club random effects"
)

qqline(club_effects)

dev.off()

# 18. Save statistical results

capture.output({

  cat("QUESTION 3: PLAYER PLAYING TIME\n")

  cat("\nDataset dimensions\n")
  print(dim(players))

  cat("\nMissing values\n")
  print(colSums(is.na(players)))

  cat("\nMean minutes by position\n")
  print(position_summary)

  cat("\nMean minutes by training load\n")
  print(training_summary)

  cat("\nPlayers at the observed maximum of 3960 minutes\n")
  print(ceiling_table)

  cat("\nAIC model comparison\n")
  print(aic_results)

  cat("\nFull versus additive model\n")
  print(full_test)

  cat("\nPosition and training load interaction\n")
  print(interaction_test)

  cat("\nCategorical training load test\n")
  print(categorical_test)

  cat("\nJoint nonlinear age test\n")
  print(age_test)

  cat("\nQuadratic age term test\n")
  print(quadratic_test)

  cat("\nSelected model summary\n")
  print(summary(model_add))

  cat("\n95% confidence intervals\n")
  print(confint(model_add))

  cat("\nResidual standard deviation by position\n")
  print(residual_sd)

  cat("\nLargest absolute studentised residual\n")
  print(max(abs(student_residuals)))

  cat("\nCook's distance threshold\n")
  print(cook_threshold)

  cat("\nInfluential observation numbers\n")
  print(influential)

  cat("\nNumber of potential outliers\n")
  print(length(outliers))

  cat("\nInfluential observation sensitivity analysis\n")
  print(influence_comparison)

  cat("\nLinear versus mixed model AIC\n")
  print(mixed_aic)

  cat("\nMixed model summary\n")
  print(summary(model_mixed))

  cat("\nMixed model coefficient comparison\n")
  print(mixed_comparison)

  cat("\nMixed model confidence intervals\n")
  print(mixed_ci)

  cat("\nVariance components\n")
  print(variance_components)

  cat("\nIntraclass correlation coefficient\n")
  print(icc)

  cat("\nSingular fit check\n")
  print(isSingular(model_mixed))

  cat("\nClub fixed effects test\n")
  print(team_test)

  cat("\nClub-adjusted coefficient comparison\n")
  print(team_comparison)

  cat("\nAdditional injury status analysis\n")
  print(injury_test)
  print(summary(model_injury))
  print(confint(model_injury))

  cat("\nPredicted mean playing time\n")
  print(prediction_results)

}, file = "outputs/question3_results_farokh.txt")

cat("\nQuestion 3 analysis completed successfully.\n")

