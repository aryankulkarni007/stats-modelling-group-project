# MTH6134 Statistical Modelling II
# Group Project - Week 5
# Residuals and Diagnostics
# Farokh


# 1. Load and prepare the dataset

players <- read.csv("league_players.csv")

players$age_c <- players$age - 25
players$load_c <- players$training_load - 3
players$team <- factor(players$team)

dir.create("outputs", showWarnings = FALSE)

# 2. Refit the Week 4 logistic regression models

model_add <- glm(
  injured ~ age_c + load_c + prev_injuries,
  family = binomial,
  data = players
)

model_int <- glm(
  injured ~ age_c * load_c + prev_injuries,
  family = binomial,
  data = players
)

summary(model_add)
summary(model_int)

anova(model_add, model_int, test = "Chisq")

# 3. Investigate nonlinear relationships

# Following the Week 5 practical, investigate whether
# higher-order terms improve the model.

model_age2 <- update(
  model_int, . ~ . + I(age_c^2)
)

model_load2 <- update(
  model_int, . ~ . + I(load_c^2)
)

model_prev2 <- update(
  model_int, . ~ . + I(prev_injuries^2)
)

model_quad <- update(
  model_int,
  . ~ . + I(age_c^2) +
    I(load_c^2) + I(prev_injuries^2)
)

anova(model_int, model_age2, test = "Chisq")
anova(model_int, model_load2, test = "Chisq")
anova(model_int, model_prev2, test = "Chisq")
anova(model_int, model_quad, test = "Chisq")

AIC(model_add, model_int, model_age2,
    model_load2, model_prev2, model_quad)

# Retain the original interaction model if the
# additional quadratic terms are not supported.

final_model <- model_int

# 4. Calculate residuals

fitted_prob <- fitted(final_model)

response_res <- residuals(
  final_model, type = "response"
)

pearson_res <- residuals(
  final_model, type = "pearson"
)

deviance_res <- residuals(
  final_model, type = "deviance"
)

standard_res <- rstandard(
  final_model, type = "deviance"
)

summary(response_res)
summary(pearson_res)
summary(deviance_res)
summary(standard_res)

# Individual Bernoulli observations produce
# two distinct residual curves.
# Standard residual plots alone are therefore
# difficult to interpret.

# 5. Compare Pearson and deviance residuals

png("outputs/week5_residuals_farokh.png",
    width = 1800, height = 1400, res = 180)

par(mfrow = c(2, 2))

plot(fitted_prob, pearson_res,
     pch = 16,
     col = adjustcolor("steelblue", 0.5),
     main = "Pearson residuals",
     xlab = "Fitted probability",
     ylab = "Pearson residual")

abline(h = 0, col = "red", lty = 2)

plot(fitted_prob, deviance_res,
     pch = 16,
     col = adjustcolor("steelblue", 0.5),
     main = "Deviance residuals",
     xlab = "Fitted probability",
     ylab = "Deviance residual")

abline(h = 0, col = "red", lty = 2)

plot(players$age, standard_res,
     pch = 16,
     col = adjustcolor("steelblue", 0.5),
     main = "Residuals against age",
     xlab = "Age (years)",
     ylab = "Standardised deviance residual")

abline(h = 0, col = "red", lty = 2)

boxplot(standard_res ~ training_load,
        data = players,
        col = "lightblue",
        main = "Residuals by training load",
        xlab = "Training load",
        ylab = "Standardised deviance residual")

abline(h = 0, col = "red", lty = 2)

dev.off()

# 6. Binned residual analysis

# Implement binned residual plots using base R
# so that no additional packages are required.
# Players are divided into groups of similar
# fitted probabilities.

make_bins <- function(model, groups = 10) {

  prob <- fitted(model)
  observed <- model.response(model.frame(model))

  order_id <- order(prob)

  bins <- integer(length(prob))

  bins[order_id] <- cut(
    seq_along(prob),
    breaks = groups,
    labels = FALSE
  )

  result <- do.call(rbind, lapply(
    split(seq_along(prob), bins),
    function(index) {

      n <- length(index)

      expected <- prob[index]
      actual <- observed[index]

      se <- sqrt(sum(
        expected * (1 - expected)
      )) / n

      data.frame(
        N = n,
        Predicted = mean(expected),
        Observed = mean(actual),
        Residual = mean(actual - expected),
        Lower = -1.96 * se,
        Upper = 1.96 * se
      )
    }
  ))

  rownames(result) <- NULL
  result
}

bins_add <- make_bins(model_add)
bins_int <- make_bins(model_int)

print(bins_add)
print(bins_int)

plot_binned <- function(bins, heading) {

  plot(bins$Predicted,
       bins$Residual,
       pch = 19,
       col = "steelblue",
       ylim = range(c(bins$Lower,
                      bins$Upper,
                      bins$Residual)),
       main = heading,
       xlab = "Mean fitted probability",
       ylab = "Mean response residual")

  abline(h = 0, lty = 2)

  lines(bins$Predicted,
        bins$Upper,
        col = "grey50", lty = 2)

  lines(bins$Predicted,
        bins$Lower,
        col = "grey50", lty = 2)
}

png("outputs/week5_binned_residuals_farokh.png",
    width = 1800, height = 900, res = 180)

par(mfrow = c(1, 2))

plot_binned(bins_add, "Additive model")
plot_binned(bins_int, "Interaction model")

dev.off()

# Count bins outside approximate pointwise bounds

outside_bounds <- function(bins) {

  sum(bins$Residual < bins$Lower |
        bins$Residual > bins$Upper)
}

outside_bounds(bins_add)
outside_bounds(bins_int)

# These bounds are approximate diagnostic guides,
# not a formal simultaneous goodness-of-fit test.

# 7. Calibration analysis

# Compare observed injury proportions with
# average predicted probabilities.

png("outputs/week5_calibration_farokh.png",
    width = 1200, height = 1100, res = 160)

plot(bins_int$Predicted,
     bins_int$Observed,
     xlim = c(0, 1),
     ylim = c(0, 1),
     pch = 19,
     col = "steelblue",
     main = "Injury model calibration",
     xlab = "Mean predicted injury probability",
     ylab = "Observed injury proportion",
     asp = 1)

abline(0, 1, col = "red", lty = 2)

lines(bins_int$Predicted,
      bins_int$Observed,
      col = "steelblue")

legend("topleft",
       legend = c("Observed calibration",
                  "Perfect calibration"),
       col = c("steelblue", "red"),
       lty = c(1, 2),
       pch = c(19, NA),
       bty = "n")

dev.off()

# 8. Brier scores

# Mean squared error of probability predictions.
# Lower scores indicate better prediction accuracy.

brier_null <- mean(
  (players$injured - mean(players$injured))^2
)

brier_add <- mean(
  (players$injured - fitted(model_add))^2
)

brier_int <- mean(
  (players$injured - fitted(model_int))^2
)

brier_results <- data.frame(
  Model = c("Intercept only",
            "Additive",
            "Interaction"),
  Brier_score = c(brier_null,
                  brier_add,
                  brier_int)
)

print(brier_results)

# These are in-sample measures and do not establish
# performance on unseen data.

# 9. Influence and leverage diagnostics

n <- nobs(final_model)
p <- length(coef(final_model))

leverage <- hatvalues(final_model)
cook <- cooks.distance(final_model)

leverage_cutoff <- 2 * p / n
cook_cutoff <- 4 / n

high_leverage <- which(
  leverage > leverage_cutoff
)

potential_influence <- which(
  cook > cook_cutoff
)

large_residuals <- which(
  abs(standard_res) > 3
)

# Examine the five most influential observations

top_five <- head(
  order(cook, decreasing = TRUE), 5
)

influence_table <- data.frame(
  Observation = top_five,
  players[top_five, ],
  Fitted_probability = fitted_prob[top_five],
  Standardised_residual = standard_res[top_five],
  Leverage = leverage[top_five],
  Cooks_distance = cook[top_five]
)

print(influence_table)

png("outputs/week5_influence_farokh.png",
    width = 1800, height = 900, res = 180)

par(mfrow = c(1, 2))

plot(leverage,
     type = "h",
     col = "steelblue",
     main = "Observation leverage",
     xlab = "Observation",
     ylab = "Leverage")

abline(h = leverage_cutoff,
       col = "red", lty = 2)

plot(cook,
     type = "h",
     col = "steelblue",
     main = "Cook's distance",
     xlab = "Observation",
     ylab = "Cook's distance")

abline(h = cook_cutoff,
       col = "red", lty = 2)

text(top_five,
     cook[top_five],
     labels = top_five,
     pos = 3,
     cex = 0.7)

dev.off()

# 10. Sensitivity analysis

# Remove the three most influential observations
# temporarily to assess coefficient stability.
# Retain all observations in the primary model.

top_three <- head(top_five, 3)

sensitivity_model <- glm(
  injured ~ age_c * load_c + prev_injuries,
  family = binomial,
  data = players[-top_three, ]
)

sensitivity_results <- cbind(
  Original = coef(final_model),
  Sensitivity = coef(sensitivity_model),
  Difference = coef(sensitivity_model) -
    coef(final_model)
)

print(sensitivity_results)

# 11. Investigate possible team-level structure

team_summary <- aggregate(
  cbind(Observed = players$injured,
        Predicted = fitted_prob),
  by = list(Team = players$team),
  FUN = mean
)

team_summary$Difference <-
  team_summary$Observed -
  team_summary$Predicted

team_summary <- team_summary[
  order(team_summary$Difference), ]

print(team_summary)

png("outputs/week5_team_residuals_farokh.png",
    width = 1600, height = 1500, res = 160)

par(mar = c(5, 11, 4, 2))

barplot(
  team_summary$Difference * 100,
  names.arg = team_summary$Team,
  horiz = TRUE,
  las = 1,
  cex.names = 0.65,
  col = ifelse(
    team_summary$Difference > 0,
    "steelblue", "tomato"
  ),
  main = "Observed minus predicted injury rate by team",
  xlab = "Difference (percentage points)"
)

abline(v = 0)

dev.off()

# Team-level variation is exploratory.
# A mixed-effects model can investigate clustering
# more formally in Week 11.

# 12. Final model estimates and confidence intervals

odds_ratios <- exp(cbind(
  Estimate = coef(final_model),
  confint.default(final_model)
))

print(odds_ratios)

# Because of the age-training load interaction,
# the training load odds ratio varies with age.

ages <- c(20, 25, 30, 35)

L <- matrix(
  0, nrow = length(ages),
  ncol = length(coef(final_model)),
  dimnames = list(NULL, names(coef(final_model)))
)

L[, "load_c"] <- 1
L[, "age_c:load_c"] <- ages - 25

log_or <- as.vector(L %*% coef(final_model))

log_or_se <- sqrt(diag(
  L %*% vcov(final_model) %*% t(L)
))

age_specific_OR <- data.frame(
  Age = ages,
  Odds_ratio = exp(log_or),
  Lower_95 = exp(log_or - 1.96 * log_or_se),
  Upper_95 = exp(log_or + 1.96 * log_or_se)
)

print(age_specific_OR)

# 13. Save numerical results

writeLines(capture.output({

  cat("MTH6134 - WEEK 5\n")
  cat("Author: Farokh\n")
  cat("Residuals and Diagnostics\n\n")

  cat("ADDITIVE MODEL\n")
  print(summary(model_add))

  cat("\nINTERACTION MODEL\n")
  print(summary(model_int))

  cat("\nMODEL COMPARISONS\n")
  print(anova(model_add, model_int,
              test = "Chisq"))

  print(anova(model_int, model_age2,
              test = "Chisq"))

  print(anova(model_int, model_load2,
              test = "Chisq"))

  print(anova(model_int, model_prev2,
              test = "Chisq"))

  print(anova(model_int, model_quad,
              test = "Chisq"))

  print(AIC(model_add, model_int,
            model_age2, model_load2,
            model_prev2, model_quad))

  cat("\nRESIDUAL SUMMARIES\n")
  print(summary(pearson_res))
  print(summary(deviance_res))
  print(summary(standard_res))

  cat("\nBINNED RESIDUALS - ADDITIVE\n")
  print(bins_add)

  cat("\nBINNED RESIDUALS - INTERACTION\n")
  print(bins_int)

  cat("\nBins outside approximate bounds:\n")
  print(c(
    Additive = outside_bounds(bins_add),
    Interaction = outside_bounds(bins_int)
  ))

  cat("\nBRIER SCORES\n")
  print(brier_results)

  cat("\nINFLUENCE DIAGNOSTICS\n")

  cat("High leverage observations:\n")
  print(high_leverage)

  cat("Observations above Cook's threshold:\n")
  print(potential_influence)

  cat("Large standardised residuals:\n")
  print(large_residuals)

  cat("\nMost influential observations:\n")
  print(influence_table)

  cat("\nSENSITIVITY ANALYSIS\n")
  print(sensitivity_results)

  cat("\nTEAM-LEVEL RESIDUAL SUMMARY\n")
  print(team_summary)

  cat("\nFINAL MODEL ODDS RATIOS\n")
  print(odds_ratios)

  cat("\nAGE-SPECIFIC TRAINING LOAD ODDS RATIOS\n")
  print(age_specific_OR)

  cat("\nSESSION INFORMATION\n")
  print(sessionInfo())

}), "outputs/week5_results_farokh.txt")

# 14. Confirm saved files

list.files("outputs", pattern = "^week5_")

cat("\nWeek 5 analysis completed successfully.\n")
