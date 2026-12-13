# MTH6134 Statistical Modelling II
# Group Project - Week 3
# Introduction to Generalised Linear Models
# Farokh


# 1. Load the datasets

players <- read.csv("league_players.csv")
matches <- read.csv("ashford_matches.csv")

players$position <- factor(
  players$position,
  levels = c("DEF", "MID", "FWD", "GK")
)

players$team <- factor(players$team)

matches$home_away <- factor(
  matches$home_away,
  levels = c("Away", "Home")
)

dir.create("outputs", showWarnings = FALSE)

# 2. Identify suitable response variables

response_types <- data.frame(
  Response = c("minutes_played",
               "injured",
               "goals_scored",
               "goals_conceded",
               "prev_injuries"),
  Type = c("Approximately continuous",
           "Binary",
           "Count",
           "Count",
           "Count"),
  Distribution = c("Gaussian",
                   "Bernoulli",
                   "Poisson",
                   "Poisson",
                   "Poisson"),
  Link = c("Identity",
           "Logit",
           "Log",
           "Log",
           "Log")
)

print(response_types)

# Previous injuries are primarily considered
# an explanatory variable for current injury risk.

# Potential explanatory variables:
# age, position, training_load, prev_injuries,
# bmi, injured, home_away and opponent_rank.
# Team identifies potentially clustered observations.

# 3. Examine means and variances

response_summary <- data.frame(
  Response = response_types$Response,
  Mean = c(mean(players$minutes_played),
           mean(players$injured),
           mean(matches$goals_scored),
           mean(matches$goals_conceded),
           mean(players$prev_injuries)),
  Variance = c(var(players$minutes_played),
               var(players$injured),
               var(matches$goals_scored),
               var(matches$goals_conceded),
               var(players$prev_injuries))
)

print(response_summary)

# Bernoulli mean-variance relationship

injury_probability <- mean(players$injured)

injury_probability
injury_probability * (1 - injury_probability)
var(players$injured)

# Poisson mean-variance relationship

mean(matches$goals_scored)
var(matches$goals_scored)

mean(matches$goals_conceded)
var(matches$goals_conceded)

# Marginal mean and variance are exploratory.
# Conditional dispersion must be assessed
# after accounting for explanatory variables.

# 4. Explore response distributions

par(mfrow = c(2, 2))

hist(players$minutes_played,
     probability = TRUE,
     main = "Playing time",
     xlab = "Minutes played",
     col = "lightblue",
     border = "white")

curve(dnorm(x,
            mean(players$minutes_played),
            sd(players$minutes_played)),
      add = TRUE,
      col = "red",
      lwd = 2)

barplot(prop.table(table(players$injured)),
        names.arg = c("Not injured", "Injured"),
        main = "Injury status",
        ylab = "Proportion",
        col = c("steelblue", "tomato"))

barplot(table(matches$goals_scored),
        main = "Goals scored",
        xlab = "Goals",
        ylab = "Frequency",
        col = "lightblue")

barplot(table(matches$goals_conceded),
        main = "Goals conceded",
        xlab = "Goals",
        ylab = "Frequency",
        col = "lightblue")

par(mfrow = c(1, 1))

# 5. Normal linear regression as a GLM

normal_lm <- lm(
  minutes_played ~ position + training_load,
  data = players
)

normal_glm <- glm(
  minutes_played ~ position + training_load,
  family = gaussian(link = "identity"),
  data = players
)

summary(normal_lm)
summary(normal_glm)

# Compare estimated coefficients

cbind(
  LM = coef(normal_lm),
  Gaussian_GLM = coef(normal_glm)
)

# Compare fitted values

max(abs(fitted(normal_lm) -
          fitted(normal_glm)))

# 6. Binary response:
# Linear regression versus binomial GLM

injury_lm <- lm(
  injured ~ age + training_load + prev_injuries,
  data = players
)

injury_glm <- glm(
  injured ~ age + training_load + prev_injuries,
  family = binomial(link = "logit"),
  data = players
)

summary(injury_lm)
summary(injury_glm)

# Examine fitted probability ranges

range(fitted(injury_lm))
range(fitted(injury_glm))

# Count invalid fitted probabilities

sum(fitted(injury_lm) < 0 |
      fitted(injury_lm) > 1)

sum(fitted(injury_glm) < 0 |
      fitted(injury_glm) > 1)

# 7. Count response:
# Linear regression versus Poisson GLM

goals_lm <- lm(
  goals_scored ~ home_away + opponent_rank,
  data = matches
)

goals_glm <- glm(
  goals_scored ~ home_away + opponent_rank,
  family = poisson(link = "log"),
  data = matches
)

summary(goals_lm)
summary(goals_glm)

range(fitted(goals_lm))
range(fitted(goals_glm))

# Examine goals conceded separately

conceded_glm <- glm(
  goals_conceded ~ home_away + opponent_rank,
  family = poisson(link = "log"),
  data = matches
)

summary(conceded_glm)

# 8. Compare conditional Poisson dispersion

poisson_dispersion <- function(model) {
  sum(residuals(model, type = "pearson")^2) /
    df.residual(model)
}

poisson_dispersion(goals_glm)
poisson_dispersion(conceded_glm)

# Values near one are consistent with
# the assumed Poisson variance relationship.
# These are preliminary diagnostic checks.

# 9. Compare predictions from linear and
# generalised linear models

par(mfrow = c(1, 2))

plot(fitted(injury_lm),
     fitted(injury_glm),
     pch = 16,
     col = adjustcolor("steelblue", 0.5),
     main = "Binary response",
     xlab = "Linear model predictions",
     ylab = "Binomial GLM predictions")

abline(0, 1, col = "red", lwd = 2)
abline(v = 0, col = "grey40", lty = 2)
abline(v = 1, col = "grey40", lty = 2)

plot(fitted(goals_lm),
     fitted(goals_glm),
     pch = 16,
     col = "steelblue",
     main = "Count response",
     xlab = "Linear model predictions",
     ylab = "Poisson GLM predictions")

abline(0, 1, col = "red", lwd = 2)

par(mfrow = c(1, 1))

# 10. Manual Poisson IWLS algorithm

# Following the Week 3 practical, estimate the
# Poisson regression coefficients using IWLS.

X <- model.matrix(goals_glm)
y <- matches$goals_scored

# Initialise the coefficients

beta <- rep(0, ncol(X))
beta[1] <- log(mean(y))

names(beta) <- colnames(X)

tolerance <- 1e-10
max_iterations <- 100

convergence_history <- data.frame()
converged <- FALSE

# Iteratively update the regression coefficients

for (i in seq_len(max_iterations)) {

  eta <- as.vector(X %*% beta)
  mu <- exp(eta)

  # Working response and weights
  z <- eta + (y - mu) / mu
  W <- diag(mu)

  # Weighted least squares update
  beta_new <- as.vector(
    solve(t(X) %*% W %*% X,
          t(X) %*% W %*% z)
  )

  names(beta_new) <- colnames(X)

  difference <- max(abs(beta_new - beta))

  convergence_history <- rbind(
    convergence_history,
    data.frame(
      Iteration = i,
      Maximum_change = difference,
      Log_likelihood = sum(
        dpois(y, exp(X %*% beta_new), log = TRUE)
      )
    )
  )

  beta <- beta_new

  if (difference < tolerance) {
    converged <- TRUE
    break
  }
}

stopifnot(converged)

print(convergence_history)

# 11. Compare manual IWLS with glm()

coefficient_comparison <- cbind(
  Manual_IWLS = beta,
  R_GLM = coef(goals_glm),
  Difference = beta - coef(goals_glm)
)

print(coefficient_comparison)

# Calculate Fisher information matrix

mu_final <- as.vector(exp(X %*% beta))

W_final <- diag(mu_final)

information_matrix <- t(X) %*% W_final %*% X

covariance_matrix <- solve(information_matrix)

manual_se <- sqrt(diag(covariance_matrix))

se_comparison <- cbind(
  Manual_SE = manual_se,
  GLM_SE = sqrt(diag(vcov(goals_glm)))
)

print(se_comparison)

# Check the score equations at convergence

score <- t(X) %*% (y - mu_final)

print(score)

# The score should be approximately zero.

# 12. Examine fitted response ranges

prediction_ranges <- rbind(
  Injury_LM = range(fitted(injury_lm)),
  Injury_GLM = range(fitted(injury_glm)),
  Goals_LM = range(fitted(goals_lm)),
  Goals_GLM = range(fitted(goals_glm))
)

colnames(prediction_ranges) <- c("Minimum", "Maximum")

print(prediction_ranges)

invalid_injury_lm <- sum(
  fitted(injury_lm) < 0 |
    fitted(injury_lm) > 1
)

invalid_injury_glm <- sum(
  fitted(injury_glm) < 0 |
    fitted(injury_glm) > 1
)

invalid_injury_lm
invalid_injury_glm

# 13. Conditional dispersion

dispersion_results <- data.frame(
  Response = c("Goals scored", "Goals conceded"),
  Pearson_dispersion = c(
    poisson_dispersion(goals_glm),
    poisson_dispersion(conceded_glm)
  )
)

print(dispersion_results)

# 14. Save response distribution plots

png("outputs/week3_distributions_farokh.png",
    width = 1800, height = 1400, res = 180)

par(mfrow = c(2, 2))

hist(players$minutes_played,
     probability = TRUE,
     main = "Playing time",
     xlab = "Minutes played",
     col = "lightblue",
     border = "white")

curve(dnorm(x,
            mean(players$minutes_played),
            sd(players$minutes_played)),
      add = TRUE,
      col = "red",
      lwd = 2)

barplot(prop.table(table(players$injured)),
        names.arg = c("Not injured", "Injured"),
        main = "Injury status",
        ylab = "Proportion",
        col = c("steelblue", "tomato"))

barplot(table(matches$goals_scored),
        main = "Goals scored",
        xlab = "Goals",
        ylab = "Frequency",
        col = "lightblue")

barplot(table(matches$goals_conceded),
        main = "Goals conceded",
        xlab = "Goals",
        ylab = "Frequency",
        col = "lightblue")

dev.off()

# 15. Save comparison of predictions

png("outputs/week3_model_comparison_farokh.png",
    width = 1800, height = 900, res = 180)

par(mfrow = c(1, 2))

plot(fitted(injury_lm),
     fitted(injury_glm),
     pch = 16,
     col = adjustcolor("steelblue", 0.5),
     main = "Binary response",
     xlab = "Linear model predictions",
     ylab = "Binomial GLM predictions")

abline(0, 1, col = "red", lwd = 2)
abline(v = c(0, 1), col = "grey40", lty = 2)

plot(fitted(goals_lm),
     fitted(goals_glm),
     pch = 16,
     col = "steelblue",
     main = "Count response",
     xlab = "Linear model predictions",
     ylab = "Poisson GLM predictions")

abline(0, 1, col = "red", lwd = 2)

dev.off()

# 16. Save IWLS convergence plot

png("outputs/week3_iwls_farokh.png",
    width = 1400, height = 1000, res = 180)

plot(convergence_history$Iteration,
     pmax(convergence_history$Maximum_change,
          .Machine$double.eps),
     type = "b",
     log = "y",
     pch = 19,
     col = "steelblue",
     lwd = 2,
     main = "Poisson IWLS convergence",
     xlab = "Iteration",
     ylab = "Maximum coefficient change")

abline(h = tolerance, col = "red", lty = 2)

dev.off()

# 17. Save numerical results

writeLines(capture.output({

  cat("MTH6134 - WEEK 3\n")
  cat("Author: Farokh\n")
  cat("Introduction to GLMs\n\n")

  cat("RESPONSE CLASSIFICATION\n")
  print(response_types)

  cat("\nRESPONSE MEANS AND VARIANCES\n")
  print(response_summary)

  cat("\nNORMAL LINEAR MODEL\n")
  print(summary(normal_lm))

  cat("\nGAUSSIAN GLM\n")
  print(summary(normal_glm))

  cat("\nLM AND GAUSSIAN GLM COMPARISON\n")
  print(cbind(
    LM = coef(normal_lm),
    Gaussian_GLM = coef(normal_glm)
  ))

  cat("\nMaximum fitted value difference:\n")
  print(max(abs(fitted(normal_lm) -
                  fitted(normal_glm))))

  cat("\nLINEAR INJURY MODEL\n")
  print(summary(injury_lm))

  cat("\nBINOMIAL INJURY MODEL\n")
  print(summary(injury_glm))

  cat("\nLINEAR GOALS MODEL\n")
  print(summary(goals_lm))

  cat("\nPOISSON GOALS SCORED MODEL\n")
  print(summary(goals_glm))

  cat("\nPOISSON GOALS CONCEDED MODEL\n")
  print(summary(conceded_glm))

  cat("\nFITTED RESPONSE RANGES\n")
  print(prediction_ranges)

  cat("\nInvalid linear injury probabilities:\n")
  print(invalid_injury_lm)

  cat("\nInvalid binomial injury probabilities:\n")
  print(invalid_injury_glm)

  cat("\nPOISSON DISPERSION\n")
  print(dispersion_results)

  cat("\nMANUAL IWLS CONVERGENCE\n")
  print(convergence_history)

  cat("\nCOEFFICIENT COMPARISON\n")
  print(coefficient_comparison)

  cat("\nFISHER INFORMATION MATRIX\n")
  print(information_matrix)

  cat("\nSTANDARD ERROR COMPARISON\n")
  print(se_comparison)

  cat("\nSCORE AT CONVERGENCE\n")
  print(score)

  cat("\nSESSION INFORMATION\n")
  print(sessionInfo())

}), "outputs/week3_results_farokh.txt")

# 18. Confirm output files

list.files("outputs", pattern = "^week3_")

cat("\nWeek 3 analysis completed successfully.\n")

