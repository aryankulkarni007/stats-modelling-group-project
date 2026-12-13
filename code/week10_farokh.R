# MTH6134 Statistical Modelling II
# Group Project - Week 10
# Specialised Models
# Farokh - 13 December 2026

# 1. Load packages and prepare data

library(MASS)
library(nnet)

matches <- read.csv("ashford_matches.csv")

dir.create("outputs", showWarnings = FALSE)

stopifnot(!anyNA(matches))

matches$Venue <- factor(
  matches$home_away,
  levels = c("Away", "Home")
)

matches$rank5 <-
  (matches$opponent_rank - 12.5) / 5

matches$Result <- ordered(
  ifelse(
    matches$goals_scored > matches$goals_conceded,
    "Win",
    ifelse(
      matches$goals_scored == matches$goals_conceded,
      "Draw", "Loss"
    )
  ),
  levels = c("Loss", "Draw", "Win")
)

matches$Win <- as.integer(
  matches$Result == "Win"
)

matches$NotLoss <- as.integer(
  matches$Result != "Loss"
)

print(table(matches$Venue, matches$Result))

print(prop.table(
  table(matches$Venue, matches$Result), 1
))

# 2. Proportional odds regression

# Loss < Draw < Win is a naturally ordered response.
# Positive coefficients indicate a shift towards
# better match outcomes.

ordinal_venue <- polr(
  Result ~ Venue,
  data = matches,
  method = "logistic",
  Hess = TRUE
)

ordinal_rank <- polr(
  Result ~ rank5,
  data = matches,
  method = "logistic",
  Hess = TRUE
)

ordinal_add <- polr(
  Result ~ Venue + rank5,
  data = matches,
  method = "logistic",
  Hess = TRUE
)

ordinal_int <- polr(
  Result ~ Venue * rank5,
  data = matches,
  method = "logistic",
  Hess = TRUE
)

ordinal_quad <- polr(
  Result ~ Venue + rank5 + I(rank5^2),
  data = matches,
  method = "logistic",
  Hess = TRUE
)

print(summary(ordinal_add))

# 3. Model selection

ordinal_AIC <- AIC(
  ordinal_venue,
  ordinal_rank,
  ordinal_add,
  ordinal_int,
  ordinal_quad
)

print(ordinal_AIC)

print(anova(ordinal_venue, ordinal_add))
print(anova(ordinal_rank, ordinal_add))
print(anova(ordinal_add, ordinal_int))
print(anova(ordinal_add, ordinal_quad))

# Retain the additive model as the primary
# interpretable model for this exploratory analysis.

ordinal_final <- ordinal_add

# 4. Proportional odds ratios

b <- coef(ordinal_final)

se <- sqrt(
  diag(vcov(ordinal_final))
)[names(b)]

ordinal_OR <- data.frame(
  Term = names(b),
  Estimate = unname(b),
  Odds_ratio = unname(exp(b)),
  Lower_95 = unname(exp(b - 1.96 * se)),
  Upper_95 = unname(exp(b + 1.96 * se)),
  Wald_p = unname(
    2 * pnorm(abs(b / se), lower.tail = FALSE)
  )
)

print(ordinal_OR)

# exp(beta) gives the multiplicative change in
# the odds of being above any outcome threshold:
#
# Draw or Win versus Loss
# Win versus Draw or Loss
#
# under the proportional odds assumption.

# 5. Inspect the estimated cut-points

print(ordinal_final$zeta)

# 6. Check proportional odds assumption

# Fit separate binary logistic regressions
# for the two cumulative splits.

binary_notloss <- glm(
  NotLoss ~ Venue + rank5,
  family = binomial,
  data = matches
)

binary_win <- glm(
  Win ~ Venue + rank5,
  family = binomial,
  data = matches
)

print(summary(binary_notloss))
print(summary(binary_win))

threshold_results <- cbind(
  Draw_or_win = coef(binary_notloss)[-1],
  Win = coef(binary_win)[-1],
  Proportional_odds = coef(ordinal_final)
)

print(threshold_results)

# Compare threshold-specific odds ratios and CIs.

binary_OR <- function(model) {

  b <- coef(model)[-1]
  se <- sqrt(diag(vcov(model)))[-1]

  cbind(
    Odds_ratio = exp(b),
    Lower_95 = exp(b - 1.96 * se),
    Upper_95 = exp(b + 1.96 * se)
  )
}

print(binary_OR(binary_notloss))
print(binary_OR(binary_win))

# The separate binary estimates are correlated
# because they use the same observations.
# Their differences are descriptive diagnostics,
# rather than a formal independent-sample test.

# 7. Compare with multinomial regression

matches$ResultNominal <- factor(
  matches$Result,
  levels = c("Loss", "Draw", "Win"),
  ordered = FALSE
)

multinomial_model <- multinom(
  ResultNominal ~ Venue + rank5,
  data = matches,
  trace = FALSE,
  Hess = TRUE
)

print(summary(multinomial_model))

model_comparison <- data.frame(
  Model = c(
    "Proportional odds",
    "Multinomial logistic"
  ),
  Parameters = c(
    attr(logLik(ordinal_final), "df"),
    attr(logLik(multinomial_model), "df")
  ),
  Log_likelihood = c(
    as.numeric(logLik(ordinal_final)),
    as.numeric(logLik(multinomial_model))
  ),
  AIC = c(
    AIC(ordinal_final),
    AIC(multinomial_model)
  )
)

print(model_comparison)

# These models are compared using AIC.
# An ordinary nested likelihood ratio test
# is not appropriate for this comparison.

# 8. Calculate predicted match probabilities

prediction_data <- expand.grid(
  opponent_rank =
    sort(unique(matches$opponent_rank)),
  Venue = levels(matches$Venue)
)

prediction_data$Venue <- factor(
  prediction_data$Venue,
  levels = levels(matches$Venue)
)

prediction_data$rank5 <-
  (prediction_data$opponent_rank - 12.5) / 5

ordinal_prob <- predict(
  ordinal_final,
  newdata = prediction_data,
  type = "probs"
)

multinomial_prob <- predict(
  multinomial_model,
  newdata = prediction_data,
  type = "probs"
)

stopifnot(
  max(abs(rowSums(ordinal_prob) - 1)) < 1e-6
)

predictions <- cbind(
  prediction_data,
  ordinal_prob
)

print(predictions)

# Selected opponent ranks for interpretation

selected_ranks <- expand.grid(
  opponent_rank = c(5, 12, 20),
  Venue = levels(matches$Venue)
)

selected_ranks$rank5 <-
  (selected_ranks$opponent_rank - 12.5) / 5

selected_ranks$Venue <- factor(
  selected_ranks$Venue,
  levels = levels(matches$Venue)
)

selected_predictions <- cbind(
  selected_ranks,
  predict(
    ordinal_final,
    newdata = selected_ranks,
    type = "probs"
  )
)

print(selected_predictions)

# 9. Compare predicted and observed outcomes

observed <- sapply(
  levels(matches$Result),
  function(category) {
    as.integer(matches$Result == category)
  }
)

fitted_ordinal <- predict(
  ordinal_final, type = "probs"
)

fitted_multinomial <- predict(
  multinomial_model, type = "probs"
)

# Ranked probability score respects the ordering
# of the three possible outcomes.

ranked_score <- function(probabilities, observed) {

  cp <- t(apply(probabilities, 1, cumsum))
  co <- t(apply(observed, 1, cumsum))

  mean(rowSums(
    (cp[, 1:2] - co[, 1:2])^2
  ) / 2)
}

score_comparison <- c(
  Ordinal = ranked_score(
    fitted_ordinal, observed
  ),
  Multinomial = ranked_score(
    fitted_multinomial, observed
  )
)

print(score_comparison)

# These are in-sample prediction scores.
# Lower values indicate better agreement,
# but do not demonstrate out-of-sample accuracy.

# 10. Verify the matched opponent structure

pair_counts <- table(
  matches$opponent_rank,
  matches$Venue
)

print(pair_counts)

stopifnot(all(pair_counts == 1))

home <- matches[
  matches$Venue == "Home", ]

away <- matches[
  matches$Venue == "Away", ]

home <- home[order(home$opponent_rank), ]
away <- away[order(away$opponent_rank), ]

stopifnot(
  all(home$opponent_rank ==
        away$opponent_rank)
)

paired <- data.frame(
  Opponent_rank = home$opponent_rank,
  Away_result = away$Result,
  Home_result = home$Result,
  Away_win = away$Win,
  Home_win = home$Win
)

print(paired)

# 11. McNemar test for paired wins

win_pairs <- table(
  Away = factor(paired$Away_win,
                levels = c(0, 1)),
  Home = factor(paired$Home_win,
                levels = c(0, 1))
)

print(win_pairs)

mcnemar_result <- mcnemar.test(
  win_pairs,
  correct = TRUE
)

print(mcnemar_result)

# Exact test using discordant pairs

home_only <- win_pairs["0", "1"]
away_only <- win_pairs["1", "0"]

discordant <- home_only + away_only

exact_mcnemar <- binom.test(
  home_only,
  discordant,
  p = 0.5
)

print(exact_mcnemar)

# Matched odds ratio and exact interval

matched_OR <- home_only / away_only

matched_CI <- exact_mcnemar$conf.int /
  (1 - exact_mcnemar$conf.int)

print(c(
  Matched_OR = matched_OR,
  Lower_95 = matched_CI[1],
  Upper_95 = matched_CI[2]
))

# 12. Compare all ordered paired outcomes

paired$Difference <-
  as.integer(paired$Home_result) -
  as.integer(paired$Away_result)

better <- sum(paired$Difference > 0)
worse <- sum(paired$Difference < 0)
same <- sum(paired$Difference == 0)

paired_summary <- c(
  Better_at_home = better,
  Worse_at_home = worse,
  Unchanged = same
)

print(paired_summary)

paired_sign_test <- binom.test(
  better,
  better + worse,
  p = 0.5
)

print(paired_sign_test)

# This sign test uses the ordering of outcomes.
# It is a different hypothesis from comparing
# wins versus non-wins using McNemar's test.

# 13. Symmetry model for paired outcomes

paired_table <- table(
  Away = paired$Away_result,
  Home = paired$Home_result
)

print(paired_table)

cells <- as.data.frame(paired_table)

i <- as.integer(cells$Away)
j <- as.integer(cells$Home)

cells$Symmetry <- factor(
  paste(pmin(i, j),
        pmax(i, j),
        sep = "_")
)

symmetry_model <- glm(
  Freq ~ Symmetry,
  family = poisson,
  data = cells
)

cells$Expected_symmetry <-
  fitted(symmetry_model)

print(cells)

print(summary(symmetry_model))

symmetry_gof <- c(
  Deviance = deviance(symmetry_model),
  df = df.residual(symmetry_model),
  Approximate_p = pchisq(
    deviance(symmetry_model),
    df.residual(symmetry_model),
    lower.tail = FALSE
  )
)

print(symmetry_gof)

# Sparse frequencies limit the reliability
# of asymptotic chi-squared inference.

# Exact conditional simulation of symmetry:
# preserve each unordered pair's combined total
# and randomly allocate counts to both directions.

set.seed(6134)

upper <- paired_table[upper.tri(paired_table)]
lower <- t(paired_table)[upper.tri(paired_table)]

pair_totals <- upper + lower

bowker_statistic <- function(a, b) {

  valid <- (a + b) > 0

  sum(
    (a[valid] - b[valid])^2 /
      (a[valid] + b[valid])
  )
}

observed_symmetry <- bowker_statistic(
  upper, lower
)

simulated_symmetry <- replicate(9999, {

  a <- rbinom(
    length(pair_totals),
    size = pair_totals,
    prob = 0.5
  )

  bowker_statistic(
    a, pair_totals - a
  )
})

symmetry_sim_p <- (
  1 + sum(
    simulated_symmetry >=
      observed_symmetry - 1e-10
  )
) / (length(simulated_symmetry) + 1)

print(c(
  Bowker_statistic = observed_symmetry,
  Simulated_p = symmetry_sim_p
))

# 14. Paired bootstrap sensitivity analysis

# Resample whole opponents, retaining their
# home and away matches together.
#
# This investigates sensitivity to within-opponent
# dependence in the ordinal regression.

set.seed(6134)

opponent_ids <- unique(matches$opponent_rank)

B <- 499

bootstrap_estimates <- matrix(
  NA_real_,
  nrow = B,
  ncol = length(coef(ordinal_final))
)

colnames(bootstrap_estimates) <-
  names(coef(ordinal_final))

for (r in seq_len(B)) {

  sampled <- sample(
    opponent_ids,
    length(opponent_ids),
    replace = TRUE
  )

  boot_data <- do.call(
    rbind,
    lapply(sampled, function(id) {
      matches[
        matches$opponent_rank == id, ]
    })
  )

  if (any(table(boot_data$Result) == 0)) {
    next
  }

  boot_fit <- tryCatch(
    suppressWarnings(
      polr(
        Result ~ Venue + rank5,
        data = boot_data,
        method = "logistic"
      )
    ),
    error = function(e) NULL
  )

  if (!is.null(boot_fit)) {

    if (boot_fit$convergence == 0 &&
        all(is.finite(coef(boot_fit)))) {

      bootstrap_estimates[r, ] <-
        coef(boot_fit)
    }
  }
}

successful <- sum(
  complete.cases(bootstrap_estimates)
)

cat("Successful bootstrap fits:",
    successful, "of", B, "\n")

bootstrap_CI <- t(apply(
  bootstrap_estimates,
  2,
  function(x) {

    if (sum(is.finite(x)) < 100) {
      return(c(NA_real_, NA_real_))
    }

    exp(quantile(
      x,
      probs = c(0.025, 0.975),
      na.rm = TRUE
    ))
  }
))

colnames(bootstrap_CI) <- c(
  "Lower_95", "Upper_95"
)

print(bootstrap_CI)

# Bootstrap intervals remain exploratory
# because only 23 opponent clusters are available.

# 15. Plot predicted outcome probabilities

png(
  "outputs/week10_ordinal_predictions_farokh.png",
  width = 1800, height = 1000, res = 160
)

par(mfrow = c(1, 2))

outcome_colours <- c(
  "tomato3", "grey50", "steelblue"
)

for (v in levels(matches$Venue)) {

  d <- predictions[
    predictions$Venue == v, ]

  matplot(
    d$opponent_rank,
    as.matrix(d[, c("Loss", "Draw", "Win")]),
    type = "l",
    lty = 1,
    lwd = 3,
    col = outcome_colours,
    ylim = c(0, 1),
    main = paste(v, "matches"),
    xlab = "Opponent rank",
    ylab = "Predicted probability"
  )

  legend(
    "right",
    legend = c("Loss", "Draw", "Win"),
    col = outcome_colours,
    lty = 1,
    lwd = 2,
    bty = "n"
  )
}

dev.off()

# 16. Plot proportional odds diagnostics

png(
  "outputs/week10_proportional_odds_farokh.png",
  width = 1600, height = 1000, res = 160
)

barplot(
  t(threshold_results),
  beside = TRUE,
  col = c("steelblue", "tomato3", "grey60"),
  main = "Comparison of cumulative logit coefficients",
  ylab = "Log odds coefficient",
  names.arg = c("Home venue", "Rank: 5 places"),
  ylim = range(c(
    0,
    threshold_results * 1.25
  )),
  legend.text = c(
    "Draw or win",
    "Win",
    "Proportional odds"
  ),
  args.legend = list(
    x = "topright",
    bty = "n",
    cex = 0.8
  )
)

abline(h = 0)

dev.off()

# 17. Plot paired outcomes

png(
  "outputs/week10_matched_outcomes_farokh.png",
  width = 1700, height = 900, res = 160
)

par(mfrow = c(1, 2))

barplot(
  paired_summary,
  col = c("steelblue", "tomato3", "grey70"),
  names.arg = c("Better", "Worse", "Same"),
  main = "Home outcome versus away",
  ylab = "Number of opponents"
)

image(
  1:3, 1:3,
  t(as.matrix(paired_table)),
  col = colorRampPalette(
    c("white", "steelblue")
  )(50),
  axes = FALSE,
  main = "Paired match outcomes",
  xlab = "Home result",
  ylab = "Away result"
)

axis(1, at = 1:3,
     labels = c("Loss", "Draw", "Win"))

axis(2, at = 1:3,
     labels = c("Loss", "Draw", "Win"),
     las = 1)

for (i in 1:3) {
  for (j in 1:3) {
    text(j, i, paired_table[i, j])
  }
}

dev.off()

# 18. Plot paired bootstrap estimates

png(
  "outputs/week10_bootstrap_farokh.png",
  width = 1800, height = 900, res = 160
)

par(mfrow = c(1, 2))

for (term in colnames(bootstrap_estimates)) {

  values <- bootstrap_estimates[, term]
  values <- values[is.finite(values)]

  if (length(values) > 1) {

    hist(
      values,
      breaks = 25,
      col = "lightblue",
      border = "white",
      main = paste("Bootstrap:", term),
      xlab = "Log odds coefficient"
    )

    abline(
      v = coef(ordinal_final)[term],
      col = "red",
      lwd = 3
    )

    abline(v = 0, lty = 2)

  } else {

    plot.new()
    title("Insufficient successful fits")
  }
}

dev.off()

# 19. Save numerical results

writeLines(capture.output({

  cat("MTH6134 - WEEK 10\n")
  cat("Author: Farokh\n")
  cat("Specialised Models\n\n")

  cat("MATCH OUTCOMES\n")
  print(table(matches$Venue, matches$Result))

  cat("\nORDINAL MODEL SELECTION\n")
  print(ordinal_AIC)
  print(anova(ordinal_venue, ordinal_add))
  print(anova(ordinal_rank, ordinal_add))
  print(anova(ordinal_add, ordinal_int))
  print(anova(ordinal_add, ordinal_quad))

  cat("\nPROPORTIONAL ODDS MODEL\n")
  print(summary(ordinal_final))

  cat("\nODDS RATIOS AND CONFIDENCE INTERVALS\n")
  print(ordinal_OR)

  cat("\nESTIMATED CUT-POINTS\n")
  print(ordinal_final$zeta)

  cat("\nPROPORTIONAL ODDS DIAGNOSTICS\n")
  print(threshold_results)
  print(binary_OR(binary_notloss))
  print(binary_OR(binary_win))

  cat("\nMULTINOMIAL COMPARISON\n")
  print(model_comparison)
  print(summary(multinomial_model))

  cat("\nPREDICTION SCORES\n")
  print(score_comparison)

  cat("\nSELECTED PREDICTED PROBABILITIES\n")
  print(selected_predictions)

  cat("\nALL PREDICTED PROBABILITIES\n")
  print(predictions)

  cat("\nMATCHED OPPONENT STRUCTURE\n")
  print(pair_counts)
  print(paired)

  cat("\nMCNEMAR TEST\n")
  print(win_pairs)
  print(mcnemar_result)
  print(exact_mcnemar)

  cat("\nMATCHED ODDS RATIO\n")
  print(c(
    Estimate = matched_OR,
    Lower_95 = matched_CI[1],
    Upper_95 = matched_CI[2]
  ))

  cat("\nORDERED PAIRED OUTCOMES\n")
  print(paired_summary)
  print(paired_sign_test)

  cat("\nSYMMETRY MODEL\n")
  print(paired_table)
  print(cells)
  print(symmetry_gof)

  cat("\nSIMULATION-BASED SYMMETRY TEST\n")
  print(c(
    Statistic = observed_symmetry,
    Simulated_p = symmetry_sim_p
  ))

  cat("\nPAIRED BOOTSTRAP\n")
  print(c(
    Successful = successful,
    Attempted = B
  ))
  print(bootstrap_CI)

  cat("\nLIMITATIONS\n")
  cat("Only 46 matches and 23 opponent pairs.\n")
  cat("Ordinal outcomes discard goal-count information.\n")
  cat("Opponent rank is measured at the end of the season.\n")
  cat("Ordinal model assumes proportional odds.\n")
  cat("Paired tests address different outcome definitions.\n")
  cat("Multiple exploratory tests require caution.\n")
  cat("Full league Bradley-Terry rankings are unsupported.\n")
  cat("Associations should not be interpreted causally.\n")

  cat("\nSESSION INFORMATION\n")
  print(sessionInfo())

}), "outputs/week10_results_farokh.txt")

# 20. Confirm saved files

print(list.files(
  "outputs",
  pattern = "^week10_"
))

cat("\nWeek 10 analysis completed successfully.\n")
