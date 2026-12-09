# MTH6134 Statistical Modelling II
# Question 2: Venue and opponent strength
# Farokh

library(MASS)
library(ordinal)

# 1. Load and prepare the data

matches <- read.csv("ashford_matches.csv")

matches$home_away <- factor(
  matches$home_away,
  levels = c("Away", "Home")
)

matches$result <- factor(
  ifelse(matches$goals_scored > matches$goals_conceded, "Win",
         ifelse(matches$goals_scored == matches$goals_conceded,
                "Draw", "Loss")),
  levels = c("Loss", "Draw", "Win"),
  ordered = TRUE
)

# 2. Exploratory analysis

dim(matches)
summary(matches)
colSums(is.na(matches))

result_table <- table(matches$home_away, matches$result)

result_percentages <- round(
  prop.table(result_table, 1) * 100, 2
)

print(result_table)
print(result_percentages)

# 3. Fit ordinal logistic regression models

model_null <- polr(
  result ~ 1,
  data = matches,
  Hess = TRUE
)

model_venue <- polr(
  result ~ home_away,
  data = matches,
  Hess = TRUE
)

model_rank <- polr(
  result ~ opponent_rank,
  data = matches,
  Hess = TRUE
)

model_add <- polr(
  result ~ home_away + opponent_rank,
  data = matches,
  Hess = TRUE
)

model_int <- polr(
  result ~ home_away * opponent_rank,
  data = matches,
  Hess = TRUE
)

# 4. Model selection

aic_results <- AIC(
  model_null, model_venue, model_rank,
  model_add, model_int
)

interaction_test <- anova(model_add, model_int)
venue_test <- anova(model_rank, model_add)
rank_test <- anova(model_venue, model_add)

print(aic_results)
print(interaction_test)
print(venue_test)
print(rank_test)

# 5. Odds ratios and confidence intervals

odds_ratios <- exp(cbind(
  OR = coef(model_add),
  confint(model_add)
))

print(summary(model_add))
print(odds_ratios)

# 6. Check the proportional odds assumption

model_check <- clm(
  result ~ home_away + opponent_rank,
  data = matches,
  link = "logit"
)

po_check <- nominal_test(model_check)

print(po_check)

# 7. Observed and expected match outcomes

fitted_probs <- predict(model_add, type = "probs")

expected_results <- rowsum(
  fitted_probs,
  group = matches$home_away
)

print(result_table)
print(round(expected_results, 2))

# 8. Predicted probabilities

new_matches <- expand.grid(
  opponent_rank = c(1, 12, 24),
  home_away = c("Away", "Home")
)

new_matches$home_away <- factor(
  new_matches$home_away,
  levels = c("Away", "Home")
)

prediction_results <- cbind(
  new_matches,
  round(predict(
    model_add,
    newdata = new_matches,
    type = "probs"
  ), 3)
)

print(prediction_results)

# 9. Sensitivity analysis: paired opponent bootstrap
# Resample opponents rather than individual matches

set.seed(6134)

opponent_groups <- split(
  seq_len(nrow(matches)),
  matches$opponent_rank
)

bootstrap_results <- replicate(999, {

  sampled_opponents <- sample(
    seq_along(opponent_groups),
    length(opponent_groups),
    replace = TRUE
  )

  sampled_rows <- unlist(
    opponent_groups[sampled_opponents]
  )

  bootstrap_data <- matches[sampled_rows, ]

  fit <- tryCatch(
    suppressWarnings(polr(
      result ~ home_away + opponent_rank,
      data = bootstrap_data
    )),
    error = function(e) NULL
  )

  if (is.null(fit) || fit$convergence != 0 ||
      any(!is.finite(coef(fit)))) {
    return(c(NA_real_, NA_real_))
  }

  coef(fit)
})

bootstrap_success <- sum(
  complete.cases(t(bootstrap_results))
)

bootstrap_ci <- exp(t(apply(
  bootstrap_results,
  1,
  quantile,
  probs = c(0.025, 0.975),
  na.rm = TRUE
)))

rownames(bootstrap_ci) <- names(coef(model_add))

print(bootstrap_success)
print(bootstrap_ci)

# 10. Create output folder

dir.create("outputs", showWarnings = FALSE)

# 11. Save exploratory graph

png(
  "outputs/question2_match_results_farokh.png",
  width = 900,
  height = 650
)

barplot(
  t(result_percentages),
  beside = FALSE,
  col = c("indianred", "grey70", "steelblue"),
  names.arg = rownames(result_percentages),
  xlab = "Match venue",
  ylab = "Percentage of matches",
  main = "Ashford match outcomes by venue",
  ylim = c(0, 115),
  legend.text = c("Loss", "Draw", "Win"),
  args.legend = list(
    x = "top", horiz = TRUE, bty = "n"
  )
)

dev.off()

# 12. Save predicted probability graph

rank_grid <- expand.grid(
  opponent_rank = 1:24,
  home_away = c("Away", "Home")
)

rank_grid$home_away <- factor(
  rank_grid$home_away,
  levels = c("Away", "Home")
)

rank_grid$win_probability <- predict(
  model_add,
  newdata = rank_grid,
  type = "probs"
)[, "Win"]

png(
  "outputs/question2_win_probability_farokh.png",
  width = 900,
  height = 650
)

plot(
  NA,
  xlim = c(1, 24),
  ylim = c(0, 1),
  xlab = "Opponent rank (higher = weaker)",
  ylab = "Predicted probability of winning",
  main = "Predicted win probability by venue"
)

home <- subset(rank_grid, home_away == "Home")
away <- subset(rank_grid, home_away == "Away")

lines(
  home$opponent_rank,
  home$win_probability,
  col = "steelblue",
  lwd = 3
)

lines(
  away$opponent_rank,
  away$win_probability,
  col = "indianred",
  lwd = 3
)

legend(
  "topleft",
  legend = c("Home", "Away"),
  col = c("steelblue", "indianred"),
  lwd = 3,
  bty = "n"
)

dev.off()

# 13. Save all statistical results

capture.output(
  cat("QUESTION 2: VENUE AND OPPONENT STRENGTH\n"),

  cat("\nDataset dimensions\n"),
  print(dim(matches)),

  cat("\nMissing values\n"),
  print(colSums(is.na(matches))),

  cat("\nObserved match outcomes\n"),
  print(result_table),
  print(result_percentages),

  cat("\nAIC model comparison\n"),
  print(aic_results),

  cat("\nInteraction likelihood ratio test\n"),
  print(interaction_test),

  cat("\nVenue likelihood ratio test\n"),
  print(venue_test),

  cat("\nOpponent rank likelihood ratio test\n"),
  print(rank_test),

  cat("\nFinal model summary\n"),
  print(summary(model_add)),

  cat("\nOdds ratios and 95% confidence intervals\n"),
  print(odds_ratios),

  cat("\nProportional odds assumption check\n"),
  print(po_check),

  cat("\nExpected match outcomes\n"),
  print(round(expected_results, 2)),

  cat("\nPredicted probabilities\n"),
  print(prediction_results),

  cat("\nSuccessful bootstrap samples out of 999\n"),
  print(bootstrap_success),

  cat("\nOpponent-clustered bootstrap confidence intervals\n"),
  print(bootstrap_ci),

  file = "outputs/question2_results_farokh.txt"
)

cat("\nQuestion 2 analysis completed successfully.\n")

# 14. Additional proportional odds diagnostic
# Based on the Week 10 practical

matches$not_loss <- as.integer(
  matches$result != "Loss"
)

matches$win <- as.integer(
  matches$result == "Win"
)

model_not_loss <- glm(
  not_loss ~ home_away + opponent_rank,
  family = binomial,
  data = matches
)

model_win <- glm(
  win ~ home_away + opponent_rank,
  family = binomial,
  data = matches
)

threshold_comparison <- cbind(
  Not_loss = coef(model_not_loss),
  Win = coef(model_win)
)

print(threshold_comparison)

capture.output(
  cat("\nAdditional proportional odds diagnostic\n"),
  print(summary(model_not_loss)),
  print(summary(model_win)),
  print(threshold_comparison),
  file = "outputs/question2_results_farokh.txt",
  append = TRUE
)

cat("\nAdditional diagnostic completed successfully.\n")

