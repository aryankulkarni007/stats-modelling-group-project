# MTH6134 Statistical Modelling II
# Group Project - Week 9
# Contingency Tables II
# Farokh - 13 December 2026

# 1. Prepare the player dataset

players <- read.csv("league_players.csv")

dir.create("outputs", showWarnings = FALSE)

stopifnot(
  !anyNA(players[, c("age", "training_load",
                     "prev_injuries", "injured")])
)

players$Injury <- factor(
  players$injured,
  levels = c(0, 1),
  labels = c("No", "Yes")
)

players$AgeGroup <- cut(
  players$age,
  breaks = c(-Inf, 24, 29, Inf),
  labels = c("Young", "Middle", "Older")
)

players$Load <- factor(
  ifelse(players$training_load >= 4,
         "High", "Low"),
  levels = c("Low", "High")
)

players$History <- factor(
  ifelse(players$prev_injuries > 0,
         "Any", "None"),
  levels = c("None", "Any")
)

# Grouping is exploratory and loses information.
# The original numerical predictors are retained
# for the primary logistic regression analysis.

# 2. Marginal and conditional contingency tables

tab_marginal <- with(
  players, table(Load, Injury)
)

tab_age <- with(
  players, table(Load, Injury, AgeGroup)
)

tab_history <- with(
  players, table(Load, Injury, History)
)

print(tab_marginal)
print(tab_age)
print(tab_history)

print(prop.table(tab_age, c(1, 3)))

# 3. Calculate odds ratios manually

# Odds of injury for high training load
# divided by odds for low training load.

calculate_OR <- function(tab) {

  counts <- c(
    tab["High", "Yes"],
    tab["High", "No"],
    tab["Low", "Yes"],
    tab["Low", "No"]
  )

  # Continuity correction only for zero cells
  if (any(counts == 0)) {
    counts <- counts + 0.5
  }

  log_or <- log(
    counts[1] * counts[4] /
      (counts[2] * counts[3])
  )

  se <- sqrt(sum(1 / counts))

  c(
    Odds_ratio = exp(log_or),
    Lower_95 = exp(log_or - 1.96 * se),
    Upper_95 = exp(log_or + 1.96 * se)
  )
}

marginal_OR <- calculate_OR(tab_marginal)

age_OR <- t(sapply(
  dimnames(tab_age)[[3]],
  function(g) calculate_OR(tab_age[, , g])
))

history_OR <- t(sapply(
  dimnames(tab_history)[[3]],
  function(g) calculate_OR(tab_history[, , g])
))

print(marginal_OR)
print(age_OR)
print(history_OR)

# 4. Mantel-Haenszel adjusted associations

# Explicit ordering ensures the odds ratio is
# high versus low load for injury versus no injury.

mh_age <- mantelhaen.test(
  tab_age[c("High", "Low"),
          c("Yes", "No"), ],
  correct = FALSE
)

mh_history <- mantelhaen.test(
  tab_history[c("High", "Low"),
              c("Yes", "No"), ],
  correct = FALSE
)

print(mh_age)
print(mh_history)

# The common odds ratio summarises association
# across strata, assuming approximate homogeneity.

# 5. Three-way log-linear models

age_cells <- as.data.frame(tab_age)

# Complete independence: [L][I][A]

ll_independent <- glm(
  Freq ~ Load + Injury + AgeGroup,
  family = poisson,
  data = age_cells
)

# Joint independence: [LI][A]

ll_joint <- glm(
  Freq ~ Load * Injury + AgeGroup,
  family = poisson,
  data = age_cells
)

# Conditional independence: [LA][IA]
# Load and injury independent given age group.

ll_conditional <- glm(
  Freq ~ Load * AgeGroup +
    Injury * AgeGroup,
  family = poisson,
  data = age_cells
)

# Homogeneous association: [LI][LA][IA]
# All two-way interactions, no three-way interaction.

ll_pairwise <- glm(
  Freq ~ (Load + Injury + AgeGroup)^2,
  family = poisson,
  data = age_cells
)

# Saturated model: [LIA]

ll_saturated <- glm(
  Freq ~ Load * Injury * AgeGroup,
  family = poisson,
  data = age_cells
)

# 6. Compare log-linear models

model_table <- function(models) {

  do.call(rbind, lapply(models, function(m) {

    df <- df.residual(m)

    data.frame(
      Parameters = m$rank,
      Deviance = deviance(m),
      Residual_df = df,
      AIC = AIC(m),
      GOF_p = if (df > 0) {
        pchisq(deviance(m), df,
               lower.tail = FALSE)
      } else {
        NA_real_
      },
      Minimum_fitted = min(fitted(m))
    )
  }))
}

age_models <- list(
  Complete_independence = ll_independent,
  Joint_independence = ll_joint,
  Conditional_independence = ll_conditional,
  Homogeneous_association = ll_pairwise,
  Saturated = ll_saturated
)

age_comparison <- model_table(age_models)

print(age_comparison)

# Test whether load and injury are associated
# after accounting for age group.

test_conditional <- anova(
  ll_conditional,
  ll_pairwise,
  test = "Chisq"
)

# Test whether the association differs by age.

test_threeway <- anova(
  ll_pairwise,
  ll_saturated,
  test = "Chisq"
)

print(test_conditional)
print(test_threeway)

print(drop1(ll_pairwise, test = "Chisq"))

# Use homogeneous association as a provisional
# parsimonious model for the grouped analysis.

ll_final <- ll_pairwise

# 7. Observed and fitted frequencies

age_cells$Fitted <- fitted(ll_final)

age_cells$Pearson_residual <- residuals(
  ll_final, type = "pearson"
)

age_cells$Deviance_residual <- residuals(
  ll_final, type = "deviance"
)

print(age_cells)

# 8. Logistic regression equivalence

logistic_marginal <- glm(
  injured ~ Load,
  family = binomial,
  data = players
)

logistic_adjusted <- glm(
  injured ~ Load + AgeGroup,
  family = binomial,
  data = players
)

logistic_interaction <- glm(
  injured ~ Load * AgeGroup,
  family = binomial,
  data = players
)

print(summary(logistic_adjusted))

print(anova(
  logistic_adjusted,
  logistic_interaction,
  test = "Chisq"
))

# The Load:Injury interaction in the log-linear
# model corresponds to the load coefficient
# in the adjusted logistic regression.

equivalence <- c(
  Loglinear =
    unname(coef(ll_pairwise)["LoadHigh:InjuryYes"]),
  Logistic =
    unname(coef(logistic_adjusted)["LoadHigh"])
)

print(equivalence)

stopifnot(
  abs(equivalence[1] - equivalence[2]) < 1e-5
)

# 9. Adjust for previous injury history

history_cells <- as.data.frame(tab_history)

history_conditional <- glm(
  Freq ~ Load * History + Injury * History,
  family = poisson,
  data = history_cells
)

history_pairwise <- glm(
  Freq ~ (Load + Injury + History)^2,
  family = poisson,
  data = history_cells
)

history_saturated <- glm(
  Freq ~ Load * Injury * History,
  family = poisson,
  data = history_cells
)

history_comparison <- model_table(list(
  Conditional_independence = history_conditional,
  Homogeneous_association = history_pairwise,
  Saturated = history_saturated
))

print(history_comparison)

print(anova(
  history_conditional,
  history_pairwise,
  history_saturated,
  test = "Chisq"
))

# 10. Adjust for age and history simultaneously

logistic_both <- glm(
  injured ~ Load + AgeGroup + History,
  family = binomial,
  data = players
)

logistic_both_int <- glm(
  injured ~ Load * AgeGroup + History,
  family = binomial,
  data = players
)

print(summary(logistic_both))

print(anova(
  logistic_both,
  logistic_both_int,
  test = "Chisq"
))

logistic_OR <- function(model) {

  b <- coef(model)["LoadHigh"]
  se <- sqrt(vcov(model)["LoadHigh", "LoadHigh"])

  setNames(
    exp(c(b, b - 1.96 * se, b + 1.96 * se)),
    c("Odds_ratio", "Lower_95", "Upper_95")
  )
}

adjusted_OR <- rbind(
  Marginal = logistic_OR(logistic_marginal),
  Age_adjusted = logistic_OR(logistic_adjusted),
  Age_and_history = logistic_OR(logistic_both)
)

print(adjusted_OR)

# 11. Investigate Simpson's paradox

# Compare the direction of marginal and
# conditional associations.

simpson_age <- all(
  sign(log(age_OR[, "Odds_ratio"])) ==
    -sign(log(marginal_OR["Odds_ratio"]))
)

simpson_history <- all(
  sign(log(history_OR[, "Odds_ratio"])) ==
    -sign(log(marginal_OR["Odds_ratio"]))
)

print(c(
  Reversal_by_age = simpson_age,
  Reversal_by_history = simpson_history
))

# Changes in odds ratios do not necessarily
# establish confounding, because odds ratios
# are non-collapsible.

# 12. Revisit the original continuous model

players$age_c <- players$age - 25
players$load_c <- players$training_load - 3

continuous_add <- glm(
  injured ~ age_c + load_c + prev_injuries,
  family = binomial,
  data = players
)

continuous_int <- glm(
  injured ~ age_c * load_c + prev_injuries,
  family = binomial,
  data = players
)

continuous_test <- anova(
  continuous_add,
  continuous_int,
  test = "Chisq"
)

print(continuous_test)

print(AIC(
  logistic_both,
  logistic_both_int,
  continuous_add,
  continuous_int
))

# Grouping continuous age and ordinal load
# can reduce the ability to detect interactions.

# 13. Calculate stratum-specific injury risks

risk_table <- aggregate(
  injured ~ AgeGroup + Load,
  data = players,
  FUN = mean
)

names(risk_table)[3] <- "Risk"

print(risk_table)

# 14. Forest plot of odds ratios

forest_data <- rbind(
  Marginal = marginal_OR,
  age_OR,
  MH_age_adjusted = c(
    unname(mh_age$estimate),
    mh_age$conf.int[1:2]
  )
)

rownames(forest_data) <- c(
  "Marginal",
  "Age 24 and under",
  "Age 25-29",
  "Age 30 and over",
  "MH age-adjusted"
)

png(
  "outputs/week9_conditional_OR_farokh.png",
  width = 1500, height = 1000, res = 160
)

par(mar = c(5, 12, 4, 2))

y <- rev(seq_len(nrow(forest_data)))

plot(
  forest_data[, "Odds_ratio"], y,
  log = "x",
  xlim = range(forest_data[, 2:3], 1),
  ylim = c(0.5, nrow(forest_data) + 0.5),
  yaxt = "n",
  pch = 19,
  col = "steelblue",
  main = "Training load and injury odds",
  xlab = "Odds ratio: high versus low load",
  ylab = ""
)

axis(
  2, at = y,
  labels = rownames(forest_data),
  las = 1
)

arrows(
  forest_data[, "Lower_95"], y,
  forest_data[, "Upper_95"], y,
  angle = 90,
  code = 3,
  length = 0.05,
  lwd = 2,
  col = "steelblue"
)

abline(v = 1, col = "grey40", lty = 2)

dev.off()

# 15. Injury risk by age and training load

risk_matrix <- xtabs(
  Risk ~ Load + AgeGroup,
  data = risk_table
)

png(
  "outputs/week9_age_load_risk_farokh.png",
  width = 1500, height = 1000, res = 160
)

barplot(
  risk_matrix * 100,
  beside = TRUE,
  col = c("steelblue", "tomato3"),
  names.arg = c("24 and under",
                "25-29", "30 and over"),
  ylim = c(0, max(risk_matrix) * 125),
  main = "Observed injury risk by age and load",
  xlab = "Age group",
  ylab = "Players injured (%)",
  legend.text = c("Load 1-3", "Load 4-5"),
  args.legend = list(
    x = "topleft", bty = "n"
  )
)

dev.off()

# 16. Log-linear model diagnostics

png(
  "outputs/week9_loglinear_diagnostics_farokh.png",
  width = 1800, height = 900, res = 160
)

par(mfrow = c(1, 2))

plot(
  age_cells$Fitted,
  age_cells$Freq,
  pch = 19,
  col = "steelblue",
  main = "Observed versus fitted counts",
  xlab = "Fitted cell count",
  ylab = "Observed cell count"
)

abline(0, 1, col = "red", lty = 2)

plot(
  age_cells$Fitted,
  age_cells$Pearson_residual,
  pch = 19,
  col = "steelblue",
  main = "Pearson residuals",
  xlab = "Fitted cell count",
  ylab = "Pearson residual"
)

abline(h = c(-2, 0, 2), lty = 2)

dev.off()

# 17. Conditional independence graph

# All three pairwise associations are present.
# The graph alone does not distinguish the
# homogeneous association and saturated models.

png(
  "outputs/week9_independence_graph_farokh.png",
  width = 1200, height = 1000, res = 160
)

plot(
  c(0, 10), c(0, 9),
  type = "n",
  axes = FALSE,
  xlab = "", ylab = "",
  main = "Homogeneous association model"
)

segments(2, 2, 8, 2, lwd = 2)
segments(2, 2, 5, 7, lwd = 2)
segments(8, 2, 5, 7, lwd = 2)

symbols(
  c(2, 8, 5),
  c(2, 2, 7),
  circles = rep(1.15, 3),
  inches = FALSE,
  bg = "lightblue",
  add = TRUE
)

text(
  c(2, 8, 5),
  c(2, 2, 7),
  labels = c("Load", "Injury", "Age"),
  font = 2
)

text(
  5, 0.3,
  "Pairwise associations; no three-way term",
  cex = 0.9
)

dev.off()

# 18. Save numerical results

writeLines(capture.output({

  cat("MTH6134 - WEEK 9\n")
  cat("Author: Farokh\n")
  cat("Contingency Tables II\n\n")

  cat("MARGINAL TABLE\n")
  print(tab_marginal)

  cat("\nAGE-STRATIFIED TABLES\n")
  print(tab_age)

  cat("\nINJURY HISTORY TABLES\n")
  print(tab_history)

  cat("\nMARGINAL ODDS RATIO\n")
  print(marginal_OR)

  cat("\nAGE-SPECIFIC ODDS RATIOS\n")
  print(age_OR)

  cat("\nHISTORY-SPECIFIC ODDS RATIOS\n")
  print(history_OR)

  cat("\nMANTEL-HAENSZEL TESTS\n")
  print(mh_age)
  print(mh_history)

  cat("\nLOG-LINEAR MODEL COMPARISONS\n")
  print(age_comparison)
  print(test_conditional)
  print(test_threeway)
  print(drop1(ll_pairwise, test = "Chisq"))
  print(summary(ll_final))

  cat("\nOBSERVED AND FITTED COUNTS\n")
  print(age_cells)

  cat("\nLOGISTIC AND LOG-LINEAR EQUIVALENCE\n")
  print(equivalence)

  cat("\nHISTORY LOG-LINEAR MODELS\n")
  print(history_comparison)
  print(anova(
    history_conditional,
    history_pairwise,
    history_saturated,
    test = "Chisq"
  ))

  cat("\nADJUSTED LOGISTIC ODDS RATIOS\n")
  print(adjusted_OR)

  cat("\nAGE INTERACTION ADJUSTED FOR HISTORY\n")
  print(anova(
    logistic_both,
    logistic_both_int,
    test = "Chisq"
  ))

  cat("\nSIMPSON REVERSAL CHECKS\n")
  print(c(
    Reversal_by_age = simpson_age,
    Reversal_by_history = simpson_history
  ))

  cat("\nCONTINUOUS VARIABLE MODELS\n")
  print(continuous_test)
  print(AIC(
    logistic_both,
    logistic_both_int,
    continuous_add,
    continuous_int
  ))

  cat("\nOBSERVED INJURY RISKS\n")
  print(risk_table)

  cat("\nLIMITATIONS\n")
  cat("Categorisation loses information.\n")
  cat("Grouping thresholds are exploratory.\n")
  cat("Associations do not establish causality.\n")
  cat("Odds ratios are non-collapsible.\n")
  cat("Players may be dependent within teams.\n")
  cat("Mixed models will address clustering in Week 11.\n")

  cat("\nSESSION INFORMATION\n")
  print(sessionInfo())

}), "outputs/week9_results_farokh.txt")

# 19. Confirm generated files

print(list.files("outputs", pattern = "^week9_"))

cat("\nWeek 9 analysis completed successfully.\n")
