# MTH6134 Statistical Modelling II
# Group Project - Week 8
# Contingency Tables I
# Farokh


# 1. Load and prepare datasets

players <- read.csv("league_players.csv")
matches <- read.csv("ashford_matches.csv")

dir.create("outputs", showWarnings = FALSE)

set.seed(6134)

players$Injury <- factor(
  players$injured,
  levels = c(0, 1),
  labels = c("No", "Yes")
)

players$Position <- factor(
  players$position,
  levels = c("DEF", "MID", "FWD", "GK")
)

players$Load <- factor(
  players$training_load,
  levels = 1:5
)

# Group previous injuries into three categories

players$History <- cut(
  players$prev_injuries,
  breaks = c(-Inf, 0, 1, Inf),
  labels = c("None", "One", "Two_plus")
)

matches$Venue <- factor(
  matches$home_away,
  levels = c("Away", "Home")
)

matches$Result <- factor(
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

# 2. Construct two-way contingency tables

tab_history <- with(
  players, table(History, Injury)
)

tab_load <- with(
  players, table(Load, Injury)
)

tab_position <- with(
  players, table(Position, Injury)
)

tab_venue <- with(
  matches, table(Venue, Result)
)

addmargins(tab_history)
addmargins(tab_load)
addmargins(tab_position)
addmargins(tab_venue)

# Row percentages

round(prop.table(tab_history, 1) * 100, 2)
round(prop.table(tab_load, 1) * 100, 2)
round(prop.table(tab_position, 1) * 100, 2)
round(prop.table(tab_venue, 1) * 100, 2)

# 3. Calculate expected frequencies manually

expected_history <- outer(
  rowSums(tab_history),
  colSums(tab_history)
) / sum(tab_history)

dimnames(expected_history) <-
  dimnames(tab_history)

print(round(expected_history, 3))

# Pearson chi-squared statistic

X2_history <- sum(
  (tab_history - expected_history)^2 /
    expected_history
)

df_history <- (nrow(tab_history) - 1) *
  (ncol(tab_history) - 1)

p_history <- pchisq(
  X2_history,
  df = df_history,
  lower.tail = FALSE
)

c(
  Pearson = X2_history,
  df = df_history,
  p_value = p_history
)

# Compare manual calculation with R

chisq.test(tab_history, correct = FALSE)

# 4. Tests of categorical association

analyse_table <- function(tab) {

  test <- suppressWarnings(
    chisq.test(tab, correct = FALSE)
  )

  # Likelihood ratio statistic
  positive <- tab > 0

  G2 <- 2 * sum(
    tab[positive] *
      log(tab[positive] /
            test$expected[positive])
  )

  # Monte Carlo test for sparse tables
  simulated <- chisq.test(
    tab,
    simulate.p.value = TRUE,
    B = 19999
  )

  # Cramer's V measures association strength
  V <- sqrt(
    as.numeric(test$statistic) /
      (sum(tab) *
         min(nrow(tab) - 1,
             ncol(tab) - 1))
  )

  data.frame(
    Pearson_X2 = as.numeric(test$statistic),
    df = as.numeric(test$parameter),
    Pearson_p = test$p.value,
    Likelihood_ratio = G2,
    LR_p = pchisq(
      G2, df = test$parameter,
      lower.tail = FALSE
    ),
    Simulated_p = simulated$p.value,
    Minimum_expected = min(test$expected),
    Percent_expected_below_5 =
      mean(test$expected < 5) * 100,
    Cramers_V = V
  )
}

association_results <- rbind(
  History_injury = analyse_table(tab_history),
  Load_injury = analyse_table(tab_load),
  Position_injury = analyse_table(tab_position),
  Venue_result = analyse_table(tab_venue)
)

# Holm adjustment as an additional check
# for multiple exploratory comparisons

association_results$Holm_p <- p.adjust(
  association_results$Pearson_p,
  method = "holm"
)

print(association_results)

# 5. Standardised residuals

history_residuals <- chisq.test(
  tab_history, correct = FALSE
)$stdres

load_residuals <- suppressWarnings(
  chisq.test(tab_load, correct = FALSE)
)$stdres

position_residuals <- chisq.test(
  tab_position, correct = FALSE
)$stdres

venue_residuals <- chisq.test(
  tab_venue, correct = FALSE
)$stdres

round(history_residuals, 3)
round(load_residuals, 3)
round(position_residuals, 3)
round(venue_residuals, 3)

# Large absolute standardised residuals
# identify cells that depart from independence.
# They are exploratory diagnostic measures.

# 6. Log-linear models for injury history

history_cells <- as.data.frame(tab_history)

# Model sequence follows the bacteria practical

ll0 <- glm(
  Freq ~ 1,
  family = poisson,
  data = history_cells
)

ll1 <- glm(
  Freq ~ History,
  family = poisson,
  data = history_cells
)

ll2 <- glm(
  Freq ~ History + Injury,
  family = poisson,
  data = history_cells
)

ll3 <- glm(
  Freq ~ History * Injury,
  family = poisson,
  data = history_cells
)

anova(ll0, ll1, ll2, ll3,
      test = "Chisq")

AIC(ll0, ll1, ll2, ll3)

summary(ll3)

# Test independence against the saturated model

anova(ll2, ll3, test = "Chisq")

# Independence model fitted counts should
# equal the expected contingency table counts

history_cells$Expected_independent <-
  fitted(ll2)

history_cells$Expected_saturated <-
  fitted(ll3)

print(history_cells)

# 7. Fitted log-means and adjusted log-means

log_means <- matrix(
  predict(ll3, type = "link"),
  nrow = nrow(tab_history),
  dimnames = dimnames(tab_history)
)

adjusted_log_means <-
  log_means - coef(ll3)[1]

print(round(log_means, 4))
print(round(adjusted_log_means, 4))

# 8. Interaction as a difference of differences

dd_one <- (
  log_means["One", "Yes"] -
    log_means["One", "No"]
) - (
  log_means["None", "Yes"] -
    log_means["None", "No"]
)

dd_two <- (
  log_means["Two_plus", "Yes"] -
    log_means["Two_plus", "No"]
) - (
  log_means["None", "Yes"] -
    log_means["None", "No"]
)

interaction_comparison <- cbind(
  Difference_of_differences =
    c(dd_one, dd_two),
  Loglinear_coefficient =
    coef(ll3)[c(
      "HistoryOne:InjuryYes",
      "HistoryTwo_plus:InjuryYes"
    )]
)

print(interaction_comparison)

# 9. Logistic regression equivalence

logistic_history <- glm(
  injured ~ History,
  family = binomial,
  data = players
)

summary(logistic_history)

equivalence <- cbind(
  Logistic = coef(logistic_history)[-1],
  Loglinear = coef(ll3)[c(
    "HistoryOne:InjuryYes",
    "HistoryTwo_plus:InjuryYes"
  )]
)

print(equivalence)

# Both models estimate the same log odds ratios

stopifnot(
  max(abs(equivalence[, 1] -
            equivalence[, 2])) < 1e-5
)

# Odds ratios and Wald confidence intervals

history_OR <- exp(cbind(
  Odds_ratio = coef(logistic_history),
  confint.default(logistic_history)
))

print(history_OR)

# 10. Compare numerical and categorical history

history_numeric <- glm(
  injured ~ prev_injuries,
  family = binomial,
  data = players
)

history_factor <- glm(
  injured ~ factor(prev_injuries),
  family = binomial,
  data = players
)

# Test departure from a linear logit relationship

anova(history_numeric,
      history_factor,
      test = "Chisq")

AIC(history_numeric,
    logistic_history,
    history_factor)

exp(cbind(
  Estimate = coef(history_numeric),
  confint.default(history_numeric)
))

# Grouping is useful for interpretation but
# may discard information from the original count.

# 11. Injury proportions and exact confidence intervals

injury_risk <- function(tab) {

  results <- lapply(
    seq_len(nrow(tab)),
    function(i) {

      injured <- tab[i, "Yes"]
      total <- sum(tab[i, ])

      interval <- binom.test(
        injured, total
      )$conf.int

      data.frame(
        Category = rownames(tab)[i],
        Players = total,
        Injured = injured,
        Risk = injured / total,
        Lower_95 = interval[1],
        Upper_95 = interval[2]
      )
    }
  )

  do.call(rbind, results)
}

history_risk <- injury_risk(tab_history)
load_risk <- injury_risk(tab_load)
position_risk <- injury_risk(tab_position)

print(history_risk)
print(load_risk)
print(position_risk)

# 12. Venue and match outcome

venue_cells <- as.data.frame(tab_venue)

venue_independent <- glm(
  Freq ~ Venue + Result,
  family = poisson,
  data = venue_cells
)

venue_saturated <- glm(
  Freq ~ Venue * Result,
  family = poisson,
  data = venue_cells
)

anova(
  venue_independent,
  venue_saturated,
  test = "Chisq"
)

# Compare wins with non-wins

matches$Win <- factor(
  matches$Result == "Win",
  levels = c(FALSE, TRUE),
  labels = c("No", "Yes")
)

tab_win <- with(
  matches, table(Venue, Win)
)

print(tab_win)

win_test <- fisher.test(tab_win)

print(win_test)

# 13. Plot injury probabilities

plot_risk <- function(d, heading, x_label) {

  x <- seq_len(nrow(d))

  plot(
    x, d$Risk * 100,
    ylim = c(0, max(d$Upper_95) * 110),
    xaxt = "n",
    pch = 19,
    col = "steelblue",
    main = heading,
    xlab = x_label,
    ylab = "Players injured (%)"
  )

  axis(
    1, at = x,
    labels = d$Category
  )

  arrows(
    x, d$Lower_95 * 100,
    x, d$Upper_95 * 100,
    angle = 90,
    code = 3,
    length = 0.05,
    col = "steelblue",
    lwd = 2
  )

  abline(
    h = mean(players$injured) * 100,
    col = "grey50",
    lty = 2
  )
}

png(
  "outputs/week8_injury_risks_farokh.png",
  width = 2100, height = 800, res = 170
)

par(mfrow = c(1, 3))

plot_risk(
  history_risk,
  "Previous injuries",
  "Injury history"
)

plot_risk(
  load_risk,
  "Training load",
  "Training load score"
)

plot_risk(
  position_risk,
  "Playing position",
  "Position"
)

dev.off()

# 14. Plot contingency table residuals

residual_heatmap <- function(mat, heading) {

  nr <- nrow(mat)
  nc <- ncol(mat)

  limit <- max(2, abs(mat))

  colours <- colorRampPalette(
    c("tomato3", "white", "steelblue")
  )(101)

  image(
    seq_len(nc),
    seq_len(nr),
    t(mat),
    col = colours,
    zlim = c(-limit, limit),
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = "",
    main = heading
  )

  axis(1, at = seq_len(nc),
       labels = colnames(mat))

  axis(2, at = seq_len(nr),
       labels = rownames(mat),
       las = 1)

  for (i in seq_len(nr)) {
    for (j in seq_len(nc)) {
      text(
        j, i,
        labels = round(mat[i, j], 2)
      )
    }
  }
}

png(
  "outputs/week8_table_residuals_farokh.png",
  width = 1800, height = 1400, res = 180
)

par(mfrow = c(2, 2),
    mar = c(4, 6, 4, 2))

residual_heatmap(
  history_residuals,
  "Injury history and injury"
)

residual_heatmap(
  load_residuals,
  "Training load and injury"
)

residual_heatmap(
  position_residuals,
  "Position and injury"
)

residual_heatmap(
  venue_residuals,
  "Venue and result"
)

dev.off()

# 15. Compare observed and expected counts

png(
  "outputs/week8_observed_expected_farokh.png",
  width = 1800, height = 900, res = 180
)

par(mfrow = c(1, 2))

for (status in c("No", "Yes")) {

  barplot(
    rbind(
      Observed = tab_history[, status],
      Expected = expected_history[, status]
    ),
    beside = TRUE,
    col = c("steelblue", "grey75"),
    main = paste("Injury:", status),
    xlab = "Previous injuries",
    ylab = "Number of players",
    legend.text = TRUE,
    args.legend = list(
      x = "topright",
      bty = "n",
      cex = 0.8
    )
  )
}

dev.off()

# 16. Match results by venue

png(
  "outputs/week8_match_results_farokh.png",
  width = 1400, height = 1000, res = 160
)

barplot(
  t(prop.table(tab_venue, 1)) * 100,
  beside = FALSE,
  col = c("tomato3", "grey75", "steelblue"),
  main = "Match outcomes by venue",
  xlab = "Venue",
  ylab = "Percentage of matches",
  ylim = c(0, 115),
  legend.text = TRUE,
  args.legend = list(
    x = "topright",
    bty = "n",
    horiz = TRUE
  )
)

dev.off()

# 17. Save numerical results

writeLines(capture.output({

  cat("MTH6134 - WEEK 8\n")
  cat("Author: Farokh\n")
  cat("Contingency Tables I\n\n")

  cat("INJURY HISTORY TABLE\n")
  print(addmargins(tab_history))

  cat("\nTRAINING LOAD TABLE\n")
  print(addmargins(tab_load))

  cat("\nPOSITION TABLE\n")
  print(addmargins(tab_position))

  cat("\nVENUE AND RESULT TABLE\n")
  print(addmargins(tab_venue))

  cat("\nEXPECTED HISTORY COUNTS\n")
  print(expected_history)

  cat("\nMANUAL PEARSON TEST\n")
  print(c(
    Pearson = X2_history,
    df = df_history,
    p_value = p_history
  ))

  cat("\nASSOCIATION TESTS\n")
  print(association_results)

  cat("\nSTANDARDISED RESIDUALS\n")
  print(history_residuals)
  print(load_residuals)
  print(position_residuals)
  print(venue_residuals)

  cat("\nLOG-LINEAR MODEL SELECTION\n")
  print(anova(ll0, ll1, ll2, ll3,
              test = "Chisq"))
  print(AIC(ll0, ll1, ll2, ll3))
  print(summary(ll3))

  cat("\nOBSERVED AND FITTED COUNTS\n")
  print(history_cells)

  cat("\nFITTED LOG-MEANS\n")
  print(log_means)

  cat("\nADJUSTED LOG-MEANS\n")
  print(adjusted_log_means)

  cat("\nINTERACTION VERIFICATION\n")
  print(interaction_comparison)

  cat("\nLOGISTIC AND LOG-LINEAR EQUIVALENCE\n")
  print(equivalence)

  cat("\nINJURY HISTORY ODDS RATIOS\n")
  print(history_OR)

  cat("\nALTERNATIVE HISTORY REPRESENTATIONS\n")
  print(anova(history_numeric,
              history_factor,
              test = "Chisq"))
  print(AIC(history_numeric,
            logistic_history,
            history_factor))

  cat("\nINJURY PROBABILITIES AND EXACT CIs\n")
  print(history_risk)
  print(load_risk)
  print(position_risk)

  cat("\nVENUE LOG-LINEAR MODELS\n")
  print(anova(venue_independent,
              venue_saturated,
              test = "Chisq"))

  cat("\nHOME AND AWAY WIN ODDS\n")
  print(tab_win)
  print(win_test)

  cat("\nLIMITATIONS\n")
  cat("Associations are marginal and unadjusted.\n")
  cat("Grouping may discard information.\n")
  cat("Player independence may be affected by team clustering.\n")
  cat("Conditional associations will be investigated in Week 9.\n")

  cat("\nSESSION INFORMATION\n")
  print(sessionInfo())

}), "outputs/week8_results_farokh.txt")

# 18. Verify output files

print(list.files(
  "outputs",
  pattern = "^week8_"
))

cat("\nWeek 8 analysis completed successfully.\n")
