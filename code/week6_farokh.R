# MTH6134 Statistical Modelling II
# Group Project - Week 6
# Poisson Regression
# Farokh


# 1. Load and prepare the match dataset

matches <- read.csv("ashford_matches.csv")

matches$home_away <- factor(
  matches$home_away,
  levels = c("Away", "Home")
)

# Express opponent rank in five-position units
# and centre it at 12.5 for easier interpretation.

matches$rank5 <- (matches$opponent_rank - 12.5) / 5

dir.create("outputs", showWarnings = FALSE)

# 2. Exploratory analysis

summary(matches)

table(matches$home_away)

count_summary <- data.frame(
  Response = c("Goals scored", "Goals conceded"),
  Mean = c(mean(matches$goals_scored),
           mean(matches$goals_conceded)),
  Variance = c(var(matches$goals_scored),
               var(matches$goals_conceded)),
  Zeros = c(sum(matches$goals_scored == 0),
            sum(matches$goals_conceded == 0))
)

print(count_summary)

venue_means <- aggregate(
  cbind(goals_scored, goals_conceded) ~ home_away,
  data = matches,
  FUN = mean
)

print(venue_means)

# Marginal means and variances are descriptive.
# Dispersion should be assessed after fitting
# the explanatory variables.

# 3. Poisson models for goals scored

scored_null <- glm(
  goals_scored ~ 1,
  family = poisson,
  data = matches
)

scored_venue <- glm(
  goals_scored ~ home_away,
  family = poisson,
  data = matches
)

scored_rank <- glm(
  goals_scored ~ rank5,
  family = poisson,
  data = matches
)

scored_add <- glm(
  goals_scored ~ home_away + rank5,
  family = poisson,
  data = matches
)

scored_int <- glm(
  goals_scored ~ home_away * rank5,
  family = poisson,
  data = matches
)

scored_quad <- glm(
  goals_scored ~ home_away + rank5 + I(rank5^2),
  family = poisson,
  data = matches
)

summary(scored_add)

# 4. Model selection for goals scored

anova(scored_null, scored_add, test = "Chisq")

anova(scored_venue, scored_add, test = "Chisq")

anova(scored_rank, scored_add, test = "Chisq")

anova(scored_add, scored_int, test = "Chisq")

anova(scored_add, scored_quad, test = "Chisq")

drop1(scored_add, test = "Chisq")

AIC(scored_null, scored_venue, scored_rank,
    scored_add, scored_int, scored_quad)

# Retain the additive model as a parsimonious
# primary model. The quadratic model is also
# investigated as a sensitivity analysis.

scored_final <- scored_add

# 5. Poisson models for goals conceded

conceded_null <- glm(
  goals_conceded ~ 1,
  family = poisson,
  data = matches
)

conceded_venue <- glm(
  goals_conceded ~ home_away,
  family = poisson,
  data = matches
)

conceded_rank <- glm(
  goals_conceded ~ rank5,
  family = poisson,
  data = matches
)

conceded_add <- glm(
  goals_conceded ~ home_away + rank5,
  family = poisson,
  data = matches
)

conceded_int <- glm(
  goals_conceded ~ home_away * rank5,
  family = poisson,
  data = matches
)

conceded_quad <- glm(
  goals_conceded ~ home_away + rank5 + I(rank5^2),
  family = poisson,
  data = matches
)

summary(conceded_add)

anova(conceded_null, conceded_add,
      test = "Chisq")

anova(conceded_venue, conceded_add,
      test = "Chisq")

anova(conceded_rank, conceded_add,
      test = "Chisq")

anova(conceded_add, conceded_int,
      test = "Chisq")

anova(conceded_add, conceded_quad,
      test = "Chisq")

drop1(conceded_add, test = "Chisq")

AIC(conceded_null, conceded_venue,
    conceded_rank, conceded_add,
    conceded_int, conceded_quad)

conceded_final <- conceded_add

# 6. Compare log and square-root links

# Following the Week 6 practical.

scored_sqrt <- glm(
  goals_scored ~ home_away + rank5,
  family = poisson(link = "sqrt"),
  data = matches
)

conceded_sqrt <- glm(
  goals_conceded ~ home_away + rank5,
  family = poisson(link = "sqrt"),
  data = matches
)

link_comparison <- data.frame(
  Response = rep(c("Scored", "Conceded"), each = 2),
  Link = rep(c("Log", "Square root"), 2),
  AIC = c(AIC(scored_final), AIC(scored_sqrt),
          AIC(conceded_final), AIC(conceded_sqrt)),
  Deviance = c(deviance(scored_final),
               deviance(scored_sqrt),
               deviance(conceded_final),
               deviance(conceded_sqrt))
)

print(link_comparison)

# The log link provides convenient multiplicative
# interpretation and guarantees positive means.

# 7. Goodness-of-fit and dispersion

gof <- function(model) {

  pearson <- sum(
    residuals(model, type = "pearson")^2
  )

  df <- df.residual(model)

  c(
    Deviance = deviance(model),
    Residual_df = df,
    Pearson = pearson,
    Dispersion = pearson / df,
    Approx_deviance_p = pchisq(
      deviance(model), df,
      lower.tail = FALSE
    ),
    Approx_Pearson_p = pchisq(
      pearson, df,
      lower.tail = FALSE
    )
  )
}

gof_results <- rbind(
  Goals_scored = gof(scored_final),
  Goals_conceded = gof(conceded_final)
)

print(gof_results)

# Small expected counts can make the asymptotic
# chi-square goodness-of-fit approximation unreliable.
# A simulation-based assessment is included below.

# 8. Quasi-Poisson sensitivity analysis

scored_quasi <- glm(
  goals_scored ~ home_away + rank5,
  family = quasipoisson,
  data = matches
)

conceded_quasi <- glm(
  goals_conceded ~ home_away + rank5,
  family = quasipoisson,
  data = matches
)

summary(scored_quasi)
summary(conceded_quasi)

scored_se <- cbind(
  Poisson = sqrt(diag(vcov(scored_final))),
  Quasi = sqrt(diag(vcov(scored_quasi)))
)

conceded_se <- cbind(
  Poisson = sqrt(diag(vcov(conceded_final))),
  Quasi = sqrt(diag(vcov(conceded_quasi)))
)

print(scored_se)
print(conceded_se)

# Quasi-Poisson permits a dispersion parameter
# different from one.
# AIC is not defined for quasi-likelihood models.
# Negative binomial regression is not required
# when there is no evidence of overdispersion.

# 9. Rate ratios and confidence intervals

rate_ratios <- function(model) {

  estimate <- coef(model)
  se <- sqrt(diag(vcov(model)))

  critical <- if (
    family(model)$family == "quasipoisson"
  ) {
    qt(0.975, df.residual(model))
  } else {
    qnorm(0.975)
  }

  exp(cbind(
    Rate_ratio = estimate,
    Lower_95 = estimate - critical * se,
    Upper_95 = estimate + critical * se
  ))
}

scored_rr <- rate_ratios(scored_final)
conceded_rr <- rate_ratios(conceded_final)

print(scored_rr)
print(conceded_rr)

print(rate_ratios(scored_quasi))
print(rate_ratios(conceded_quasi))

# home_awayHome: Home compared with Away.
# rank5: a five-position increase in opponent rank.
# Higher numerical rank represents weaker opponents.

# 10. Exposure offsets and crude scoring rates

venue_totals <- aggregate(
  cbind(goals_scored, goals_conceded) ~ home_away,
  data = matches,
  FUN = sum
)

venue_totals$matches_played <- as.numeric(
  table(matches$home_away)[
    as.character(venue_totals$home_away)
  ]
)

venue_totals$scoring_rate <-
  venue_totals$goals_scored /
  venue_totals$matches_played

venue_totals$conceding_rate <-
  venue_totals$goals_conceded /
  venue_totals$matches_played

print(venue_totals)

offset_scored <- glm(
  goals_scored ~ home_away +
    offset(log(matches_played)),
  family = poisson,
  data = venue_totals
)

offset_conceded <- glm(
  goals_conceded ~ home_away +
    offset(log(matches_played)),
  family = poisson,
  data = venue_totals
)

print(rate_ratios(offset_scored))
print(rate_ratios(offset_conceded))

# The offset models account for the number of
# matches represented by each aggregated row.
# The individual match models use one match as
# the exposure unit and require no varying offset.
# Aggregated two-cell models are saturated,
# so they cannot assess goodness of fit.

# 11. Influence and sensitivity analysis

scored_cook <- cooks.distance(scored_final)
conceded_cook <- cooks.distance(conceded_final)

scored_top <- which.max(scored_cook)
conceded_top <- which.max(conceded_cook)

matches[scored_top, ]
matches[conceded_top, ]

scored_sensitivity <- glm(
  goals_scored ~ home_away + rank5,
  family = poisson,
  data = matches[-scored_top, ]
)

conceded_sensitivity <- glm(
  goals_conceded ~ home_away + rank5,
  family = poisson,
  data = matches[-conceded_top, ]
)

scored_sensitivity_results <- cbind(
  Original = exp(coef(scored_final)),
  Sensitivity = exp(coef(scored_sensitivity))
)

conceded_sensitivity_results <- cbind(
  Original = exp(coef(conceded_final)),
  Sensitivity = exp(coef(conceded_sensitivity))
)

print(scored_sensitivity_results)
print(conceded_sensitivity_results)

# Retain all matches in the primary analysis.
# Large but plausible counts should not be removed
# solely because they are influential.

# 12. Simulation-based goodness-of-fit assessment

set.seed(6134)

simulate_gof <- function(model, data, B = 999) {

  response_name <- all.vars(formula(model))[1]

  observed <- c(
    Deviance = deviance(model),
    Pearson = sum(
      residuals(model, type = "pearson")^2
    ),
    Zeros = sum(data[[response_name]] == 0)
  )

  simulated <- replicate(B, {

    simulated_data <- data

    simulated_data[[response_name]] <- rpois(
      nrow(data),
      lambda = fitted(model)
    )

    simulated_model <- glm(
      formula(model),
      family = poisson,
      data = simulated_data
    )

    c(
      Deviance = deviance(simulated_model),
      Pearson = sum(
        residuals(simulated_model,
                  type = "pearson")^2
      ),
      Zeros = sum(
        simulated_data[[response_name]] == 0
      )
    )
  })

  upper <- vapply(
    seq_along(observed),
    function(i) {
      (1 + sum(simulated[i, ] >= observed[i])) /
        (B + 1)
    },
    numeric(1)
  )

  lower <- vapply(
    seq_along(observed),
    function(i) {
      (1 + sum(simulated[i, ] <= observed[i])) /
        (B + 1)
    },
    numeric(1)
  )

  results <- data.frame(
    Statistic = names(observed),
    Observed = as.numeric(observed),
    Simulation_mean = rowMeans(simulated),
    Lower_tail_p = lower,
    Upper_tail_p = upper,
    Two_sided_p = pmin(1, 2 * pmin(lower, upper))
  )

  list(
    results = results,
    simulated = simulated,
    observed = observed
  )
}

sim_scored <- simulate_gof(scored_final, matches)
sim_conceded <- simulate_gof(conceded_final, matches)

print(sim_scored$results)
print(sim_conceded$results)

# 13. Predictions across opponent ranks

prediction_data <- expand.grid(
  opponent_rank = sort(unique(matches$opponent_rank)),
  home_away = levels(matches$home_away)
)

prediction_data$home_away <- factor(
  prediction_data$home_away,
  levels = levels(matches$home_away)
)

prediction_data$rank5 <-
  (prediction_data$opponent_rank - 12.5) / 5

make_predictions <- function(model, newdata) {

  pred <- predict(
    model,
    newdata = newdata,
    type = "link",
    se.fit = TRUE
  )

  data.frame(
    newdata,
    Expected_goals = exp(pred$fit),
    Lower_95 = exp(pred$fit - 1.96 * pred$se.fit),
    Upper_95 = exp(pred$fit + 1.96 * pred$se.fit)
  )
}

pred_scored <- make_predictions(
  scored_final, prediction_data
)

pred_conceded <- make_predictions(
  conceded_final, prediction_data
)

pred_scored_quad <- make_predictions(
  scored_quad, prediction_data
)

# 14. Save exploratory plots

png("outputs/week6_exploration_farokh.png",
    width = 1800, height = 1400, res = 180)

par(mfrow = c(2, 2))

barplot(table(matches$goals_scored),
        col = "steelblue",
        main = "Goals scored",
        xlab = "Goals", ylab = "Frequency")

barplot(table(matches$goals_conceded),
        col = "tomato",
        main = "Goals conceded",
        xlab = "Goals", ylab = "Frequency")

boxplot(goals_scored ~ home_away,
        data = matches,
        col = "lightblue",
        main = "Goals scored by venue",
        xlab = "Venue", ylab = "Goals")

boxplot(goals_conceded ~ home_away,
        data = matches,
        col = "mistyrose",
        main = "Goals conceded by venue",
        xlab = "Venue", ylab = "Goals")

dev.off()

# 15. Save fitted goal-count plots

plot_predictions <- function(pred, response,
                             heading) {

  colours <- c(Away = "steelblue",
               Home = "tomato3")

  plot(matches$opponent_rank,
       matches[[response]],
       pch = 16,
       col = adjustcolor(
         colours[as.character(matches$home_away)],
         alpha.f = 0.6
       ),
       ylim = c(0, max(matches[[response]],
                       pred$Upper_95)),
       main = heading,
       xlab = "Opponent rank",
       ylab = "Goals per match")

  for (venue in levels(matches$home_away)) {

    d <- pred[pred$home_away == venue, ]
    colour <- colours[venue]

    polygon(
      c(d$opponent_rank, rev(d$opponent_rank)),
      c(d$Lower_95, rev(d$Upper_95)),
      col = adjustcolor(colour, 0.15),
      border = NA
    )

    lines(d$opponent_rank,
          d$Expected_goals,
          col = colour, lwd = 2)
  }

  legend("topleft",
         legend = names(colours),
         col = colours,
         lwd = 2, bty = "n")
}

png("outputs/week6_predictions_farokh.png",
    width = 1800, height = 900, res = 180)

par(mfrow = c(1, 2))

plot_predictions(
  pred_scored, "goals_scored",
  "Expected goals scored"
)

plot_predictions(
  pred_conceded, "goals_conceded",
  "Expected goals conceded"
)

dev.off()

# 16. Save diagnostic plots

diagnostic_plots <- function(model, label) {

  r <- rstandard(model, type = "deviance")

  plot(fitted(model), r,
       pch = 19, col = "steelblue",
       main = paste(label, "- residuals"),
       xlab = "Fitted expected goals",
       ylab = "Standardised deviance residual")

  abline(h = 0, col = "red", lty = 2)

  plot(fitted(model),
       residuals(model, type = "pearson"),
       pch = 19, col = "steelblue",
       main = paste(label, "- Pearson"),
       xlab = "Fitted expected goals",
       ylab = "Pearson residual")

  abline(h = 0, col = "red", lty = 2)

  plot(cooks.distance(model),
       type = "h",
       main = paste(label, "- Cook's distance"),
       xlab = "Match number",
       ylab = "Cook's distance")

  abline(h = 4 / nobs(model),
         col = "red", lty = 2)

  plot(hatvalues(model), r,
       pch = 19, col = "steelblue",
       main = paste(label, "- leverage"),
       xlab = "Leverage",
       ylab = "Standardised deviance residual")

  abline(h = c(-2, 0, 2), lty = 2)
  abline(v = 2 * length(coef(model)) / nobs(model),
         col = "red", lty = 2)
}

png("outputs/week6_scored_diagnostics_farokh.png",
    width = 1800, height = 1400, res = 180)

par(mfrow = c(2, 2))
diagnostic_plots(scored_final, "Scored")
dev.off()

png("outputs/week6_conceded_diagnostics_farokh.png",
    width = 1800, height = 1400, res = 180)

par(mfrow = c(2, 2))
diagnostic_plots(conceded_final, "Conceded")
dev.off()

# 17. Save simulation-based goodness-of-fit plots

png("outputs/week6_simulation_gof_farokh.png",
    width = 1800, height = 1400, res = 180)

par(mfrow = c(2, 2))

for (result in list(sim_scored, sim_conceded)) {

  label <- if (identical(result, sim_scored)) {
    "Scored"
  } else {
    "Conceded"
  }

  for (statistic in c("Deviance", "Pearson")) {

    hist(result$simulated[statistic, ],
         breaks = 25,
         col = "lightblue",
         border = "white",
         main = paste(label, "-", statistic),
         xlab = "Simulated statistic")

    abline(v = result$observed[statistic],
           col = "red", lwd = 3)
  }
}

dev.off()

# 18. Save quadratic sensitivity plot

png("outputs/week6_quadratic_farokh.png",
    width = 1400, height = 1000, res = 160)

plot_predictions(
  pred_scored, "goals_scored",
  "Linear versus quadratic rank effect"
)

for (venue in levels(matches$home_away)) {

  d <- pred_scored_quad[
    pred_scored_quad$home_away == venue, ]

  lines(d$opponent_rank,
        d$Expected_goals,
        col = ifelse(venue == "Home",
                     "tomato3", "steelblue"),
        lwd = 2, lty = 2)
}

legend("bottomright",
       legend = c("Linear rank", "Quadratic rank"),
       lty = c(1, 2),
       lwd = 2,
       bty = "n")

dev.off()

# 19. Save all numerical results

writeLines(capture.output({

  cat("MTH6134 - WEEK 6\n")
  cat("Author: Farokh\n")
  cat("Poisson Regression\n\n")

  cat("EXPLORATORY ANALYSIS\n")
  print(count_summary)
  print(venue_means)

  cat("\nGOALS SCORED - MODEL SELECTION\n")

  print(AIC(scored_null, scored_venue,
            scored_rank, scored_add,
            scored_int, scored_quad))

  print(anova(scored_null, scored_add,
              test = "Chisq"))

  print(drop1(scored_add, test = "Chisq"))

  print(anova(scored_add, scored_int,
              test = "Chisq"))

  print(anova(scored_add, scored_quad,
              test = "Chisq"))

  print(summary(scored_final))

  cat("\nGOALS CONCEDED - MODEL SELECTION\n")

  print(AIC(conceded_null, conceded_venue,
            conceded_rank, conceded_add,
            conceded_int, conceded_quad))

  print(anova(conceded_null, conceded_add,
              test = "Chisq"))

  print(drop1(conceded_add, test = "Chisq"))

  print(anova(conceded_add, conceded_int,
              test = "Chisq"))

  print(anova(conceded_add, conceded_quad,
              test = "Chisq"))

  print(summary(conceded_final))

  cat("\nLINK FUNCTION COMPARISON\n")
  print(link_comparison)

  cat("\nGOODNESS OF FIT\n")
  print(gof_results)

  cat("\nQUASI-POISSON SENSITIVITY\n")
  print(summary(scored_quasi))
  print(summary(conceded_quasi))

  print(scored_se)
  print(conceded_se)

  cat("\nADJUSTED RATE RATIOS\n")
  cat("Goals scored:\n")
  print(scored_rr)

  cat("Goals conceded:\n")
  print(conceded_rr)

  cat("\nQUASI-POISSON RATE RATIOS\n")
  print(rate_ratios(scored_quasi))
  print(rate_ratios(conceded_quasi))

  cat("\nEXPOSURE OFFSETS\n")
  print(venue_totals)
  print(rate_ratios(offset_scored))
  print(rate_ratios(offset_conceded))

  cat("\nINFLUENTIAL MATCHES\n")
  print(matches[scored_top, ])
  print(matches[conceded_top, ])

  cat("\nSENSITIVITY ANALYSIS\n")
  print(scored_sensitivity_results)
  print(conceded_sensitivity_results)

  cat("\nSIMULATION GOODNESS OF FIT\n")
  cat("Goals scored:\n")
  print(sim_scored$results)

  cat("Goals conceded:\n")
  print(sim_conceded$results)

  cat("\nEXPECTED GOALS SCORED\n")
  print(pred_scored)

  cat("\nEXPECTED GOALS CONCEDED\n")
  print(pred_conceded)

  cat("\nQUADRATIC MODEL PREDICTIONS\n")
  print(pred_scored_quad)

  cat("\nSESSION INFORMATION\n")
  print(sessionInfo())

}), "outputs/week6_results_farokh.txt")

# 20. Confirm saved files

print(list.files("outputs", pattern = "^week6_"))

cat("\nWeek 6 analysis completed successfully.\n")
