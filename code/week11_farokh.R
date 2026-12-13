# MTH6134 Statistical Modelling II
# Group Project - Week 11
# Generalised Linear Mixed Models
# Farokh - 13 December 2026

library(lme4)

# 1. Load and prepare data

players <- read.csv("league_players.csv")

dir.create("outputs", showWarnings = FALSE)

stopifnot(!anyNA(players))

players$team <- factor(players$team)

players$position <- factor(
  players$position,
  levels = c("DEF", "MID", "FWD", "GK")
)

players$age_c <- players$age - 25
players$load_c <- players$training_load - 3

print(dim(players))
print(table(players$team))

# 2. Explore team-level variation

team_summary <- aggregate(
  cbind(injured, minutes_played) ~ team,
  data = players,
  FUN = mean
)

team_summary$Players <- as.numeric(
  table(players$team)[
    as.character(team_summary$team)
  ]
)

print(team_summary)

# Players belonging to the same team may
# have correlated outcomes.

# QUESTION 1: PLAYER INJURY RISK

# 3. Ordinary logistic regression

injury_glm_add <- glm(
  injured ~ age_c + load_c + prev_injuries,
  family = binomial,
  data = players
)

injury_glm <- glm(
  injured ~ age_c * load_c + prev_injuries,
  family = binomial,
  data = players
)

print(summary(injury_glm))

print(anova(
  injury_glm_add,
  injury_glm,
  test = "Chisq"
))

# 4. Binomial random-intercept models

# Following the deer infection practical,
# include a grouping variable as a random effect.
# Only one grouping level is available here: team.

control <- glmerControl(
  optimizer = "bobyqa",
  optCtrl = list(maxfun = 100000)
)

injury_null <- glmer(
  injured ~ 1 + (1 | team),
  family = binomial,
  data = players,
  control = control,
  nAGQ = 9
)

injury_ri_add <- glmer(
  injured ~ age_c + load_c +
    prev_injuries + (1 | team),
  family = binomial,
  data = players,
  control = control,
  nAGQ = 9
)

injury_ri <- glmer(
  injured ~ age_c * load_c +
    prev_injuries + (1 | team),
  family = binomial,
  data = players,
  control = control,
  nAGQ = 9
)

print(summary(injury_null))
print(summary(injury_ri_add))
print(summary(injury_ri))

# 5. Compare models

injury_AIC <- AIC(
  injury_glm_add,
  injury_glm,
  injury_null,
  injury_ri_add,
  injury_ri
)

print(injury_AIC)

print(anova(
  injury_ri_add,
  injury_ri,
  test = "Chisq"
))

# Compare models fitted to the same observations.
# The usual chi-squared LRT for testing a zero
# random-effect variance is non-standard because
# zero lies on the boundary of the parameter space.

# Therefore assess AIC, estimated variance
# and singularity rather than relying on an
# ordinary chi-squared test of random effects.

# 6. Variance components and ICC

injury_variance <- as.numeric(
  VarCorr(injury_ri)$team[1, 1]
)

injury_sd <- sqrt(injury_variance)

# Latent-scale intraclass correlation
# for a binomial logistic mixed model.

injury_ICC <- injury_variance /
  (injury_variance + pi^2 / 3)

injury_singular <- isSingular(
  injury_ri, tol = 1e-4
)

print(c(
  Team_variance = injury_variance,
  Team_SD = injury_sd,
  Latent_ICC = injury_ICC,
  Singular = injury_singular
))

# A singular random-intercept model indicates
# that the estimated team variance is close
# to zero, rather than necessarily a coding error.

# 7. Compare fixed effects

injury_coefficients <- cbind(
  Ordinary_GLM = coef(injury_glm),
  Mixed_model = fixef(injury_ri)[
    names(coef(injury_glm))
  ],
  GLM_SE = sqrt(diag(vcov(injury_glm))),
  Mixed_SE = sqrt(diag(vcov(injury_ri)))[
    names(coef(injury_glm))
  ]
)

print(injury_coefficients)

# 8. Odds ratios and confidence intervals

make_OR <- function(b, V) {

  se <- sqrt(diag(V))[names(b)]

  exp(cbind(
    Odds_ratio = b,
    Lower_95 = b - 1.96 * se,
    Upper_95 = b + 1.96 * se
  ))
}

injury_glm_OR <- make_OR(
  coef(injury_glm),
  vcov(injury_glm)
)

injury_mixed_OR <- make_OR(
  fixef(injury_ri),
  vcov(injury_ri)
)

print(injury_glm_OR)
print(injury_mixed_OR)

# Mixed-model odds ratios are conditional
# on the same team random effect.

# 9. Team-clustered standard errors

# Additional sensitivity analysis:
# allow within-team dependence without
# requiring a non-zero random intercept.

X <- model.matrix(injury_glm)

score_rows <- X *
  residuals(injury_glm, type = "response")

cluster_scores <- rowsum(
  score_rows,
  group = players$team
)

bread <- vcov(injury_glm)

G <- nlevels(players$team)
n <- nrow(players)
p <- ncol(X)

correction <- (G / (G - 1)) *
  ((n - 1) / (n - p))

cluster_vcov <- correction *
  bread %*%
  crossprod(cluster_scores) %*%
  bread

cluster_se <- sqrt(diag(cluster_vcov))

cluster_critical <- qt(
  0.975, df = G - 1
)

cluster_results <- data.frame(
  Estimate = coef(injury_glm),
  Ordinary_SE = sqrt(diag(vcov(injury_glm))),
  Clustered_SE = cluster_se,
  Lower_95 = coef(injury_glm) -
    cluster_critical * cluster_se,
  Upper_95 = coef(injury_glm) +
    cluster_critical * cluster_se,
  p_value = 2 * pt(
    abs(coef(injury_glm) / cluster_se),
    df = G - 1,
    lower.tail = FALSE
  )
)

print(cluster_results)

# With 24 clusters, clustered inference
# should still be interpreted cautiously.

# 10. Age-specific training load odds ratios

ages <- c(20, 25, 30, 35)

L <- matrix(
  0,
  nrow = length(ages),
  ncol = length(coef(injury_glm)),
  dimnames = list(
    NULL, names(coef(injury_glm))
  )
)

L[, "load_c"] <- 1
L[, "age_c:load_c"] <- ages - 25

age_log_OR <- as.vector(
  L %*% coef(injury_glm)
)

age_cluster_se <- sqrt(diag(
  L %*% cluster_vcov %*% t(L)
))

age_specific_OR <- data.frame(
  Age = ages,
  Odds_ratio = exp(age_log_OR),
  Lower_95 = exp(
    age_log_OR -
      cluster_critical * age_cluster_se
  ),
  Upper_95 = exp(
    age_log_OR +
      cluster_critical * age_cluster_se
  )
)

print(age_specific_OR)

# 11. Conditional and population predictions

injury_conditional <- predict(
  injury_ri,
  type = "response",
  re.form = NULL
)

injury_typical_team <- predict(
  injury_ri,
  type = "response",
  re.form = NA
)

# Setting the random effect to zero describes
# a typical team on the logit scale.
# This is not generally identical to averaging
# probabilities over the random-effect distribution.

fixed_eta <- predict(
  injury_ri,
  type = "link",
  re.form = NA
)

if (injury_sd < 1e-8) {

  injury_population <- plogis(fixed_eta)

} else {

  injury_population <- vapply(
    fixed_eta,
    function(eta) {

      integrate(
        function(z) {
          plogis(eta + injury_sd * z) *
            dnorm(z)
        },
        lower = -Inf,
        upper = Inf
      )$value
    },
    numeric(1)
  )
}

prediction_comparison <- data.frame(
  Conditional = injury_conditional,
  Typical_team = injury_typical_team,
  Population_average = injury_population
)

print(head(prediction_comparison))

# 12. Team-level predicted random effects

injury_team_effects <- ranef(
  injury_ri
)$team

injury_team_effects <- data.frame(
  Team = rownames(injury_team_effects),
  Random_intercept =
    injury_team_effects[, 1]
)

injury_team_effects$Odds_multiplier <-
  exp(injury_team_effects$Random_intercept)

print(injury_team_effects)

# QUESTION 3: PLAYING TIME

# 13. Ordinary linear regression

minutes_lm <- lm(
  minutes_played ~ position + load_c,
  data = players
)

print(summary(minutes_lm))

# 14. Linear mixed-effects models

minutes_ri_ml <- lmer(
  minutes_played ~ position + load_c +
    (1 | team),
  data = players,
  REML = FALSE
)

# Random slopes allow the association between
# training load and minutes to vary by team.

minutes_rs_ml <- tryCatch(
  lmer(
    minutes_played ~ position + load_c +
      (1 + load_c | team),
    data = players,
    REML = FALSE
  ),
  error = function(e) {
    message(conditionMessage(e))
    NULL
  }
)

print(summary(minutes_ri_ml))

if (!is.null(minutes_rs_ml)) {
  print(summary(minutes_rs_ml))
}

# 15. Model selection using maximum likelihood

minutes_AIC <- AIC(
  minutes_lm,
  minutes_ri_ml
)

if (!is.null(minutes_rs_ml)) {

  minutes_AIC <- AIC(
    minutes_lm,
    minutes_ri_ml,
    minutes_rs_ml
  )

  print(anova(
    minutes_ri_ml,
    minutes_rs_ml
  ))

  print(isSingular(minutes_rs_ml))
}

print(minutes_AIC)

# Random-effect comparisons require caution
# because variance components may lie on
# the boundary of the parameter space.

# 16. Refit the random-intercept model by REML

# REML is generally preferable for estimating
# Gaussian variance components.

minutes_ri <- update(
  minutes_ri_ml,
  REML = TRUE
)

print(summary(minutes_ri))

# 17. Playing-time variance components

minutes_team_variance <- as.numeric(
  VarCorr(minutes_ri)$team[1, 1]
)

minutes_residual_variance <-
  sigma(minutes_ri)^2

minutes_ICC <- minutes_team_variance /
  (minutes_team_variance +
     minutes_residual_variance)

print(c(
  Between_team_variance =
    minutes_team_variance,
  Within_team_variance =
    minutes_residual_variance,
  ICC = minutes_ICC
))

# ICC estimates the proportion of remaining
# variation attributable to team differences
# after accounting for the fixed effects.

# 18. Compare playing-time coefficients

minutes_coefficients <- cbind(
  Ordinary_LM = coef(minutes_lm),
  Mixed_model = fixef(minutes_ri)[
    names(coef(minutes_lm))
  ],
  LM_SE = sqrt(diag(vcov(minutes_lm))),
  Mixed_SE = sqrt(diag(vcov(minutes_ri)))[
    names(coef(minutes_lm))
  ]
)

print(minutes_coefficients)

print(confint(minutes_lm))

print(confint(
  minutes_ri,
  parm = "beta_",
  method = "Wald"
))

# 19. Team-level partial pooling

minutes_team_effects <- ranef(
  minutes_ri
)$team

minutes_team_effects <- data.frame(
  Team = rownames(minutes_team_effects),
  Random_intercept =
    minutes_team_effects[, 1]
)

# Mean residuals from the ordinary model
# provide unpooled team-level adjustments.

raw_team_effects <- aggregate(
  residuals(minutes_lm),
  by = list(Team = players$team),
  FUN = mean
)

names(raw_team_effects)[2] <-
  "Unpooled_adjustment"

pooling_comparison <- merge(
  raw_team_effects,
  minutes_team_effects,
  by = "Team"
)

print(pooling_comparison)

# 20. Conditional and fixed-effects predictions

minutes_predictions <- data.frame(
  Conditional = predict(
    minutes_ri, re.form = NULL
  ),
  Fixed_effects_only = predict(
    minutes_ri, re.form = NA
  )
)

print(head(minutes_predictions))

# 21. Team-level injury risk plot

png(
  "outputs/week11_team_injury_farokh.png",
  width = 1600, height = 1400, res = 160
)

par(mar = c(5, 11, 4, 2))

d <- team_summary[
  order(team_summary$injured), ]

dotchart(
  d$injured * 100,
  labels = as.character(d$team),
  pch = 19,
  color = "steelblue",
  cex = 0.75,
  main = "Observed injury rates by team",
  xlab = "Players injured (%)"
)

abline(
  v = mean(players$injured) * 100,
  col = "red", lty = 2, lwd = 2
)

dev.off()

# 22. Cluster-adjusted injury odds ratios

png(
  "outputs/week11_clustered_OR_farokh.png",
  width = 1400, height = 1000, res = 160
)

plot(
  age_specific_OR$Age,
  age_specific_OR$Odds_ratio,
  ylim = range(
    age_specific_OR$Lower_95,
    age_specific_OR$Upper_95,
    1
  ),
  pch = 19,
  col = "steelblue",
  log = "y",
  main = "Training load and injury odds",
  xlab = "Age (years)",
  ylab = "Odds ratio per unit of training load"
)

arrows(
  age_specific_OR$Age,
  age_specific_OR$Lower_95,
  age_specific_OR$Age,
  age_specific_OR$Upper_95,
  angle = 90,
  code = 3,
  length = 0.05,
  col = "steelblue",
  lwd = 2
)

abline(h = 1, lty = 2, col = "red")

dev.off()

# 23. Plot partial pooling

png(
  "outputs/week11_partial_pooling_farokh.png",
  width = 1300, height = 1100, res = 160
)

limits <- range(
  pooling_comparison$Unpooled_adjustment,
  pooling_comparison$Random_intercept,
  0
)

plot(
  pooling_comparison$Unpooled_adjustment,
  pooling_comparison$Random_intercept,
  xlim = limits,
  ylim = limits,
  pch = 19,
  col = "steelblue",
  asp = 1,
  main = "Partial pooling of team effects",
  xlab = "Unpooled team adjustment (minutes)",
  ylab = "Mixed-model team adjustment (minutes)"
)

abline(0, 1, col = "red", lty = 2)

abline(h = 0, v = 0, col = "grey70")

dev.off()

# 24. Linear mixed-model diagnostics

png(
  "outputs/week11_mixed_diagnostics_farokh.png",
  width = 1800, height = 1400, res = 180
)

par(mfrow = c(2, 2))

minutes_res <- residuals(
  minutes_ri,
  type = "pearson"
)

plot(
  fitted(minutes_ri),
  minutes_res,
  pch = 16,
  col = adjustcolor("steelblue", 0.5),
  main = "Residuals versus fitted values",
  xlab = "Fitted playing time",
  ylab = "Pearson residual"
)

abline(h = 0, col = "red", lty = 2)

qqnorm(
  minutes_res,
  main = "Normal QQ plot: residuals"
)

qqline(minutes_res, col = "red")

boxplot(
  minutes_res ~ players$position,
  col = "lightblue",
  main = "Residuals by position",
  xlab = "Position",
  ylab = "Pearson residual"
)

abline(h = 0, col = "red", lty = 2)

if (minutes_team_variance > 1e-8) {

  qqnorm(
    minutes_team_effects$Random_intercept,
    main = "Normal QQ plot: team effects"
  )

  qqline(
    minutes_team_effects$Random_intercept,
    col = "red"
  )

} else {

  plot.new()
  title("Team variance close to zero")
}

dev.off()

# 25. Save complete numerical results

writeLines(capture.output({

  cat("MTH6134 - WEEK 11\n")
  cat("Author: Farokh\n")
  cat("Generalised Linear Mixed Models\n\n")

  cat("DATA SUMMARY\n")
  print(dim(players))
  print(table(players$team))
  print(team_summary)

  cat("\nINJURY LOGISTIC REGRESSION\n")
  print(summary(injury_glm))

  cat("\nINJURY MIXED MODELS\n")
  print(summary(injury_null))
  print(summary(injury_ri_add))
  print(summary(injury_ri))

  cat("\nINJURY MODEL SELECTION\n")
  print(injury_AIC)

  print(anova(
    injury_ri_add,
    injury_ri,
    test = "Chisq"
  ))

  cat("\nINJURY VARIANCE COMPONENTS\n")
  print(c(
    Team_variance = injury_variance,
    Team_SD = injury_sd,
    Latent_ICC = injury_ICC
  ))

  cat("Singular model:\n")
  print(injury_singular)

  cat("\nINJURY COEFFICIENT COMPARISON\n")
  print(injury_coefficients)

  cat("\nODDS RATIOS\n")
  print(injury_glm_OR)
  print(injury_mixed_OR)

  cat("\nCLUSTERED STANDARD ERRORS\n")
  print(cluster_results)

  cat("\nAGE-SPECIFIC ODDS RATIOS\n")
  print(age_specific_OR)

  cat("\nINJURY PREDICTIONS\n")
  print(head(prediction_comparison))
  print(injury_team_effects)

  cat("\nPLAYING TIME LINEAR MODEL\n")
  print(summary(minutes_lm))

  cat("\nPLAYING TIME MODEL SELECTION\n")
  print(minutes_AIC)

  cat("\nRANDOM-INTERCEPT MODEL\n")
  print(summary(minutes_ri))

  if (!is.null(minutes_rs_ml)) {

    cat("\nRANDOM-SLOPE MODEL\n")
    print(summary(minutes_rs_ml))

    cat("\nRandom-slope singularity:\n")
    print(isSingular(minutes_rs_ml))

    print(anova(
      minutes_ri_ml,
      minutes_rs_ml
    ))
  }

  cat("\nPLAYING TIME VARIANCE COMPONENTS\n")
  print(c(
    Between_team_variance =
      minutes_team_variance,
    Within_team_variance =
      minutes_residual_variance,
    ICC = minutes_ICC
  ))

  cat("\nPLAYING TIME COEFFICIENTS\n")
  print(minutes_coefficients)

  cat("\nPARTIAL POOLING\n")
  print(pooling_comparison)

  cat("\nLIMITATIONS\n")
  cat("Only 24 team clusters are available.\n")
  cat("Zero variance does not prove independence.\n")
  cat("Random-effect variance tests are non-standard.\n")
  cat("Random effects require distributional assumptions.\n")
  cat("Clustered standard errors are approximate.\n")
  cat("Associations should not be interpreted causally.\n")

  cat("\nSESSION INFORMATION\n")
  print(sessionInfo())

}), "outputs/week11_results_farokh.txt")

# 26. Confirm output files

print(list.files(
  "outputs", pattern = "^week11_"
))

cat("\nWeek 11 analysis completed successfully.\n")
