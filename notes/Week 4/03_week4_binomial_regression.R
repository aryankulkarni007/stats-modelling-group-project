###############################################################################
# MTH6134 Statistical Modelling II - Group project
# Week 4 PC session: Binomial regression (lectured in Week 3)
#
# Data Brief task for this week:
#   "Consider a binary outcome in the data and fit a model for it."
#
# Response: injured (1 = injured during the season, 0 = not), 620 players.
# Follows the Week 3 notes, the LRT notes, the Bernoulli exponential-family
# notes, the Week 3 lecture R code (senility / budworms / infant
# respiratory disease) and the Week 4 practical (vitamin C / turbines).
#
# Sections
#   0. Setup and data
#   1. The binary response: rates, confidence intervals, empirical logits
#   2. One covariate first (as in the senility example): Wald test and OR
#   3. Grouped vs ungrouped binomial data (as in the budworms example)
#   4. Model selection with the LRT (drop in deviance)
#   5. The age x training-load interaction
#   6. Wald vs LRT (Faraway's warning)
#   7. Odds ratios with profile-likelihood and asymptotic CIs
#   8. Logit vs probit vs complementary log-log links (turbines practical)
#   9. Predicted probabilities with confidence intervals
#  10. Figures (three PNGs in outputs/)
#  11. Key results in one place
###############################################################################


# ============================================================================
# 0. Setup and data
# ============================================================================

library(MASS)    # confint() profile intervals for glm in older R versions

players_file <- "league_players.csv"
out_dir <- "outputs"
if (!dir.exists(out_dir)) dir.create(out_dir)
graphics.off()
if (!file.exists(players_file)) {
  stop("Cannot find ", players_file, " - check the working directory (getwd())")
}

# Same helpers and colours as the earlier scripts.
# (For JPEG instead, swap png() for jpeg(..., quality = 95) and use .jpg names.)
save_png <- function(name, width = 1000, height = 700) {
  png(file.path(out_dir, name), width = width, height = height, res = 120)
}
pos_cols  <- c(GK = "#1b9e77", DEF = "#d95f02", MID = "#7570b3", FWD = "#e7298a")
load_cols <- c("#2166ac", "#67a9cf", "#969696", "#ef8a62", "#b2182b")   # load 1 -> 5

players <- read.csv(players_file, header = TRUE)
players$team     <- factor(players$team)
players$position <- factor(players$position, levels = c("GK", "DEF", "MID", "FWD"))

# Centred versions: with an interaction, the main effects are then effects
# at a typical player (age 25, training load 3) instead of at age 0 / load 0
players$age_c  <- players$age - 25
players$load_c <- players$training_load - 3

# Wilson 95% CI for a proportion (stays inside [0, 1], unlike p +/- 1.96 se)
wilson_ci <- function(x, n, conf = 0.95) {
  z <- qnorm(1 - (1 - conf) / 2)
  p <- x / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half   <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  cbind(p = p, lwr = centre - half, upr = centre + half)
}

# Injury rate table for any grouping variable
rate_table <- function(group) {
  x <- tapply(players$injured, group, sum)
  n <- tapply(players$injured, group, length)
  data.frame(n = as.vector(n), injured = as.vector(x),
             round(wilson_ci(x, n), 3), row.names = names(n))
}

# Empirical logit, with 0.5 added so groups with 0 or n injuries still work
emp_logit <- function(x, n) log((x + 0.5) / (n - x + 0.5))


# ============================================================================
# 1. The binary response
# ============================================================================
# Y_i ~ Bernoulli(pi_i). In exponential-family form (Bernoulli notes):
#   f(y) = exp{ y*theta - log(1 + e^theta) },  theta = log(pi / (1 - pi))
#   kappa(theta) = log(1 + e^theta), kappa'(theta) = pi, phi = 1,
#   V(pi) = pi(1 - pi), canonical link = logit.
# Log-likelihood:  l(beta) = sum_i [ y_i * x_i'beta - log(1 + exp(x_i'beta)) ]

table(players$injured)
p_hat <- mean(players$injured)
round(c(p_hat = p_hat, odds = p_hat / (1 - p_hat), log_odds = qlogis(p_hat)), 3)

# Injury rates by each candidate explanatory variable
rate_table(players$position)
rate_table(players$training_load)
rate_table(players$prev_injuries)
rate_table(cut(players$age, c(16, 21, 24, 27, 30, 36)))
rate_table(cut(players$bmi, quantile(players$bmi, 0:4 / 4), include.lowest = TRUE))
rate_table(cut(players$minutes_played, quantile(players$minutes_played, 0:4 / 4),
               include.lowest = TRUE))

# Two-way: age band x training-load band (a first hint of an interaction)
players$age_band  <- cut(players$age, c(16, 23, 27, 36),
                         labels = c("17-23", "24-27", "28-36"))
players$load_band <- cut(players$training_load, c(0, 2, 3, 5),
                         labels = c("Load 1-2", "Load 3", "Load 4-5"))
round(with(players, tapply(injured, list(age_band, load_band), mean)), 3)
with(players, table(age_band, load_band))


# ============================================================================
# 2. One covariate first (as in the senility example)
# ============================================================================
# eta_i = log(pi_i / (1 - pi_i)) = beta0 + beta1 * age_i
fit_age <- glm(injured ~ age, family = binomial(link = "logit"), data = players)
summary(fit_age)

# Wald test by hand: beta-hat / sqrt[(X'WX)^{-1}]_ii  ~  N(0, 1) under H0
b1  <- coef(fit_age)["age"]
se1 <- sqrt(vcov(fit_age)["age", "age"])
z1  <- b1 / se1
c(beta = unname(b1), se = se1, z = unname(z1), p = 2 * pnorm(-abs(unname(z1))))

# Odds ratio: O(x + a) / O(x) = exp(beta1 * a)
exp(b1)        # per year of age
exp(5 * b1)    # per 5 years of age

# The same test as an LRT (null deviance - residual deviance ~ chi^2_1)
Lambda_age <- fit_age$null.deviance - fit_age$deviance
c(Lambda = Lambda_age, p = pchisq(Lambda_age, df = 1, lower.tail = FALSE))


# ============================================================================
# 3. Grouped vs ungrouped binomial data (as in the budworms example)
# ============================================================================
# Dobson and Barnett: estimation is the same whether data are 0/1 per
# individual or grouped by COVARIATE PATTERN, but goodness-of-fit results
# are not. Demonstrate with training_load and prev_injuries, which only
# take a few values (5 x 5 = 25 possible patterns).

grouped <- aggregate(injured ~ training_load + prev_injuries, data = players, FUN = sum)
grouped$n <- aggregate(injured ~ training_load + prev_injuries, data = players,
                       FUN = length)$injured          # same row order as above
grouped$not_injured <- grouped$n - grouped$injured
nrow(grouped)   # number of covariate patterns that actually occur
head(grouped)

fit_ungrouped <- glm(injured ~ training_load + prev_injuries,
                     family = binomial, data = players)
fit_grouped   <- glm(cbind(injured, not_injured) ~ training_load + prev_injuries,
                     family = binomial, data = grouped)

# Same estimates and standard errors ...
round(rbind(ungrouped = coef(fit_ungrouped), grouped = coef(fit_grouped)), 5)
round(rbind(ungrouped = sqrt(diag(vcov(fit_ungrouped))),
            grouped   = sqrt(diag(vcov(fit_grouped)))), 5)

# ... but different deviances, because the saturated model is different
# (one parameter per PLAYER vs one parameter per PATTERN)
c(ungrouped_dev = deviance(fit_ungrouped), df = df.residual(fit_ungrouped))
c(grouped_dev   = deviance(fit_grouped),   df = df.residual(fit_grouped))

# Only the grouped deviance can be used as a goodness-of-fit test:
# D ~ chi^2_{n - p} when the group sizes are reasonably large
pchisq(deviance(fit_grouped), df.residual(fit_grouped), lower.tail = FALSE)
# Caveat: check how many cells have small expected counts
sum(fitted(fit_grouped) * grouped$n < 5)
sum((1 - fitted(fit_grouped)) * grouped$n < 5)

# The saturated model for the grouped data (one parameter per pattern)
# has deviance 0, as in the vitamin C practical, Q3
fit_saturated <- glm(cbind(injured, not_injured) ~ factor(training_load):factor(prev_injuries),
                     family = binomial, data = grouped)
round(deviance(fit_saturated), 8)

# "How big is the shift?" (budworms): in the additive model, one extra
# previous injury moves the log-odds as much as alpha extra load points
alpha <- coef(fit_grouped)["prev_injuries"] / coef(fit_grouped)["training_load"]
alpha


# ============================================================================
# 4. Model selection with the LRT (drop in deviance)
# ============================================================================
# For model P nested in Q:  Lambda = D(P) - D(Q) ~ chi^2_{q - p} under H0
# H0: the reduced model P is adequate.

fit_null <- glm(injured ~ 1, family = binomial, data = players)
fit_base <- glm(injured ~ age + training_load + prev_injuries,
                family = binomial, data = players)
summary(fit_base)

# Null vs base model, by hand (as in the budworms LRT slide)
Lambda <- fit_base$null.deviance - fit_base$deviance
c(Lambda = Lambda, df = 3, p = pchisq(Lambda, 3, lower.tail = FALSE))
anova(fit_null, fit_base, test = "Chisq")     # same thing

# drop1: LRT for removing each term from the base model
drop1(fit_base, test = "Chisq")

# add1: does anything else help? (scope lists candidate extra terms)
add1(fit_base, scope = ~ . + bmi + minutes_played + position + team +
       age:training_load + age:prev_injuries + training_load:prev_injuries,
     test = "Chisq")

# Is a straight line on the logit scale good enough for ordinal / count
# covariates? Compare numeric vs factor versions (nested models)
fit_load_factor <- update(fit_base, . ~ . - training_load + factor(training_load))
fit_prev_factor <- update(fit_base, . ~ . - prev_injuries + factor(prev_injuries))
anova(fit_base, fit_load_factor, test = "Chisq")
anova(fit_base, fit_prev_factor, test = "Chisq")
# Non-significant results: the linear-in-logit form is adequate.

# Position: the raw rates suggest goalkeepers are injured more, but once
# age, load and history are in the model the evidence is weak
anova(fit_base, update(fit_base, . ~ . + position), test = "Chisq")

# Team (24 clubs): no evidence of club-to-club differences here.
# Revisit with a random effect in week 11.
anova(fit_base, update(fit_base, . ~ . + team), test = "Chisq")


# ============================================================================
# 5. The age x training-load interaction
# ============================================================================
# add1() above flags age:training_load. Fit it with CENTRED variables so the
# main effects are interpretable:
#   age_c  coefficient = age effect for a player on training load 3
#   load_c coefficient = load effect for a 25-year-old
fit_int <- glm(injured ~ age_c * load_c + prev_injuries,
               family = binomial, data = players)
summary(fit_int)
anova(fit_base, fit_int, test = "Chisq")   # LRT for the interaction (1 df)

# Centring changes the meaning of the main effects, not the fit
fit_int_raw <- glm(injured ~ age * training_load + prev_injuries,
                   family = binomial, data = players)
c(centred = deviance(fit_int), raw = deviance(fit_int_raw))

# Age effect at each training load: beta_age + beta_int * (load - 3).
# A linear combination L'beta has variance L' Var(beta) L.
age_effect_by_load <- t(sapply(1:5, function(load) {
  L <- setNames(rep(0, length(coef(fit_int))), names(coef(fit_int)))
  L["age_c"] <- 5                       # per 5 years of age
  L["age_c:load_c"] <- 5 * (load - 3)
  est <- sum(L * coef(fit_int))
  se  <- sqrt(drop(t(L) %*% vcov(fit_int) %*% L))
  c(load = load, OR_per_5_years = exp(est),
    lwr = exp(est - 1.96 * se), upr = exp(est + 1.96 * se))
}))
round(age_effect_by_load, 3)
# Interpretation: on low training loads, older players are NOT at higher
# risk; on high loads, each extra 5 years multiplies the odds of injury
# several-fold. Training load matters mainly for older players.
# CAUTION: how much data sits behind each end of the curves?
with(players, table(training_load, age_group = cut(age, c(16, 23, 27, 30, 36))))
# Only a handful of players over 30 are on load 1 or load 5, so the extreme
# ends of the fitted curves are close to extrapolation. Check the influence
# of these players in week 5 before reporting the interaction.

# Same idea the other way: load effect at different ages
load_effect_by_age <- t(sapply(c(20, 25, 30, 35), function(a) {
  L <- setNames(rep(0, length(coef(fit_int))), names(coef(fit_int)))
  L["load_c"] <- 1
  L["age_c:load_c"] <- a - 25
  est <- sum(L * coef(fit_int))
  se  <- sqrt(drop(t(L) %*% vcov(fit_int) %*% L))
  c(age = a, OR_per_load_point = exp(est),
    lwr = exp(est - 1.96 * se), upr = exp(est + 1.96 * se))
}))
round(load_effect_by_age, 3)

# Check the interaction model does not need anything else
add1(fit_int, scope = ~ . + bmi + minutes_played + position +
       prev_injuries:load_c + prev_injuries:age_c, test = "Chisq")

fit_final <- fit_int


# ============================================================================
# 6. Wald vs LRT (Faraway's warning)
# ============================================================================
# The two tests are not identical in a GLM (unlike t and F in the normal
# model). Compare them for each term in the final model.
wald_p <- summary(fit_final)$coefficients[-1, "Pr(>|z|)"]
lrt    <- drop1(fit_final, test = "Chisq")
# drop1 respects marginality: it only tests terms that can be dropped
# alone (the interaction and prev_injuries here)
lrt
cmp_terms <- intersect(names(wald_p), rownames(lrt))
data.frame(term   = cmp_terms,
           wald_z2 = round(summary(fit_final)$coefficients[cmp_terms, "z value"]^2, 3),
           LRT     = round(lrt[cmp_terms, "LRT"], 3),
           p_wald  = signif(wald_p[cmp_terms], 3),
           p_LRT   = signif(lrt[cmp_terms, "Pr(>Chi)"], 3))
# With n = 620 and no sparse cells the two agree closely; with small or
# sparse data, trust the LRT.


# ============================================================================
# 7. Odds ratios with confidence intervals
# ============================================================================
# Profile-likelihood CIs (confint) are preferred; asymptotic Wald CIs
# (confint.default) use beta-hat +/- 1.96 se. Exponentiate for odds ratios.
or_table <- cbind(OR = exp(coef(fit_final)),
                  exp(confint(fit_final)),               # profile likelihood
                  exp(confint.default(fit_final)))       # asymptotic
colnames(or_table) <- c("OR", "profile 2.5%", "profile 97.5%",
                        "Wald 2.5%", "Wald 97.5%")
round(or_table, 3)

# Asymptotic CI by hand for prev_injuries (as in the lecture code)
b_prev <- coef(fit_final)["prev_injuries"]
exp(b_prev + c(-1, 1) * qnorm(0.975) * sqrt(vcov(fit_final)["prev_injuries", "prev_injuries"]))
# Each extra previous injury multiplies the odds of injury this season by
# about exp(b_prev), whatever the player's age and load.


# ============================================================================
# 8. Logit vs probit vs complementary log-log (turbines practical)
# ============================================================================
f_final <- formula(fit_final)
fit_logit   <- glm(f_final, family = binomial(link = "logit"),   data = players)
fit_probit  <- glm(f_final, family = binomial(link = "probit"),  data = players)
fit_cloglog <- glm(f_final, family = binomial(link = "cloglog"), data = players)

link_table <- rbind(Logit  = c(coef(fit_logit),   deviance = deviance(fit_logit),   AIC = AIC(fit_logit)),
                    Probit = c(coef(fit_probit),  deviance = deviance(fit_probit),  AIC = AIC(fit_probit)),
                    Cloglog = c(coef(fit_cloglog), deviance = deviance(fit_cloglog), AIC = AIC(fit_cloglog)))
round(link_table, 4)
# Logit coefficients are roughly 1.6-1.8 x the probit ones (different
# scales), but the fitted probabilities are almost identical:
round(cor(cbind(logit = fitted(fit_logit), probit = fitted(fit_probit),
                cloglog = fitted(fit_cloglog))), 4)
# The deviances are similar, so keep the logit link for its odds-ratio
# interpretation.


# ============================================================================
# 9. Predicted probabilities with confidence intervals
# ============================================================================
# Build the CI on the LINK scale, then transform with plogis():
# this keeps the interval inside (0, 1).
profiles <- data.frame(
  label         = c("Age 20, load 5, no previous", "Age 33, load 5, no previous",
                    "Age 33, load 1, no previous", "Age 33, load 5, 3 previous"),
  age           = c(20, 33, 33, 33),
  training_load = c(5, 5, 1, 5),
  prev_injuries = c(0, 0, 0, 3))
profiles$age_c  <- profiles$age - 25
profiles$load_c <- profiles$training_load - 3

pr <- predict(fit_final, newdata = profiles, type = "link", se.fit = TRUE)
profiles$p   <- plogis(pr$fit)
profiles$lwr <- plogis(pr$fit - 1.96 * pr$se.fit)
profiles$upr <- plogis(pr$fit + 1.96 * pr$se.fit)
profiles[, c("label", "p", "lwr", "upr")]


# ============================================================================
# 10. Figures
# ============================================================================

# ---- FIGURE 1: injury rate by each explanatory variable (with 95% CIs) -----
plot_rates <- function(group, main, xlab, cols = "grey70") {
  tab <- rate_table(group)
  k <- seq_len(nrow(tab))
  plot(k, tab$p, ylim = c(0, max(0.6, max(tab$upr) + 0.08)), xlim = c(0.5, max(k) + 0.5),
       pch = 19, cex = 1.4, col = cols, xaxt = "n",
       xlab = xlab, ylab = "Proportion injured", main = main)
  axis(1, at = k, labels = rownames(tab), cex.axis = 0.85)
  arrows(k, tab$lwr, k, tab$upr, angle = 90, code = 3, length = 0.04, col = "grey30")
  abline(h = p_hat, lty = 2, col = "red")
  text(k, tab$upr, paste0("n=", tab$n), pos = 3, cex = 0.7, col = "grey30")
}
save_png("w4_dist_injury_rates.png", width = 1500, height = 950)
par(mfrow = c(2, 3), mar = c(4.5, 4.5, 3, 1), oma = c(1.5, 0, 0, 0))
plot_rates(players$position, "By position", "Position", cols = pos_cols)
plot_rates(players$training_load, "By training load", "Training load", cols = load_cols)
plot_rates(players$prev_injuries, "By previous injuries", "Injuries in prior 3 seasons")
plot_rates(cut(players$age, c(16, 21, 24, 27, 30, 36)), "By age band", "Age")
plot_rates(cut(players$bmi, quantile(players$bmi, 0:4 / 4), include.lowest = TRUE),
           "By BMI quartile", "BMI")
plot_rates(cut(players$minutes_played, quantile(players$minutes_played, 0:4 / 4),
               include.lowest = TRUE, dig.lab = 4),
           "By minutes-played quartile", "Minutes")
mtext("Dashed red line: overall injury rate. Bars: Wilson 95% CIs.",
      side = 1, line = 0.3, outer = TRUE, cex = 0.8)
dev.off()

# ---- FIGURE 2: empirical logits (is the logit scale linear? additive?) -----
save_png("w4_empirical_logits.png", width = 1400, height = 600)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))

# (a) prev_injuries: a straight line on the logit scale = one OR per injury
tab <- rate_table(players$prev_injuries)
k <- as.numeric(rownames(tab))
el <- emp_logit(tab$injured, tab$n)
plot(k, el, pch = 19, cex = sqrt(tab$n) / 5, ylim = range(el) + c(-0.6, 0.6),
     xlab = "Previous injuries", ylab = "Empirical logit  log(odds of injury)",
     main = "Previous injuries: linear on the logit scale?")
# Fitted: the model's average predicted probability in each group, on the
# logit scale (a like-for-like comparison with the observed group rates)
fit_by_prev <- qlogis(tapply(fitted(fit_final), players$prev_injuries, mean))
lines(k, fit_by_prev, type = "b", pch = 4, lwd = 2, col = "red")
legend("topleft", bty = "n", pch = c(19, 4), lty = c(0, 1), lwd = 2,
       col = c("black", "red"), cex = 0.85,
       legend = c("Observed (size = n)", "Fitted (averaged over players in group)"))

# (b) age band x load band: non-parallel lines = interaction (as in rats)
el_tab <- with(players, tapply(injured, list(load_band, age_band),
                               function(y) emp_logit(sum(y), length(y))))
band_cols <- load_cols[c(1, 3, 5)]
matplot(1:3, t(el_tab), type = "b", pch = 19, lty = 1, lwd = 2, col = band_cols,
        xaxt = "n", xlab = "Age band", ylab = "Empirical logit",
        main = "Age x training load: non-parallel lines")
axis(1, at = 1:3, labels = colnames(el_tab))
legend("topleft", bty = "n", lwd = 2, pch = 19, col = band_cols,
       legend = rownames(el_tab), cex = 0.85)
dev.off()

# ---- FIGURE 3: the fitted model ---------------------------------------------
save_png("w4_fitted_model.png", width = 1600, height = 600)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))

# (a) Fitted probability vs age, one curve per training load
age_grid <- seq(17, 36, by = 0.25)
plot(NULL, xlim = range(age_grid), ylim = c(0, 1), xlab = "Age (years)",
     ylab = "P(injured)", main = "Fitted P(injury): curves cross by load\n(no previous injuries)")
for (load in 1:5) {
  nd <- data.frame(age_c = age_grid - 25, load_c = load - 3, prev_injuries = 0)
  lines(age_grid, predict(fit_final, nd, type = "response"), lwd = 3, col = load_cols[load])
}
legend("topleft", bty = "n", lwd = 3, col = load_cols, legend = paste("Load", 1:5), cex = 0.85)

# (b) Forest plot: age OR per 5 years at each load, plus prev_injuries OR
forest <- rbind(age_effect_by_load[, c("OR_per_5_years", "lwr", "upr")],
                or_table["prev_injuries", c("OR", "profile 2.5%", "profile 97.5%")])
rownames(forest) <- c(paste0("Age +5y, load ", 1:5), "+1 previous injury")
yy <- rev(seq_len(nrow(forest)))
plot(forest[, 1], yy, log = "x", pch = 15, cex = 1.4,
     xlim = range(forest), yaxt = "n", ylab = "",
     xlab = "Odds ratio (log scale, 95% CI)", main = "Odds ratios from the final model",
     col = c(load_cols, "black"))
segments(forest[, 2], yy, forest[, 3], yy, lwd = 2, col = c(load_cols, "black"))
axis(2, at = yy, labels = rownames(forest), las = 1, cex.axis = 0.8)
abline(v = 1, lty = 2)

# (c) Three links: almost the same fitted curves
plot(NULL, xlim = range(age_grid), ylim = c(0, 1), xlab = "Age (years)",
     ylab = "P(injured)", main = "Logit vs probit vs cloglog\n(load 5, one previous injury)")
nd <- data.frame(age_c = age_grid - 25, load_c = 2, prev_injuries = 1)
lines(age_grid, predict(fit_logit, nd, type = "response"),   lwd = 3, lty = 1)
lines(age_grid, predict(fit_probit, nd, type = "response"),  lwd = 2, lty = 2, col = "#d95f02")
lines(age_grid, predict(fit_cloglog, nd, type = "response"), lwd = 2, lty = 4, col = "#7570b3")
legend("topleft", bty = "n", lwd = c(3, 2, 2), lty = c(1, 2, 4),
       col = c("black", "#d95f02", "#7570b3"), cex = 0.85,
       legend = sprintf("%s (deviance %.1f)", c("Logit", "Probit", "Cloglog"),
                        c(deviance(fit_logit), deviance(fit_probit), deviance(fit_cloglog))))
dev.off()


# ============================================================================
# 11. Key results in one place (copy into the decisions log)
# ============================================================================
lrt_int <- anova(fit_base, fit_final, test = "Chisq")
cat("\n================ WEEK 4 KEY RESULTS ================\n")
cat("Overall injury rate:", round(p_hat, 3), "(", sum(players$injured), "of", nrow(players), ")\n")
cat("Base model: injured ~ age + training_load + prev_injuries\n")
cat("  LRT vs null: Lambda =", round(Lambda, 2), "on 3 df, p =", signif(pchisq(Lambda, 3, lower.tail = FALSE), 3), "\n")
cat("Final model:", deparse(formula(fit_final)), "\n")
cat("  Interaction LRT: Lambda =", round(lrt_int$Deviance[2], 2),
    "on 1 df, p =", signif(lrt_int$"Pr(>Chi)"[2], 3), "\n")
cat("  OR per previous injury:", round(or_table["prev_injuries", "OR"], 2),
    "(", round(or_table["prev_injuries", "profile 2.5%"], 2), "-",
    round(or_table["prev_injuries", "profile 97.5%"], 2), ")\n")
cat("  OR per 5 years of age at load 1 / 3 / 5:",
    round(age_effect_by_load[c(1, 3, 5), "OR_per_5_years"], 2), "\n")
cat("Grouped-data GOF: D =", round(deviance(fit_grouped), 2), "on",
    df.residual(fit_grouped), "df, p =",
    signif(pchisq(deviance(fit_grouped), df.residual(fit_grouped), lower.tail = FALSE), 3), "\n")
cat("Deviance logit / probit / cloglog:",
    round(c(deviance(fit_logit), deviance(fit_probit), deviance(fit_cloglog)), 2), "\n")
cat("Not needed (LRT): bmi, minutes_played, position, team\n")
cat("Caution: few players over 30 on load 1 or 5 - check influence in week 5\n")
cat("Figures saved in:", normalizePath(out_dir), "\n")
cat("====================================================\n")

sessionInfo()
