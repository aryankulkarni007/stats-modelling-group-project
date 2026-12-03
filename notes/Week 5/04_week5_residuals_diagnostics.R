###############################################################################
# MTH6134 Statistical Modelling II - Group project
# Week 5 PC session: Residuals and diagnostics (lectured in Week 4)
#
# Data Brief task for this week:
#   "Return to a model you have fitted and check it. What do the residuals
#    and diagnostics tell you?"
#
# Models checked:
#   A. Injury model from week 4 (binary, n = 620):
#        injured ~ age_c * load_c + prev_injuries
#   B. Ashford goals model (Poisson counts, n = 46):
#        goals_scored ~ home_away + opponent_rank
#
# Follows the Week 4 notes (goodness of fit, deviance / standardised /
# Pearson residuals, leverage, Cook's distance, interactions, hierarchy),
# the Week 4 lecture R code (budworms, eagles) and the Week 5 practical
# (turtles: curvature via polynomial terms; lungcap: binned residuals).
#
# Sections
#   0. Setup and data
#   A1. Refit the week 4 models
#   A2. Goodness of fit: why the deviance is useless for binary data
#   A3. Residuals: deviance, standardised, Pearson - and why they form two bands
#   A4. Binned residuals (practical, lungcap)
#   A5. Calibration: Hosmer-Lemeshow, and how fragile it is
#   A6. Curvature checks (practical, turtles): quadratic terms
#   A7. Sequential analysis of deviance: order matters (eagles)
#   A8. Leverage and Cook's distance
#   A9. Is the age x load interaction robust? Refits without influential players
#   B.  Poisson goals model: GOF, residuals, influence of the 8-0 match
#   C.  Figures (three PNGs in outputs/)
#   D.  Key results in one place
###############################################################################


# ============================================================================
# 0. Setup and data
# ============================================================================

players_file <- "league_players.csv"
matches_file <- "ashford_matches.csv"
out_dir <- "outputs"
if (!dir.exists(out_dir)) dir.create(out_dir)
graphics.off()
for (f in c(players_file, matches_file)) {
  if (!file.exists(f)) stop("Cannot find ", f, " - check the working directory (getwd())")
}

# (For JPEG instead, swap png() for jpeg(..., quality = 95) and use .jpg names.)
save_png <- function(name, width = 1000, height = 700) {
  png(file.path(out_dir, name), width = width, height = height, res = 120)
}
load_cols <- c("#2166ac", "#67a9cf", "#969696", "#ef8a62", "#b2182b")

players <- read.csv(players_file, header = TRUE)
matches <- read.csv(matches_file, header = TRUE)
players$position  <- factor(players$position, levels = c("GK", "DEF", "MID", "FWD"))
players$age_c     <- players$age - 25          # centred, as in week 4
players$load_c    <- players$training_load - 3
matches$home_away <- factor(matches$home_away, levels = c("Away", "Home"))

n <- nrow(players)


# ============================================================================
# A1. Refit the week 4 models
# ============================================================================
fit_base  <- glm(injured ~ age_c + load_c + prev_injuries,
                 family = binomial, data = players)
fit_final <- glm(injured ~ age_c * load_c + prev_injuries,
                 family = binomial, data = players)
summary(fit_final)
anova(fit_base, fit_final, test = "Chisq")
p_final <- length(coef(fit_final))


# ============================================================================
# A2. Goodness of fit
# ============================================================================
# The residual deviance D compares the model with the saturated model and
# is approximately chi^2_{n-p} when the binomial counts are large.
# For UNGROUPED binary data every "group" has one trial, so this
# approximation is useless (Davison; Agresti). Shown here only as a warning:
c(D = deviance(fit_final), df = df.residual(fit_final),
  naive_p = pchisq(deviance(fit_final), df.residual(fit_final), lower.tail = FALSE))
# Do NOT report this p-value. With 0/1 data the deviance depends only on the
# fitted values, not on how well they match the data. Use the grouped-data
# deviance (week 4, section 3), binned residuals and calibration instead.

# How many distinct covariate patterns are there? Mostly singletons, so
# grouping by exact pattern does not rescue the deviance test either.
patterns <- table(interaction(players$age, players$training_load,
                              players$prev_injuries, drop = TRUE))
c(patterns = length(patterns), singletons = sum(patterns == 1),
  median_size = median(patterns))


# ============================================================================
# A3. Residuals
# ============================================================================
# Deviance residual:      r_i = sign(y_i - mu_i) sqrt(d_i),  sum r_i^2 = D
# Standardised deviance:  r'_i = r_i / sqrt(1 - h_i)          (rstandard)
# Pearson residual:       (y_i - mu_i) / sqrt(V(mu_i)),  V = mu(1 - mu)
mu       <- fitted(fit_final)
r_dev    <- residuals(fit_final, type = "deviance")
r_std    <- rstandard(fit_final)
r_pear   <- residuals(fit_final, type = "pearson")

# Checks against the definitions
all.equal(sum(r_dev^2), deviance(fit_final))
all.equal(unname(r_pear), unname((players$injured - mu) / sqrt(mu * (1 - mu))))

summary(r_std)
sum(abs(r_std) > 2)     # with n = 620 we expect ~5% beyond 2 by chance alone
sum(abs(r_std) > 3)
# For 0/1 data a large residual is just "injured despite a low predicted
# risk"; it is not an outlier in the linear-model sense.


# ============================================================================
# A4. Binned residuals (Week 5 practical, lungcap)
# ============================================================================
# Raw residuals of binary data form two bands (one for y = 0, one for y = 1)
# and are hard to read. Instead: sort by a variable, cut into bins, and plot
# the AVERAGE residual (y - mu) per bin with +/- 2 SE bounds,
# SE = sqrt(mean(mu(1 - mu)) / n_bin). About 95% of bins should fall inside.
# Written by hand so no extra package is needed (same idea as arm::binnedplot).
binned_resid <- function(x, y, mu, nbins = 20) {
  ord  <- order(x)
  bins <- split(ord, cut(seq_along(ord), nbins, labels = FALSE))
  t(sapply(bins, function(b) {
    c(x_mean = mean(x[b]), resid_mean = mean(y[b] - mu[b]),
      se2 = 2 * sqrt(mean(mu[b] * (1 - mu[b])) / length(b)), n = length(b))
  }))
}

bin_fit  <- binned_resid(mu, players$injured, mu)
bin_age  <- binned_resid(players$age, players$injured, mu, nbins = 15)
sum(abs(bin_fit[, "resid_mean"]) > bin_fit[, "se2"])   # bins outside +/- 2 SE
sum(abs(bin_age[, "resid_mean"]) > bin_age[, "se2"])

# Residuals of the BASE model (no interaction) by age band x load band:
# a systematic pattern here is what the interaction term fixes
players$age_band  <- cut(players$age, c(16, 23, 27, 36), labels = c("17-23", "24-27", "28-36"))
players$load_band <- cut(players$training_load, c(0, 2, 3, 5), labels = c("Load 1-2", "Load 3", "Load 4-5"))
resid_base_cells  <- with(players, tapply(injured - fitted(fit_base),  list(load_band, age_band), mean))
resid_final_cells <- with(players, tapply(injured - fitted(fit_final), list(load_band, age_band), mean))
round(resid_base_cells, 3)    # base model: young/high-load over-predicted, old/high-load under-predicted
round(resid_final_cells, 3)   # final model: closer to zero
c(base = sum(resid_base_cells^2), final = sum(resid_final_cells^2))


# ============================================================================
# A5. Calibration: Hosmer-Lemeshow, and how fragile it is
# ============================================================================
# Group players by fitted probability, compare observed and expected
# injuries per group: HL = sum (O - E)^2 / [E (1 - E/n_g)] ~ chi^2_{g-2}
hosmer_lemeshow <- function(y, mu, g = 10) {
  grp <- cut(rank(mu, ties.method = "first"), g, labels = FALSE)
  O <- tapply(y, grp, sum); E <- tapply(mu, grp, sum); ng <- tapply(y, grp, length)
  HL <- sum((O - E)^2 / (E * (1 - E / ng)))
  list(table = data.frame(n = as.vector(ng), observed = as.vector(O),
                          expected = round(as.vector(E), 1)),
       HL = HL, df = g - 2, p = pchisq(HL, g - 2, lower.tail = FALSE))
}
hl10 <- hosmer_lemeshow(players$injured, mu, g = 10)
hl10$table
c(HL = hl10$HL, df = hl10$df, p = hl10$p)

# The HL p-value depends heavily on the arbitrary number of groups:
hl_sensitivity <- t(sapply(c(6, 8, 10, 12, 15), function(g) {
  h <- hosmer_lemeshow(players$injured, mu, g)
  c(groups = g, HL = round(h$HL, 2), p = round(h$p, 3))
}))
hl_sensitivity
# A test whose verdict flips with the grouping is weak evidence either way.
# The consistent message is in the LOWEST-risk group: more injuries than
# predicted. Who is in it?
low_risk <- players[order(mu)[1:62], ]
table(low_risk$training_load)
c(observed = sum(low_risk$injured), expected = sum(sort(mu)[1:62]))
# Mostly young players on loads 3-5. The linear x linear interaction pushes
# their predicted risk very low; the data suggest the protective effect of
# youth at high load is real but somewhat weaker than the model implies.
# Report this as a limitation.


# ============================================================================
# A6. Curvature checks (Week 5 practical, turtles)
# ============================================================================
# The turtle model needed polynomial terms. Do we? Add quadratic terms and
# test the drop in deviance. This also checks that the age x load
# interaction is not just curvature in disguise.
curv <- list(
  age2  = update(fit_final, . ~ . + I(age_c^2)),
  load2 = update(fit_final, . ~ . + I(load_c^2)),
  prev2 = update(fit_final, . ~ . + I(prev_injuries^2)),
  both  = update(fit_final, . ~ . + I(age_c^2) + I(load_c^2)))
t(sapply(curv, function(m) {
  a <- anova(fit_final, m, test = "Chisq")
  c(LRT = round(a$Deviance[2], 3), df = a$Df[2], p = round(a$"Pr(>Chi)"[2], 3))
}))
# Does the interaction survive when the quadratics are in?
anova(update(fit_base, . ~ . + I(age_c^2) + I(load_c^2)), curv$both, test = "Chisq")


# ============================================================================
# A7. Sequential analysis of deviance: order matters (eagles example)
# ============================================================================
# anova() adds terms one at a time, so each row depends on what came before.
anova(glm(injured ~ age_c + load_c + prev_injuries + age_c:load_c,
          family = binomial, data = players), test = "Chisq")
anova(glm(injured ~ prev_injuries + load_c + age_c + age_c:load_c,
          family = binomial, data = players), test = "Chisq")
# The interaction row is identical (it enters last both times); the main-
# effect rows change. Principle of hierarchy: keep age_c and load_c in the
# model because their interaction is in it, whatever their own p-values.


# ============================================================================
# A8. Leverage and Cook's distance
# ============================================================================
# In a GLM, H = W^{1/2} X (X'WX)^{-1} X' W^{1/2}, so leverage depends on the
# fitted values too. trace(H) = p, so the average leverage is p/n.
lev <- hatvalues(fit_final)
c(mean_leverage = mean(lev), p_over_n = p_final / n)
lev_cut <- 2 * p_final / n
sum(lev > lev_cut)
head(players[order(-lev), c("age", "training_load", "prev_injuries", "injured")], 5)
# High leverage = unusual covariate combination (e.g. many previous
# injuries, or an older player on load 1 or 5).

cook <- cooks.distance(fit_final)
cook_cut <- 8 / (n - 2 * p_final)
sum(cook > cook_cut)
top_cook <- order(-cook)[1:10]
cbind(players[top_cook, c("age", "training_load", "prev_injuries", "injured")],
      fitted = round(mu[top_cook], 3), cook = round(cook[top_cook], 4),
      leverage = round(lev[top_cook], 3))
# The most influential players are injured players with low predicted
# risk: young players on high load, older players on low load - exactly
# the cells that drive the interaction. So check its robustness next.


# ============================================================================
# A9. Is the age x load interaction robust?
# ============================================================================
# Refit on subsets and compare the interaction estimate (with 95% CI) and
# its LRT. Removing data is for checking only - the main analysis keeps
# every player.
robust_fit <- function(keep, label) {
  d  <- players[keep, ]
  m0 <- glm(injured ~ age_c + load_c + prev_injuries, family = binomial, data = d)
  m1 <- glm(injured ~ age_c * load_c + prev_injuries, family = binomial, data = d)
  est <- coef(m1)["age_c:load_c"]; se <- sqrt(vcov(m1)["age_c:load_c", "age_c:load_c"])
  data.frame(fit = label, n = nrow(d), estimate = est,
             lwr = est - 1.96 * se, upr = est + 1.96 * se,
             LRT = deviance(m0) - deviance(m1),
             p = pchisq(deviance(m0) - deviance(m1), 1, lower.tail = FALSE),
             row.names = NULL)
}
extreme_old <- players$age > 30 & players$training_load %in% c(1, 5)
robustness <- rbind(
  robust_fit(rep(TRUE, n),           "All players"),
  robust_fit(-top_cook[1:5],         "Without top 5 Cook's D"),
  robust_fit(-top_cook[1:10],        "Without top 10 Cook's D"),
  robust_fit(!extreme_old,           "Without over-30s on load 1 or 5"),
  robust_fit(players$age <= 30,      "Without all over-30s"))
robustness[, -1] <- round(robustness[, -1], 4)
robustness
# The interaction stays positive and significant in every refit: it is
# not driven by a handful of players.


# ============================================================================
# B. Poisson goals model: GOF, residuals, influence
# ============================================================================
gfit <- glm(goals_scored ~ home_away + opponent_rank, family = poisson, data = matches)
summary(gfit)

# Goodness of fit: D ~ chi^2_{n-p} if fitted counts are not too small
c(D = deviance(gfit), df = df.residual(gfit),
  p = pchisq(deviance(gfit), df.residual(gfit), lower.tail = FALSE))
sum(fitted(gfit) < 5)    # all fitted means are below 5: the chi^2 is only rough
# Pearson X^2 / df estimates the dispersion (1 for a true Poisson)
X2 <- sum(residuals(gfit, type = "pearson")^2)
c(X2 = X2, dispersion = X2 / df.residual(gfit))

g_std  <- rstandard(gfit)
g_lev  <- hatvalues(gfit)
g_cook <- cooks.distance(gfit)
p_g <- length(coef(gfit)); n_g <- nrow(matches)
which(abs(g_std) > 2)
which(g_lev  > 2 * p_g / n_g)
which(g_cook > 8 / (n_g - 2 * p_g))
matches[which.max(g_cook), ]        # the 8-0 home win

# Sensitivity: refit without the 8-0 (kept in the main analysis)
gfit2 <- update(gfit, data = matches[-which.max(g_cook), ])
round(cbind(rate_ratio_all = exp(coef(gfit)), rate_ratio_without_8_0 = exp(coef(gfit2))), 3)
summary(gfit2)$coefficients


# ============================================================================
# C. Figures
# ============================================================================

# ---- FIGURE 1: residuals of the injury model ----------------------------------
save_png("w5_injury_residuals.png", width = 1400, height = 1100)
par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))

# (a) Raw standardised deviance residuals: two bands, hard to read
plot(mu, r_std, pch = 16, col = ifelse(players$injured == 1, "#b2182b55", "#2166ac55"),
     xlab = "Fitted probability", ylab = "Standardised deviance residual",
     main = "(a) Raw residuals: two bands (y = 1 above, y = 0 below)")
abline(h = 0); abline(h = c(-2, 2), lty = 2, col = "grey40")

# (b) Binned residuals against fitted probability
plot(bin_fit[, "x_mean"], bin_fit[, "resid_mean"], pch = 19,
     ylim = range(c(bin_fit[, "resid_mean"], bin_fit[, "se2"], -bin_fit[, "se2"])) * 1.1,
     xlab = "Mean fitted probability in bin", ylab = "Mean residual (y - fitted)",
     main = "(b) Binned residuals (20 bins of 31 players)",
     col = ifelse(abs(bin_fit[, "resid_mean"]) > bin_fit[, "se2"], "red", "black"))
lines(bin_fit[, "x_mean"],  bin_fit[, "se2"], col = "grey50")
lines(bin_fit[, "x_mean"], -bin_fit[, "se2"], col = "grey50")
abline(h = 0, lty = 2)
legend("topright", bty = "n", lty = c(1, 0), pch = c(NA, 19), col = c("grey50", "red"),
       legend = c("+/- 2 SE", "Outside bounds"), cex = 0.85)

# (c) Mean residual by age band x load band: base vs final model
bp <- barplot(rbind(base = as.vector(resid_base_cells), final = as.vector(resid_final_cells)),
              beside = TRUE, col = c("grey75", "#d95f02"), border = "white",
              names.arg = rep(c("Load 1-2", "Load 3", "Load 4-5"), 3), cex.names = 0.7,
              ylab = "Mean residual (observed - expected rate)",
              main = "(c) Residual pattern the interaction removes",
              ylim = c(-0.13, 0.13))
# age-band labels under each group of three load bands
group_centres <- tapply(colMeans(bp), rep(1:3, each = 3), mean)
mtext(paste("Age", colnames(resid_base_cells)), side = 1, line = 2.3,
      at = group_centres, cex = 0.8, font = 2)
abline(h = 0)
legend("topleft", fill = c("grey75", "#d95f02"), bty = "n", cex = 0.85,
       legend = c("Base model (no interaction)", "Final model (age x load)"))

# (d) Calibration: observed vs expected injuries in 10 risk groups
tab <- hl10$table
ci <- t(sapply(seq_len(nrow(tab)), function(i) {
  x <- tab$observed[i]; m <- tab$n[i]
  qbinom(c(0.025, 0.975), m, tab$expected[i] / m)    # range expected if model right
}))
plot(tab$expected, tab$observed, pch = 19, cex = 1.3,
     xlim = c(0, max(tab$observed, ci) + 2), ylim = c(0, max(tab$observed, ci) + 2),
     xlab = "Expected injuries (model)", ylab = "Observed injuries",
     main = sprintf("(d) Calibration by risk decile (HL p = %.3f; see text)", hl10$p))
segments(tab$expected, ci[, 1], tab$expected, ci[, 2], col = "grey60", lwd = 2)
points(tab$expected, tab$observed, pch = 19, cex = 1.3)
abline(0, 1, lty = 2, col = "red")
text(tab$expected[1], tab$observed[1], "lowest-risk group", pos = 4, cex = 0.8)
dev.off()

# ---- FIGURE 2: influence and robustness of the injury model ---------------------
save_png("w5_injury_influence.png", width = 1600, height = 600)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))

plot(lev, type = "h", col = ifelse(lev > lev_cut, "#d95f02", "grey60"),
     xlab = "Player number", ylab = "Leverage h_i", main = "Leverage (cut-off 2p/n)")
abline(h = lev_cut, lty = 2, col = "red")
abline(h = p_final / n, lty = 3)

plot(cook, type = "h", col = ifelse(cook > cook_cut, "#b2182b", "grey60"),
     xlab = "Player number", ylab = "Cook's distance",
     main = "Cook's distance (cut-off 8/(n - 2p))")
abline(h = cook_cut, lty = 2, col = "red")
lab <- top_cook[1:3]
text(lab, cook[lab], paste0("age ", players$age[lab], ", load ", players$training_load[lab]),
     pos = 4, cex = 0.7)

k <- nrow(robustness); yy <- rev(seq_len(k))
plot(robustness$estimate, yy, pch = 15, cex = 1.4,
     xlim = range(c(0, robustness$lwr, robustness$upr)),
     yaxt = "n", ylab = "", xlab = "age x load interaction (log-odds scale, 95% CI)",
     main = "Interaction estimate under refits")
segments(robustness$lwr, yy, robustness$upr, yy, lwd = 2)
abline(v = 0, lty = 2)
axis(2, at = yy, labels = paste0(robustness$fit, "\n(n = ", robustness$n, ")"),
     las = 1, cex.axis = 0.7)
dev.off()

# ---- FIGURE 3: Poisson goals model diagnostics ---------------------------------
save_png("w5_goals_diagnostics.png", width = 1400, height = 1000)
par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
big <- which.max(g_cook)

plot(fitted(gfit), g_std, pch = 19, col = ifelse(seq_len(n_g) == big, "red", "grey30"),
     xlab = "Fitted mean goals", ylab = "Standardised deviance residual",
     main = "Residuals vs fitted")
abline(h = 0); abline(h = c(-2, 2), lty = 2, col = "grey50")
text(fitted(gfit)[big], g_std[big], "8-0", pos = 2, col = "red")

qqnorm(g_std, pch = 19, col = ifelse(seq_len(n_g) == big, "red", "grey30"),
       main = "Normal QQ-plot of standardised deviance residuals")
qqline(g_std, col = "red", lty = 2)

plot(g_lev, g_cook, pch = 19, col = ifelse(seq_len(n_g) == big, "red", "grey30"),
     xlab = "Leverage", ylab = "Cook's distance", main = "Influence: leverage vs Cook's D")
abline(v = 2 * p_g / n_g, lty = 2, col = "grey50")
abline(h = 8 / (n_g - 2 * p_g), lty = 2, col = "red")
text(g_lev[big], g_cook[big], "8-0 home win", pos = 2, col = "red")

rank_grid <- 1:24
plot(matches$opponent_rank, matches$goals_scored, pch = 19,
     col = ifelse(matches$home_away == "Home", "#d95f02", "grey45"),
     xlab = "Opponent final rank (1 = best)", ylab = "Goals scored",
     main = "Fitted means with and without the 8-0")
for (v in c("Away", "Home")) {
  nd <- data.frame(home_away = factor(v, levels = c("Away", "Home")), opponent_rank = rank_grid)
  cl <- if (v == "Home") "#d95f02" else "grey45"
  lines(rank_grid, predict(gfit,  nd, type = "response"), col = cl, lwd = 3)
  lines(rank_grid, predict(gfit2, nd, type = "response"), col = cl, lwd = 2, lty = 2)
}
legend("topleft", bty = "n", cex = 0.85, lwd = c(3, 2, 1, 1), lty = c(1, 2, 0, 0),
       pch = c(NA, NA, 19, 19), col = c("black", "black", "#d95f02", "grey45"),
       legend = c("All matches", "Without the 8-0", "Home", "Away"))
dev.off()


# ============================================================================
# D. Key results in one place (copy into the decisions log)
# ============================================================================
cat("\n================ WEEK 5 KEY RESULTS ================\n")
cat("INJURY MODEL:", deparse(formula(fit_final)), "\n")
cat("  Deviance GOF not valid for 0/1 data (", length(patterns), "patterns,",
    sum(patterns == 1), "singletons)\n")
cat("  Binned residuals outside +/-2SE:", sum(abs(bin_fit[, "resid_mean"]) > bin_fit[, "se2"]),
    "of", nrow(bin_fit), "bins\n")
cat("  Hosmer-Lemeshow p by number of groups:",
    paste(hl_sensitivity[, "groups"], hl_sensitivity[, "p"], sep = ":", collapse = "  "), "\n")
cat("  Lowest-risk decile: observed", sum(low_risk$injured), "vs expected",
    round(sum(sort(mu)[1:62]), 1), "\n")
cat("  Quadratic terms needed? smallest p =",
    min(sapply(curv, function(m) anova(fit_final, m, test = "Chisq")$"Pr(>Chi)"[2])), "\n")
cat("  High leverage (>2p/n):", sum(lev > lev_cut), "| Cook's > 8/(n-2p):", sum(cook > cook_cut), "\n")
cat("  Interaction LRT across refits:", paste(round(robustness$LRT, 1), collapse = ", "), "\n")
cat("GOALS MODEL: D =", round(deviance(gfit), 2), "on", df.residual(gfit), "df; dispersion",
    round(X2 / df.residual(gfit), 2), "\n")
cat("  Influential: match", big, "(8-0), Cook's D =", round(g_cook[big], 3), "\n")
cat("  Home RR with / without 8-0:", round(exp(coef(gfit))["home_awayHome"], 2), "/",
    round(exp(coef(gfit2))["home_awayHome"], 2), "\n")
cat("Figures saved in:", normalizePath(out_dir), "\n")
cat("====================================================\n")

sessionInfo()
