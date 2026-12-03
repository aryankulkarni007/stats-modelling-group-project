###############################################################################
# MTH6134 Statistical Modelling II - Group project
# Week 2 PC session: Normal linear regression (lectured in Week 1)
#
# Data Brief task for this week:
#   "Read in both datasets. Explore them: produce summary statistics and
#    plots, and classify each variable by type. Try a linear model for a
#    continuous outcome."
#
# Sections
#   0. Setup
#   1. Read in both datasets and check them
#   2. Classify every variable by type
#   3. Exploratory analysis: players
#   4. Exploratory analysis: Ashford matches
#   5. Linear model for minutes_played (players)
#        5a. Fit, t-tests and the sequential ANOVA table
#        5b. Model selection with F-tests (nested models)
#        5c. Interaction: does the training-load effect differ by position?
#        5d. Diagnostics: leverage, studentised residuals, Cook's distance
#        5e. Box-Cox: does the response need a transformation?
#        5f. Prediction: confidence vs prediction intervals
#   6. Linear model for Ashford's goal difference (matches)
#   7. Look ahead: what the linear model cannot do here
#   8. Key results in one place
#
# Distribution figures saved to outputs/:
#   w2_dist_minutes.png      - the response, overall and by position
#   w2_dist_explanatory.png  - age, BMI, previous injuries, training load,
#                              injury by position, squad sizes
#   w2_dist_goals.png        - goals vs a Poisson with the same mean,
#                              goal difference vs a normal curve
#
# Methods follow the Week 1 lecture notes and Week 1 R code
# (hills / rats / NYC restaurant examples).
###############################################################################


# ============================================================================
# 0. Setup
# ============================================================================

library(MASS)   # boxcox()

# Put the two csv files in the project folder (or change these paths)
players_file <- "league_players.csv"
matches_file <- "ashford_matches.csv"

# Figures are saved here so they can go straight into the report
out_dir <- "outputs"
if (!dir.exists(out_dir)) dir.create(out_dir)

# Close any graphics devices left open by an earlier, interrupted run
graphics.off()

# Helper: open a png in outputs/ with a consistent size.
# (For JPEG instead, swap png() for jpeg(..., quality = 95) and use .jpg names.)
save_png <- function(name, width = 1000, height = 700) {
  png(file.path(out_dir, name), width = width, height = height, res = 120)
}

# One colour per position, used in every figure so they match in the report
pos_cols <- c(GK = "#1b9e77", DEF = "#d95f02", MID = "#7570b3", FWD = "#e7298a")

# Helper: histogram on the density scale with a kernel density estimate
# (solid) and the best-fitting normal curve (dashed) for comparison
hist_with_curves <- function(x, main, xlab, breaks = 20, ...) {
  hist(x, breaks = breaks, freq = FALSE, col = "grey90", border = "white",
       main = main, xlab = xlab, ...)
  lines(density(x), lwd = 2)
  # mean and sd computed first: inside curve(), "x" means the plotting grid
  m <- mean(x); s <- sd(x)
  curve(dnorm(x, m, s), add = TRUE, lwd = 2, lty = 2, col = "red")
  invisible(NULL)
}


# ============================================================================
# 1. Read in both datasets and check them
# ============================================================================

# Stop early with a clear message if the data files are not where expected
for (f in c(players_file, matches_file)) {
  if (!file.exists(f)) stop("Cannot find ", f, " - check the working directory (getwd())")
}

players <- read.csv(players_file, header = TRUE)
matches <- read.csv(matches_file, header = TRUE)

str(players)   # 620 players, 8 variables
str(matches)   # 46 matches, 4 variables

head(players)
head(matches)

# Missing values? (none expected, but always check)
colSums(is.na(players))
colSums(is.na(matches))

# Convert categorical variables to factors.
# Position is put in on-pitch order, so GK is the baseline level in models.
players$team     <- factor(players$team)
players$position <- factor(players$position, levels = c("GK", "DEF", "MID", "FWD"))
players$injured_f <- factor(players$injured, levels = c(0, 1),
                            labels = c("Not injured", "Injured"))

matches$home_away <- factor(matches$home_away, levels = c("Away", "Home"))

# A derived continuous-ish outcome for the matches data
matches$goal_diff <- matches$goals_scored - matches$goals_conceded

# Structure of the players data: how many players per club?
table(players$team)
range(table(players$team))      # every club has between 24 and 28 players


# ============================================================================
# 2. Classify every variable by type
# ============================================================================
# Lecture: categorical variables take a finite set of levels; binary = 2
# levels; ordinal = ordered levels. Continuous variables get 1 coefficient,
# a factor with q levels gets q - 1 coefficients (one level is the baseline).

var_types <- data.frame(
  dataset  = c(rep("players", 8), rep("matches", 4)),
  variable = c("team", "position", "age", "minutes_played", "training_load",
               "prev_injuries", "bmi", "injured",
               "home_away", "goals_scored", "goals_conceded", "opponent_rank"),
  type     = c("Categorical (nominal, 24 levels) - grouping variable",
               "Categorical (nominal, 4 levels)",
               "Discrete numeric (whole years), treated as continuous",
               "Continuous (bounded: 0 to 46 x 90 = 3960 minutes)",
               "Ordinal (1-5 score)",
               "Count (0, 1, 2, ...)",
               "Continuous",
               "Binary (0/1)",
               "Binary (Home / Away)",
               "Count",
               "Count",
               "Ordinal rank (1-24), usually treated as numeric"),
  natural_role = c("Grouping / explanatory", "Explanatory", "Explanatory",
                   "Response or explanatory (exposure)", "Explanatory",
                   "Explanatory", "Explanatory", "Response",
                   "Explanatory", "Response", "Response", "Explanatory"),
  stringsAsFactors = FALSE
)
print(var_types, right = FALSE)


# ============================================================================
# 3. Exploratory analysis: players
# ============================================================================

# ---- 3.1 Numerical summaries -----------------------------------------------
summary(players[, c("age", "minutes_played", "training_load",
                    "prev_injuries", "bmi", "injured")])

# Standard deviations alongside the means
num_vars <- c("age", "minutes_played", "training_load", "prev_injuries", "bmi")
round(sapply(players[, num_vars],
             function(x) c(mean = mean(x), sd = sd(x),
                           min = min(x), max = max(x))), 2)

# Frequency tables for the categorical / discrete variables
table(players$position)
table(players$training_load)
table(players$prev_injuries)
table(players$injured_f)
round(prop.table(table(players$injured_f)), 3)   # overall injury rate

# Ceiling check: 3960 = 46 matches x 90 minutes, the most anyone can play
sum(players$minutes_played == 3960)

# Group summaries: minutes played by position and by training load
round(tapply(players$minutes_played, players$position, mean), 0)
round(tapply(players$minutes_played, players$training_load, mean), 0)

# Two-way table of means: position x training load
round(with(players, tapply(minutes_played, list(position, training_load), mean)), 0)

# Injury rate by position and by training load (preview of the binary outcome)
round(with(players, tapply(injured, position, mean)), 3)
round(with(players, tapply(injured, training_load, mean)), 3)

# Correlations between the numeric variables
round(cor(players[, c(num_vars, "injured")]), 2)

# ---- 3.2 Plots ---------------------------------------------------------------

# (a) Distributions: three figures, saved as w2_dist_*.png

# ---- DISTRIBUTION FIGURE 1: the response, minutes_played -------------------
# Left: overall shape vs a normal curve, with the 3960-minute ceiling marked.
# Right: one density per position. If the positions sit in different places,
# position should be in the model; if the spreads differ a lot, the
# constant-variance assumption may struggle.
save_png("w2_dist_minutes.png", width = 1400, height = 650)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
hist_with_curves(players$minutes_played, main = "Minutes played (all players)",
                 xlab = "Minutes played in the season", breaks = 25)
abline(v = 3960, lty = 3, lwd = 2, col = "grey30")
text(3960, par("usr")[4] * 0.95, "ceiling\n(46 x 90)", pos = 2, cex = 0.8)
legend("topleft", bty = "n", lwd = 2, lty = c(1, 2), col = c("black", "red"),
       legend = c("Kernel density", "Normal curve"), cex = 0.85)

dens_pos <- lapply(split(players$minutes_played, players$position), density)
plot(NULL, xlim = range(sapply(dens_pos, function(d) range(d$x))),
     ylim = c(0, max(sapply(dens_pos, function(d) max(d$y)))),
     xlab = "Minutes played in the season", ylab = "Density",
     main = "Minutes played by position")
for (pos in names(dens_pos)) lines(dens_pos[[pos]], lwd = 2.5, col = pos_cols[pos])
abline(v = 3960, lty = 3, lwd = 2, col = "grey30")
legend("topleft", bty = "n", lwd = 2.5, col = pos_cols,
       legend = paste0(names(pos_cols), " (n = ",
                       table(players$position)[names(pos_cols)], ")"))
dev.off()

# ---- DISTRIBUTION FIGURE 2: explanatory variables, players ------------------
# Shape of each candidate explanatory variable. Not a model assumption
# (the normal model only assumes normal ERRORS), but it shows where the data
# are sparse, which is where leverage will be high.
save_png("w2_dist_explanatory.png", width = 1500, height = 950)
par(mfrow = c(2, 3), mar = c(4.5, 4.5, 3, 1))
hist_with_curves(players$age, main = "Age", xlab = "Years", breaks = 15)
hist_with_curves(players$bmi, main = "BMI", xlab = "Body mass index")
barplot(100 * prop.table(table(players$prev_injuries)), col = "grey85",
        border = "white", main = "Previous injuries (count)",
        xlab = "Injuries in prior 3 seasons", ylab = "% of players")
tl_tab <- table(players$position, players$training_load)
barplot(tl_tab[names(pos_cols), ], col = pos_cols, border = "white",
        main = "Training load, split by position",
        xlab = "Training load (1 = low, 5 = high)", ylab = "Number of players")
legend("topright", fill = pos_cols, legend = names(pos_cols), bty = "n")
inj_tab <- 100 * prop.table(table(players$position, players$injured_f), 1)
barplot(t(inj_tab[names(pos_cols), ]), beside = TRUE,
        col = c("grey80", "grey30"), border = "white", ylim = c(0, 100),
        main = "Injured this season, by position", ylab = "% of position")
legend("topright", fill = c("grey80", "grey30"),
       legend = levels(players$injured_f), bty = "n")
barplot(table(table(players$team)), col = "grey85", border = "white",
        main = "Squad size (grouping structure)",
        xlab = "Players per club", ylab = "Number of clubs")
dev.off()

# (b) Minutes played against each candidate explanatory variable
save_png("w2_minutes_vs_explanatory.png", width = 1200, height = 800)
par(mfrow = c(2, 3))
boxplot(minutes_played ~ position, data = players, col = pos_cols,
        main = "By position", ylab = "Minutes played")
boxplot(minutes_played ~ training_load, data = players, col = "grey85",
        main = "By training load", xlab = "Training load", ylab = "Minutes played")
boxplot(minutes_played ~ injured_f, data = players, col = "grey85",
        main = "By injury status", xlab = "", ylab = "Minutes played")
plot(minutes_played ~ age, data = players, pch = 16, col = rgb(0, 0, 0, 0.3),
     main = "Against age", ylab = "Minutes played")
lines(lowess(players$age, players$minutes_played), col = "red", lwd = 2)
plot(minutes_played ~ bmi, data = players, pch = 16, col = rgb(0, 0, 0, 0.3),
     main = "Against BMI", ylab = "Minutes played")
lines(lowess(players$bmi, players$minutes_played), col = "red", lwd = 2)
boxplot(minutes_played ~ prev_injuries, data = players, col = "grey85",
        main = "By previous injuries", xlab = "Previous injuries",
        ylab = "Minutes played")
dev.off()

# (c) Interaction plot (as in the rats example): non-parallel lines would
#     hint that the effect of training load depends on position
save_png("w2_interaction_position_load.png")
with(players, interaction.plot(training_load, position, minutes_played,
                               xlab = "Training load",
                               ylab = "Mean minutes played",
                               trace.label = "Position", lwd = 2,
                               col = pos_cols, lty = 1))
dev.off()

# (d) Scatterplot matrix of the numeric variables
save_png("w2_players_pairs.png", width = 1000, height = 1000)
pairs(players[, num_vars], pch = 16, col = rgb(0, 0, 0, 0.2), cex = 0.6)
dev.off()


# ============================================================================
# 4. Exploratory analysis: Ashford matches
# ============================================================================

summary(matches)
table(matches$home_away)

# Goals scored / conceded / goal difference by venue
aggregate(cbind(goals_scored, goals_conceded, goal_diff) ~ home_away,
          data = matches, FUN = mean)

# Distribution of goals (these are small counts, not continuous)
table(matches$goals_scored)
table(matches$goals_conceded)
table(matches$goal_diff)

# The 8-0 game stands out immediately
matches[matches$goals_scored == max(matches$goals_scored), ]

# ---- DISTRIBUTION FIGURE 3: goals (counts) --------------------------------
# Observed frequency of each goal count next to the frequency a Poisson
# distribution with the same mean would give. Close agreement supports a
# Poisson model later (week 6); it also shows why a NORMAL model is a poor
# fit for goals: discrete, skewed, and bounded below at 0.
# Goal difference is added on the right with a normal curve for comparison.
obs_vs_poisson <- function(y) {
  k   <- 0:max(y)
  obs <- as.vector(table(factor(y, levels = k)))
  expected <- length(y) * dpois(k, mean(y))
  expected[length(k)] <- length(y) * ppois(max(y) - 1, mean(y), lower.tail = FALSE)
  rbind(Observed = obs, Poisson = expected)   # last Poisson bar is "max or more"
}

save_png("w2_dist_goals.png", width = 1500, height = 550)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
scored_tab <- obs_vs_poisson(matches$goals_scored)
barplot(scored_tab, beside = TRUE, names.arg = 0:max(matches$goals_scored),
        col = c("grey30", "grey80"), border = "white",
        main = sprintf("Goals scored (mean %.2f)", mean(matches$goals_scored)),
        xlab = "Goals in a match", ylab = "Number of matches")
legend("topright", fill = c("grey30", "grey80"), bty = "n",
       legend = c("Observed", "Poisson, same mean"))
conceded_tab <- obs_vs_poisson(matches$goals_conceded)
barplot(conceded_tab, beside = TRUE, names.arg = 0:max(matches$goals_conceded),
        col = c("grey30", "grey80"), border = "white",
        main = sprintf("Goals conceded (mean %.2f)", mean(matches$goals_conceded)),
        xlab = "Goals in a match", ylab = "Number of matches")
legend("topright", fill = c("grey30", "grey80"), bty = "n",
       legend = c("Observed", "Poisson, same mean"))
gd_tab <- table(factor(matches$goal_diff, levels = min(matches$goal_diff):max(matches$goal_diff)))
bp <- barplot(gd_tab, col = "grey80", border = "white",
              main = "Goal difference (scored - conceded)",
              xlab = "Goal difference", ylab = "Number of matches")
# normal curve with the same mean and sd, scaled to counts (bin width 1)
gd_vals <- as.numeric(names(gd_tab))
lines(bp, nrow(matches) * dnorm(gd_vals, mean(matches$goal_diff), sd(matches$goal_diff)),
      lwd = 2, lty = 2, col = "red")
legend("topright", lwd = 2, lty = 2, col = "red", legend = "Normal curve", bty = "n")
dev.off()

# Relationship plots for the matches data
save_png("w2_matches_eda.png", width = 1200, height = 500)
par(mfrow = c(1, 2))
boxplot(goal_diff ~ home_away, data = matches, col = "grey85",
        main = "Goal difference by venue", ylab = "Scored - conceded")
plot(goal_diff ~ opponent_rank, data = matches,
     pch = ifelse(matches$home_away == "Home", 16, 1),
     main = "Goal difference vs opponent rank",
     xlab = "Opponent final rank (1 = best)", ylab = "Scored - conceded")
legend("topleft", pch = c(16, 1), legend = c("Home", "Away"), bty = "n")
abline(h = 0, lty = 2)
dev.off()


# ============================================================================
# 5. Linear model for minutes_played (players)
# ============================================================================
# minutes_played is the only genuinely continuous response in the data,
# so it is the natural candidate for a normal linear model this week.
# Model: Y = X beta + eps, eps ~ N(0, sigma^2 I)

# ---- 5a. Full additive model --------------------------------------------------
fit_full <- lm(minutes_played ~ position + training_load + age + bmi +
                 prev_injuries + injured, data = players)
summary(fit_full)

# Design matrix: position (4 levels) uses 3 indicator columns, GK is baseline
head(model.matrix(fit_full))

# Sequential ANOVA table: each row compares the model up to that term with
# the model up to the previous term (read top to bottom, as in the notes)
anova(fit_full)

# ---- 5b. Model selection with F-tests ------------------------------------------
# t-tests look at one coefficient at a time. To drop a GROUP of terms
# together we compare nested models with an F-test:
#   F = [(RSS0 - RSS1) / k] / [RSS1 / (n - p)]  ~  F(k, n - p) under H0

fit_small <- lm(minutes_played ~ position + training_load, data = players)

# H0: age, bmi, prev_injuries and injured can all be dropped together
anova(fit_small, fit_full)

# Same F-test "by hand", to show where the numbers come from
rss0 <- sum(resid(fit_small)^2)
rss1 <- sum(resid(fit_full)^2)
k    <- df.residual(fit_small) - df.residual(fit_full)   # 4 extra parameters
F_stat <- ((rss0 - rss1) / k) / (rss1 / df.residual(fit_full))
p_val  <- pf(F_stat, k, df.residual(fit_full), lower.tail = FALSE)
c(F = F_stat, df1 = k, df2 = df.residual(fit_full), p = p_val)

# Is each remaining term needed? (drop1 gives the F-test for removing each)
drop1(fit_small, test = "F")

# Training load is ordinal (1-5). Treating it as numeric assumes the same
# change in minutes for every one-point step. Check this against a factor
# version (5 levels, 4 parameters). The numeric model is nested inside it.
fit_load_factor <- lm(minutes_played ~ position + factor(training_load),
                      data = players)
anova(fit_small, fit_load_factor)
# A non-significant result means the linear (numeric) form is adequate.

# ---- 5c. Interaction: position x training load --------------------------------
fit_int <- lm(minutes_played ~ position * training_load, data = players)
summary(fit_int)
anova(fit_small, fit_int)   # H0: all 3 interaction terms are zero
# Read alongside the interaction plot from section 3.

# Choose the working model from the F-test above (5% level), so the rest of
# the script follows the data rather than a hard-coded choice
p_interaction <- anova(fit_small, fit_int)$"Pr(>F)"[2]
fit <- if (p_interaction < 0.05) fit_int else fit_small
cat("Interaction F-test p =", signif(p_interaction, 3),
    "-> working model:", deparse(formula(fit)), "\n")
summary(fit)
confint(fit)                 # 95% CIs for the coefficients
round(vcov(fit), 2)          # Var(beta-hat) = s^2 (X'X)^{-1}

# Interpretation of the working model:
#  - Intercept: expected minutes for a GK with training load 0 (an
#    extrapolation; load runs 1-5, so treat it as an anchor, not a finding)
#  - positionDEF / MID / FWD: difference in expected minutes from a GK
#    with the same training load
#  - training_load: change in expected minutes per one-point increase in
#    training load, for a player in a given position
#  - R-squared: share of the variation in minutes explained by the model

# ---- Fitted vs observed (as in the hills example) ----------------------------
save_png("w2_minutes_fitted_vs_observed.png")
plot(players$minutes_played, fitted(fit), pch = 16, col = rgb(0, 0, 0, 0.3),
     xlab = "Observed minutes", ylab = "Fitted minutes",
     main = paste("Fitted vs observed:", deparse(formula(fit))))
abline(0, 1, lwd = 2, col = "red")
dev.off()
# Fitted values only take 4 x 5 = 20 distinct values (one per position-load
# combination), so the plot shows horizontal bands.

# ---- 5d. Diagnostics ----------------------------------------------------------
n <- nrow(players)
p <- length(coef(fit))       # number of parameters (incl. intercept)

# Leverage: h_i = diagonal of the hat matrix H. Average is p/n.
# Rule of thumb: look closer at h_i > 2p/n
lev <- hatvalues(fit)
lev_cut <- 2 * p / n
sum(lev > lev_cut)
players[lev > lev_cut, c("team", "position", "training_load", "minutes_played")]
# High leverage here just means a rare position-load combination
# (e.g. GK with load 1), not a data error.
table(players$position, players$training_load)

# Studentised residuals ~ t(n - p - 1). Values beyond +/-3 are possible outliers
rstud <- rstudent(fit)
sum(abs(rstud) > 3)
players[abs(rstud) > 3, c("team", "position", "training_load", "minutes_played")]

# Cook's distance. Rule of thumb from the notes: C_i > 8 / (n - 2p)
cook <- cooks.distance(fit)
cook_cut <- 8 / (n - 2 * p)
sum(cook > cook_cut)
head(sort(cook, decreasing = TRUE), 5)

# Four-panel diagnostic figure
save_png("w2_minutes_diagnostics.png", width = 1200, height = 1000)
par(mfrow = c(2, 2))

# (i) residuals vs fitted: constant variance? any curvature?
plot(fitted(fit), rstud, pch = 16, col = rgb(0, 0, 0, 0.3),
     xlab = "Fitted values", ylab = "Studentised residuals",
     main = "Residuals vs fitted")
abline(h = 0)
abline(h = c(-3, 3), lty = 2, col = "red")

# (ii) normal QQ-plot: points should follow the line
qqnorm(rstud, pch = 16, col = rgb(0, 0, 0, 0.3), main = "Normal QQ-plot")
qqline(rstud, col = "red", lwd = 2)

# (iii) leverage
plot(lev, type = "h", xlab = "Obs. number", ylab = "Leverage",
     main = "Leverage")
abline(h = lev_cut, lty = 2, col = "red")

# (iv) Cook's distance
plot(cook, type = "h", xlab = "Obs. number", ylab = "Cook's distance",
     main = "Cook's distance")
abline(h = cook_cut, lty = 2, col = "red")
dev.off()

# Residuals against variables NOT in the model: any pattern means
# something useful has been left out
save_png("w2_minutes_resid_vs_omitted.png", width = 1200, height = 500)
par(mfrow = c(1, 3))
plot(players$age, rstud, pch = 16, col = rgb(0, 0, 0, 0.3),
     xlab = "Age", ylab = "Studentised residuals")
abline(h = 0)
plot(players$bmi, rstud, pch = 16, col = rgb(0, 0, 0, 0.3),
     xlab = "BMI", ylab = "Studentised residuals")
abline(h = 0)
boxplot(rstud ~ players$team, las = 2, cex.axis = 0.6,
        xlab = "", ylab = "Studentised residuals", main = "By team")
abline(h = 0)
dev.off()

# Spread of residuals by position: the equal-variance assumption says
# these should be similar
round(tapply(resid(fit), players$position, sd), 0)

# Formal check of the assumptions (supplements, never replaces, the plots)
shapiro.test(rstud)

# What to look for when reading these plots:
#  - The 3960-minute ceiling means residuals are squeezed for players who
#    played every minute: a short tail at the top of the QQ-plot.
#  - If residual spread differs by position, the constant variance
#    assumption is in doubt.

# ---- 5e. Box-Cox: is a transformation of the response needed? -----------------
# Profile log-likelihood for lambda (as in the rats example).
# All minutes are positive (min 105), so Box-Cox can be applied directly.
save_png("w2_minutes_boxcox.png")
bc <- boxcox(fit, lambda = seq(-1, 3, by = 0.05))
dev.off()
lambda_hat <- bc$x[which.max(bc$y)]
lambda_hat
# 95% CI for lambda: values within qchisq(0.95, 1)/2 of the maximum
range(bc$x[bc$y > max(bc$y) - qchisq(0.95, 1) / 2])
# If the CI contains 1, there is no evidence that the original scale needs
# transforming; pick an easily interpretable lambda close to the MLE.

# ---- 5f. Prediction: confidence vs prediction intervals ----------------------
# Example new players: a midfielder and a forward, both with training load 4
new_players <- data.frame(position = factor(c("MID", "FWD"),
                                            levels = levels(players$position)),
                          training_load = c(4, 4))

# Average minutes for ALL players of this type (estimates E[Y0])
predict(fit, newdata = new_players, interval = "confidence")

# Minutes for ONE particular new player (predicts Y0 = E[Y0] + eps0)
predict(fit, newdata = new_players, interval = "prediction")

# The prediction interval is much wider: it adds sigma^2 for the new
# player's own random variation, which does not shrink as n grows.
# Check one CI by hand: x0' beta-hat +/- t_{n-p}(0.025) * s * sqrt(x0'(X'X)^{-1}x0)
# delete.response(terms(fit)) builds x0 from whichever model was chosen above
x0  <- model.matrix(delete.response(terms(fit)), data = new_players)[1, ]
s   <- summary(fit)$sigma
XtX_inv <- summary(fit)$cov.unscaled
se_mean <- s * sqrt(drop(t(x0) %*% XtX_inv %*% x0))
se_pred <- s * sqrt(drop(t(x0) %*% XtX_inv %*% x0) + 1)
t_crit  <- qt(0.975, df.residual(fit))
yhat0   <- sum(x0 * coef(fit))
rbind(confidence = yhat0 + c(-1, 1) * t_crit * se_mean,
      prediction = yhat0 + c(-1, 1) * t_crit * se_pred)

# Predicted minutes for every position x load combination (useful table)
grid <- expand.grid(position = levels(players$position), training_load = 1:5)
grid$fit <- round(predict(fit, newdata = grid), 0)
xtabs(fit ~ position + training_load, data = grid)


# ============================================================================
# 6. Linear model for Ashford's goal difference (matches)
# ============================================================================
# Goals are counts, so a Poisson model (week 6) is the better choice for
# goals_scored and goals_conceded. Goal difference can be negative and is
# roughly symmetric, so a normal linear model is a reasonable first try,
# and is a good place to practise the diagnostics with only n = 46.

gd_fit_int <- lm(goal_diff ~ home_away * opponent_rank, data = matches)
gd_fit     <- lm(goal_diff ~ home_away + opponent_rank, data = matches)
anova(gd_fit, gd_fit_int)        # is the interaction needed?
summary(gd_fit)
anova(gd_fit)                    # sequential ANOVA table
confint(gd_fit)

# Diagnostics with the lecture thresholds
n_m <- nrow(matches)
p_m <- length(coef(gd_fit))
gd_rstud <- rstudent(gd_fit)
gd_lev   <- hatvalues(gd_fit)
gd_cook  <- cooks.distance(gd_fit)

which(gd_lev  > 2 * p_m / n_m)
which(abs(gd_rstud) > 3)
which(gd_cook > 8 / (n_m - 2 * p_m))
matches[which.max(gd_cook), ]    # expected: the 8-0 home win

save_png("w2_goaldiff_diagnostics.png", width = 1200, height = 1000)
par(mfrow = c(2, 2))
plot(fitted(gd_fit), gd_rstud, pch = 16,
     xlab = "Fitted values", ylab = "Studentised residuals",
     main = "Goal difference: residuals vs fitted")
abline(h = 0); abline(h = c(-3, 3), lty = 2, col = "red")
qqnorm(gd_rstud, pch = 16, main = "Normal QQ-plot")
qqline(gd_rstud, col = "red", lwd = 2)
plot(gd_cook, type = "h", xlab = "Match number", ylab = "Cook's distance",
     main = "Cook's distance")
abline(h = 8 / (n_m - 2 * p_m), lty = 2, col = "red")
plot(matches$goal_diff, fitted(gd_fit), pch = 16,
     xlab = "Observed goal difference", ylab = "Fitted",
     main = "Fitted vs observed")
abline(0, 1, col = "red", lwd = 2)
dev.off()

# Sensitivity analysis: refit without the most influential match.
# For demonstration only (as with Bens of Jura in the notes): the 8-0 is a
# real result, so it stays in the main analysis and both fits are reported.
drop_row <- which.max(gd_cook)
gd_fit2 <- lm(goal_diff ~ home_away + opponent_rank,
              data = matches[-drop_row, ])
round(cbind(all_matches = coef(gd_fit), without_8_0 = coef(gd_fit2)), 3)
summary(gd_fit2)$coefficients


# ============================================================================
# 7. Look ahead: what the linear model cannot do here
# ============================================================================
# - injured is binary          -> binomial (logistic) regression, week 4
# - goals_scored / conceded    -> Poisson regression, week 6
# - prev_injuries is a count   -> could also be a Poisson response
# - players are grouped in 24 teams: players in the same team may be more
#   alike, breaking independence -> mixed models, week 11.
#   Quick check now: does adding team as a factor improve the fit?
fit_team <- lm(minutes_played ~ position + training_load + team, data = players)
anova(fit, fit_team)
# (A significant F here hints at a team effect; with 24 teams a random
#  effect is more economical than 23 fixed-effect parameters.)

# ============================================================================
# 8. Key results in one place (copy into the decisions log)
# ============================================================================
s_fit <- summary(fit)
cat("\n================ WEEK 2 KEY RESULTS ================\n")
cat("Working model:           ", deparse(formula(fit)), "\n")
cat("n, p:                    ", n, ",", p, "\n")
cat("R-squared (adjusted):    ", round(s_fit$r.squared, 3),
    "(", round(s_fit$adj.r.squared, 3), ")\n")
cat("Residual SE (minutes):   ", round(s_fit$sigma, 1), "\n")
cat("Extra terms F-test p:    ", signif(anova(fit_small, fit_full)$"Pr(>F)"[2], 3),
    " (age, bmi, prev_injuries, injured)\n")
cat("Load as factor F-test p: ", signif(anova(fit_small, fit_load_factor)$"Pr(>F)"[2], 3), "\n")
cat("Interaction F-test p:    ", signif(p_interaction, 3), "\n")
cat("Box-Cox lambda-hat:      ", lambda_hat, "\n")
cat("High leverage / |r'|>3 / Cook's > cut-off: ",
    sum(lev > lev_cut), "/", sum(abs(rstud) > 3), "/", sum(cook > cook_cut), "\n")
cat("Goal-diff model, Home effect (all / without 8-0): ",
    round(coef(gd_fit)["home_awayHome"], 2), "/",
    round(coef(gd_fit2)["home_awayHome"], 2), "\n")
cat("Figures saved in:        ", normalizePath(out_dir), "\n")
cat("====================================================\n")

# Record the session for reproducibility
sessionInfo()
