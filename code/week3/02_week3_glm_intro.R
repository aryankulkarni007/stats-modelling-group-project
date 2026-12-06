###############################################################################
# MTH6134 Statistical Modelling II - Group project
# Week 3 PC session: Introduction to GLMs (lectured in Week 2)
#
# Data Brief task for this week:
#   "Think about which variables are natural responses and which are
#    explanatory, and what kind of outcome each response is."
#
# Builds on 01_week2_linear_models.R and follows the Week 2 notes,
# the Week 2 derivations and the Week 3 practical:
#   - the three components of a GLM (random, systematic, link)
#   - exponential family: E(Y) = kappa'(theta), Var(Y) = phi * V(mu)
#   - canonical links and the score U = X'(y - mu) / phi
#   - Fisher information I = X'WX and IWLS
#
# Sections
#   0. Setup and data
#   1. Responses vs explanatory variables: what kind of outcome is each?
#   2. Distribution figures: each response next to its candidate distribution
#   3. Why the normal linear model is not enough (as in the insurance example)
#        3a. Binary response: the linear probability model
#        3b. Count response: goals scored
#   4. Mean-variance relationships: which variance function fits?
#   5. The normal linear model IS a GLM (Practical Q2)
#   6. IWLS by hand (Practical Q3), first on the toy data, then on real data
#        6a. Poisson: goals scored ~ home_away + opponent_rank
#        6b. Binomial: injured ~ age + training_load + prev_injuries
#   7. Figure: linear model vs GLM fitted means
#   8. Key results in one place
###############################################################################


# ============================================================================
# 0. Setup and data
# ============================================================================

players_file <- "league_players.csv"
matches_file <- "ashford_matches.csv"
out_dir <- "outputs"
if (!dir.exists(out_dir)) dir.create(out_dir)
graphics.off()
set.seed(6134)   # jitter() in the plots is random: keep figures reproducible

for (f in c(players_file, matches_file)) {
  if (!file.exists(f)) stop("Cannot find ", f, " - check the working directory (getwd())")
}

# Same helpers and colours as the Week 2 script, so the figures match.
# (For JPEG instead, swap png() for jpeg(..., quality = 95) and use .jpg names.)
save_png <- function(name, width = 1000, height = 700) {
  png(file.path(out_dir, name), width = width, height = height, res = 120)
}
pos_cols <- c(GK = "#1b9e77", DEF = "#d95f02", MID = "#7570b3", FWD = "#e7298a")
venue_cols <- c(Away = "grey45", Home = "#d95f02")

players <- read.csv(players_file, header = TRUE)
matches <- read.csv(matches_file, header = TRUE)

players$team     <- factor(players$team)
players$position <- factor(players$position, levels = c("GK", "DEF", "MID", "FWD"))
matches$home_away <- factor(matches$home_away, levels = c("Away", "Home"))

# Observed vs fitted counts for a Poisson with the same mean
# (last category is "max or more", so the Poisson bars sum to n)
obs_vs_poisson <- function(y) {
  k <- 0:max(y)
  observed <- as.vector(table(factor(y, levels = k)))
  expected <- length(y) * dpois(k, mean(y))
  expected[length(k)] <- length(y) * ppois(max(y) - 1, mean(y), lower.tail = FALSE)
  rbind(Observed = observed, Poisson = expected)
}


# ============================================================================
# 1. Responses vs explanatory variables: what kind of outcome is each?
# ============================================================================
# A GLM has three components (Week 2 notes):
#   random     : distribution of Y_i, chosen to match the data
#   systematic : linear predictor eta = x'beta
#   link       : g(mu) = eta, chosen to keep mu in its valid range
# The table matches each natural response in the data to an exponential-family
# distribution  f(y) = exp{ (y*theta - kappa(theta)) / phi + c(y, phi) }.

responses <- data.frame(
  response      = c("minutes_played", "injured", "goals_scored",
                    "goals_conceded", "prev_injuries"),
  dataset       = c("players", "players", "matches", "matches", "players"),
  outcome_type  = c("Continuous, positive, bounded at 3960",
                    "Binary (0/1)", "Count", "Count",
                    "Count (but measured BEFORE the season)"),
  distribution  = c("Normal", "Bernoulli = Binomial(1, p)", "Poisson",
                    "Poisson", "Poisson"),
  theta         = c("mu", "log(p / (1 - p))", "log(mu)", "log(mu)", "log(mu)"),
  kappa_theta   = c("theta^2 / 2", "log(1 + exp(theta))", "exp(theta)",
                    "exp(theta)", "exp(theta)"),
  phi           = c("sigma^2", "1", "1", "1", "1"),
  V_mu          = c("1", "mu (1 - mu)", "mu", "mu", "mu"),
  canonical_link = c("identity", "logit", "log", "log", "log"),
  R_family      = c("gaussian", "binomial", "poisson", "poisson", "poisson"),
  stringsAsFactors = FALSE
)
print(responses, right = FALSE)

# Explanatory variables and why they are explanatory, not responses
explanatory <- data.frame(
  variable = c("position", "age", "training_load", "bmi", "prev_injuries",
               "team", "minutes_played", "home_away", "opponent_rank"),
  role     = c("Fixed player attribute", "Fixed player attribute",
               "Set by the club, ordinal 1-5", "Player attribute",
               "Prior seasons, so it comes before the outcomes",
               "Grouping factor (24 clubs): clustering, see week 11",
               "Exposure: more minutes = more chance to get injured",
               "Fixed by the fixture list", "Fixed by the opposition"),
  stringsAsFactors = FALSE
)
print(explanatory, right = FALSE)

# Notes for the decisions log:
#  - injured is the main binary response (week 4: binomial regression).
#  - goals_scored / goals_conceded are counts on a fixed exposure (90 min),
#    so a Poisson GLM with log link, no offset needed (week 6).
#  - minutes_played is the only continuous response; it is also a sensible
#    EXPLANATORY variable for injury (exposure), so the role depends on
#    the question asked.
#  - prev_injuries is a count, but it describes the past, so it is more
#    natural as an explanatory variable for injury this season.

# Quick numerical summary of each response
sapply(players[, c("minutes_played", "injured", "prev_injuries")],
       function(y) c(mean = mean(y), var = var(y)))
sapply(matches[, c("goals_scored", "goals_conceded")],
       function(y) c(mean = mean(y), var = var(y)))
# For a Poisson, mean = variance. For a Bernoulli, var = p(1 - p).
p_inj <- mean(players$injured)
c(p_hat = p_inj, p_1_minus_p = p_inj * (1 - p_inj), sample_var = var(players$injured))


# ============================================================================
# 2. Distribution figures: each response next to its candidate distribution
# ============================================================================

# ---- DISTRIBUTION FIGURE 1: the four responses --------------------------------
save_png("w3_dist_responses.png", width = 1400, height = 1000)
par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))

# (a) Continuous -> Normal
x <- players$minutes_played
hist(x, breaks = 25, freq = FALSE, col = "grey90", border = "white",
     main = "minutes_played: continuous -> Normal",
     xlab = "Minutes played in the season")
m_x <- mean(x); s_x <- sd(x)
curve(dnorm(x, m_x, s_x), add = TRUE, lwd = 2, lty = 2, col = "red")
abline(v = 3960, lty = 3, lwd = 2, col = "grey30")
legend("topleft", bty = "n", lwd = 2, lty = 2, col = "red",
       legend = "Normal, same mean and sd")

# (b) Binary -> Bernoulli; the interesting part is how p changes with x
inj_by_load <- tapply(players$injured, players$training_load, mean)
n_by_load   <- table(players$training_load)
se_by_load  <- sqrt(inj_by_load * (1 - inj_by_load) / n_by_load)
bp <- barplot(inj_by_load, ylim = c(0, 0.5), col = "grey80", border = "white",
              main = "injured: binary -> Bernoulli(p)",
              xlab = "Training load", ylab = "Proportion injured")
arrows(bp, pmax(0, inj_by_load - 1.96 * se_by_load), bp, inj_by_load + 1.96 * se_by_load,
       angle = 90, code = 3, length = 0.04)
abline(h = p_inj, lty = 2, col = "red", lwd = 2)
text(bp[1], p_inj, sprintf("overall p = %.3f", p_inj), pos = 3, cex = 0.85, col = "red")

# (c) Count -> Poisson (players)
pi_tab <- obs_vs_poisson(players$prev_injuries)
barplot(pi_tab, beside = TRUE, names.arg = 0:max(players$prev_injuries),
        col = c("grey30", "grey80"), border = "white",
        main = sprintf("prev_injuries: count -> Poisson (mean %.2f, var %.2f)",
                       mean(players$prev_injuries), var(players$prev_injuries)),
        xlab = "Injuries in prior 3 seasons", ylab = "Number of players")
legend("topright", fill = c("grey30", "grey80"), bty = "n",
       legend = c("Observed", "Poisson, same mean"))

# (d) Count -> Poisson (matches), split by venue: the mean clearly differs,
#     which is what the linear predictor will model
gs_home <- table(factor(matches$goals_scored[matches$home_away == "Home"], levels = 0:8))
gs_away <- table(factor(matches$goals_scored[matches$home_away == "Away"], levels = 0:8))
barplot(rbind(Away = gs_away, Home = gs_home), beside = TRUE,
        col = venue_cols, border = "white",
        main = "goals_scored: count -> Poisson, by venue",
        xlab = "Goals in a match", ylab = "Number of matches")
legend("topright", fill = venue_cols, bty = "n",
       legend = sprintf("%s (mean %.2f)", names(venue_cols),
                        tapply(matches$goals_scored, matches$home_away, mean)))
dev.off()


# ============================================================================
# 3. Why the normal linear model is not enough
# ============================================================================
# The Week 2 notes fit lm() to insurance claim counts and find two problems:
#   (i) fitted means outside the valid range (negative counts)
#  (ii) constant variance assumed, but the variance changes with the mean.
# The same two problems appear in our data.

# ---- 3a. Binary response: the linear probability model ---------------------
lpm <- lm(injured ~ age + training_load + prev_injuries, data = players)
summary(lpm)

# (i) fitted "probabilities" outside [0, 1]
range(fitted(lpm))
sum(fitted(lpm) < 0)          # players with a negative predicted probability
sum(fitted(lpm) > 1)

# Predictions for a low-risk and a high-risk player
profiles <- data.frame(age = c(18, 36), training_load = c(1, 5),
                       prev_injuries = c(0, 4),
                       row.names = c("young, low load, no history",
                                     "older, high load, 4 previous"))
predict(lpm, newdata = profiles)

# (ii) residuals of a 0/1 response can only take two values for each fitted
#      value, so they form two parallel bands: normality is impossible,
#      and Var(Y) = p(1 - p) depends on the mean.
save_png("w3_lpm_residuals.png", width = 1200, height = 550)
par(mfrow = c(1, 2))
plot(fitted(lpm), resid(lpm), pch = 16, col = rgb(0, 0, 0, 0.3),
     xlab = "Fitted 'probability'", ylab = "Residual",
     main = "LPM: residuals vs fitted")
abline(h = 0); abline(v = 0, lty = 2, col = "red")
qqnorm(resid(lpm), pch = 16, col = rgb(0, 0, 0, 0.3), main = "LPM: normal QQ-plot")
qqline(resid(lpm), col = "red", lwd = 2)
dev.off()

# ---- 3b. Count response: goals scored -------------------------------------------
lm_goals <- lm(goals_scored ~ home_away + opponent_rank, data = matches)
summary(lm_goals)

# (i) The fitted means stay positive here, but only just, and the 95%
#     PREDICTION interval for an away match against the champions includes
#     impossible negative goal counts
new_match <- data.frame(home_away = factor("Away", levels = c("Away", "Home")),
                        opponent_rank = 1)
predict(lm_goals, newdata = new_match, interval = "prediction")

# (ii) Constant variance? Compare the spread at home and away
with(matches, tapply(goals_scored, home_away, var))
with(matches, tapply(goals_scored, home_away, mean))
# Home: higher mean AND higher variance - the Poisson pattern Var = mu.
var.test(goals_scored ~ home_away, data = matches)   # F-test of equal variances


# ============================================================================
# 4. Mean-variance relationships: which variance function fits?
# ============================================================================
# Var(Y) = phi * V(mu). Group the data, compute mean and variance per group,
# and compare with the candidate V(mu):
#   Normal : V = 1        -> variance flat in the mean
#   Poisson: V = mu       -> points on the line var = mean
#   Gamma  : V = mu^2     -> sd proportional to mean (Practical Q1 family)

# (a) minutes_played by position x training-load cell (cells with n >= 5)
cells <- aggregate(minutes_played ~ position + training_load, data = players,
                   FUN = function(y) c(mean = mean(y), sd = sd(y), n = length(y)))
cells <- data.frame(cells[, 1:2], cells$minutes_played)
cells <- cells[cells$n >= 5, ]
cor(cells$mean, cells$sd)    # Gamma would need a clear POSITIVE relationship

# (b) prev_injuries by team
team_mv <- data.frame(mean = tapply(players$prev_injuries, players$team, mean),
                      var  = tapply(players$prev_injuries, players$team, var))
summary(team_mv$var / team_mv$mean)   # ratio near 1 = Poisson
# Overall dispersion index
var(players$prev_injuries) / mean(players$prev_injuries)

# (c) goals scored by venue x opponent-rank band
matches$rank_band <- cut(matches$opponent_rank, breaks = c(0, 8, 16, 24),
                         labels = c("1-8", "9-16", "17-24"))
goal_mv <- aggregate(goals_scored ~ home_away + rank_band, data = matches,
                     FUN = function(y) c(mean = mean(y), var = var(y)))
goal_mv <- data.frame(goal_mv[, 1:2], goal_mv$goals_scored)
goal_mv

# ---- DISTRIBUTION FIGURE 2: mean-variance plots -------------------------------
save_png("w3_mean_variance.png", width = 1500, height = 550)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))

plot(cells$mean, cells$sd, pch = 19, cex = sqrt(cells$n) / 3,
     col = pos_cols[as.character(cells$position)],
     xlab = "Cell mean (minutes)", ylab = "Cell SD (minutes)",
     ylim = c(0, max(cells$sd) * 1.2),
     main = "minutes_played: SD vs mean\n(position x training load)")
abline(h = sd(resid(lm(minutes_played ~ position + training_load, data = players))),
       lty = 2, lwd = 2)
legend("bottomleft", bty = "n", pch = 19, col = pos_cols, legend = names(pos_cols),
       title = "Point size = n", cex = 0.85)
legend("bottomright", bty = "n", lty = 2, lwd = 2,
       legend = "Normal: constant SD", cex = 0.85)

lim <- c(0, max(c(team_mv$mean, team_mv$var)) * 1.05)
plot(team_mv$mean, team_mv$var, pch = 19, col = "grey30", xlim = lim, ylim = lim,
     xlab = "Team mean", ylab = "Team variance",
     main = "prev_injuries: variance vs mean\n(one point per club)")
abline(0, 1, lwd = 2, lty = 2, col = "red")
legend("topleft", bty = "n", lty = 2, lwd = 2, col = "red",
       legend = "Poisson: var = mean")

lim <- c(0, max(c(goal_mv$mean, goal_mv$var)) * 1.05)
plot(goal_mv$mean, goal_mv$var, pch = 19, cex = 1.6,
     col = venue_cols[as.character(goal_mv$home_away)], xlim = lim, ylim = lim,
     xlab = "Group mean", ylab = "Group variance",
     main = "goals_scored: variance vs mean\n(venue x opponent-rank band)")
text(goal_mv$mean, goal_mv$var, goal_mv$rank_band, pos = 4, cex = 0.8)
abline(0, 1, lwd = 2, lty = 2, col = "red")
legend("topleft", bty = "n", pch = c(19, 19, NA), lty = c(0, 0, 2), lwd = 2,
       col = c(venue_cols, "red"), legend = c("Away", "Home", "Poisson: var = mean"))
dev.off()
# Reading the plots:
#  - minutes: no upward trend in the SD, so Normal (V = 1) is reasonable and
#    a Gamma GLM is not needed. GK cells are lower, partly the 3960 ceiling.
#  - prev_injuries: most clubs sit ABOVE var = mean (variance about 1.3 x
#    the mean), and figure 1 shows more zeros and a longer tail than a
#    Poisson: overdispersion. If prev_injuries is ever used as a response,
#    consider quasi-Poisson or negative binomial (week 10).
#  - goals: variance rises with the mean as Poisson predicts; the home,
#    rank 17-24 group is pulled up by the 8-0 game.


# ============================================================================
# 5. The normal linear model IS a GLM (Practical Q2)
# ============================================================================
# Normal: theta = mu, kappa = theta^2/2, phi = sigma^2, V(mu) = 1,
# canonical link = identity, W = I / sigma^2, so
# I^{-1} = sigma^2 (X'X)^{-1}: the usual linear-model variance.

fit_lm  <- lm (minutes_played ~ position + training_load, data = players)
fit_glm <- glm(minutes_played ~ position + training_load, data = players,
               family = gaussian(link = "identity"))

cbind(lm = coef(fit_lm), glm = coef(fit_glm))
all.equal(coef(fit_lm), coef(fit_glm))          # identical estimates
all.equal(vcov(fit_lm), vcov(fit_glm))          # identical Var(beta-hat)
c(sigma2_lm = summary(fit_lm)$sigma^2,
  dispersion_glm = summary(fit_glm)$dispersion)  # phi-hat = s^2

# Check I^{-1} = sigma^2 (X'X)^{-1} directly
X_lm <- model.matrix(fit_lm)
all.equal(summary(fit_lm)$sigma^2 * solve(crossprod(X_lm)), vcov(fit_lm),
          check.attributes = FALSE)
# Note: glm reports t-values here (phi is estimated) and z-values for
# Poisson / binomial (phi = 1 is known).


# ============================================================================
# 6. IWLS by hand (Practical Q3)
# ============================================================================
# General IWLS (Week 2 derivations, Section 4):
#   working response  z = eta + g'(mu) (y - mu)
#   weights           w = 1 / { g'(mu)^2 * phi * V(mu) }
#   update            beta = (X'WX)^{-1} X'Wz
# R's family objects give everything needed:
#   linkfun = g, linkinv = g^{-1}, mu.eta = d mu / d eta = 1 / g'(mu), variance = V

iwls <- function(X, y, family, mu_start, tol = 1e-10, maxit = 50) {
  mu  <- mu_start
  eta <- family$linkfun(mu)
  beta_old <- rep(Inf, ncol(X))
  trace <- NULL
  for (it in 1:maxit) {
    dmu_deta <- family$mu.eta(eta)                 # 1 / g'(mu)
    z <- eta + (y - mu) / dmu_deta                 # working response
    w <- dmu_deta^2 / family$variance(mu)          # weights (phi = 1)
    beta <- drop(solve(crossprod(X, w * X), crossprod(X, w * z)))
    eta <- drop(X %*% beta)
    mu  <- family$linkinv(eta)
    dev <- sum(family$dev.resids(y, mu, rep(1, length(y))))
    trace <- rbind(trace, c(iteration = it, beta, deviance = dev))
    if (max(abs(beta - beta_old)) < tol) break
    beta_old <- beta
  }
  w <- family$mu.eta(eta)^2 / family$variance(mu)
  cov_beta <- solve(crossprod(X, w * X))           # I^{-1} = (X'WX)^{-1}
  list(beta = beta, se = sqrt(diag(cov_beta)), cov = cov_beta,
       mu = mu, iterations = it, trace = trace,
       score = drop(crossprod(X, y - mu)))         # canonical link: X'(y - mu)
}

# ---- Check the function on the practical's toy data first -------------------
y_toy <- c(1, 2, 3); x_toy <- c(0, 1, 2)
X_toy <- cbind(1, x = x_toy)
toy <- iwls(X_toy, y_toy, poisson(), mu_start = y_toy)
toy$trace                                    # beta^(1), beta^(2), ... converging
rbind(iwls = toy$beta, glm = coef(glm(y_toy ~ x_toy, family = poisson)))

# ---- 6a. Poisson: goals scored ------------------------------------------------
# Random: Y_i ~ Poisson(mu_i); systematic: eta_i = b0 + b1*Home + b2*rank;
# link: log(mu_i) = eta_i (canonical), so mu_i = exp(eta_i) > 0 always.
X_g <- model.matrix(~ home_away + opponent_rank, data = matches)
y_g <- matches$goals_scored

# Start at mu = y, moved away from 0 so that log(mu) exists (derivations, Sec. 5)
pois_hand <- iwls(X_g, y_g, poisson(), mu_start = y_g + 0.1)
round(pois_hand$trace, 6)        # watch the estimates settle
pois_hand$score                  # score at the MLE: should be ~ 0

pois_glm <- glm(goals_scored ~ home_away + opponent_rank, data = matches,
                family = poisson(link = "log"))
summary(pois_glm)                # "Number of Fisher Scoring iterations"

round(rbind(beta_hand = pois_hand$beta, beta_glm = coef(pois_glm),
            se_hand = pois_hand$se, se_glm = sqrt(diag(vcov(pois_glm)))), 5)

# Interpretation on the mean scale: exp(beta) is a rate ratio
round(cbind(rate_ratio = exp(coef(pois_glm)), exp(confint.default(pois_glm))), 3)
#  - Home: expected goals multiplied by exp(b1) compared with away
#  - opponent_rank: expected goals multiplied by exp(b2) per place lower
#    the opponent finished

# Fitted means are always positive, unlike the LM prediction interval above
predict(pois_glm, newdata = new_match, type = "response")

# ---- 6b. Binomial: injured -------------------------------------------------------
# Random: Y_i ~ Bernoulli(p_i); link: logit(p_i) = eta_i (canonical).
X_i <- model.matrix(~ age + training_load + prev_injuries, data = players)
y_i <- players$injured

# Start at mu = (y + 0.5) / 2, the same start glm() uses for 0/1 data
bin_hand <- iwls(X_i, y_i, binomial(), mu_start = (y_i + 0.5) / 2)
round(bin_hand$trace, 6)
bin_hand$score

bin_glm <- glm(injured ~ age + training_load + prev_injuries, data = players,
               family = binomial(link = "logit"))
summary(bin_glm)

round(rbind(beta_hand = bin_hand$beta, beta_glm = coef(bin_glm),
            se_hand = bin_hand$se, se_glm = sqrt(diag(vcov(bin_glm)))), 5)

# exp(beta) is an odds ratio (interpreted fully in week 4)
round(cbind(odds_ratio = exp(coef(bin_glm)), exp(confint.default(bin_glm))), 3)

# Fitted probabilities now always lie in (0, 1), unlike the LPM
range(fitted(bin_glm))
predict(bin_glm, newdata = profiles, type = "response")
cbind(LPM = predict(lpm, newdata = profiles),
      logistic = predict(bin_glm, newdata = profiles, type = "response"))


# ============================================================================
# 7. Figure: linear model vs GLM fitted means
# ============================================================================

# ---- DISTRIBUTION FIGURE 3: LM vs GLM -------------------------------------------
save_png("w3_lm_vs_glm.png", width = 1400, height = 600)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))

# (a) Injury: probability against age for two risk profiles
age_grid <- seq(16, 40, by = 0.5)
prof <- list(low  = list(tl = 1, prev = 0, col = "#1b9e77", lab = "Load 1, no previous injuries"),
             high = list(tl = 5, prev = 4, col = "#d95f02", lab = "Load 5, 4 previous injuries"))
plot(NULL, xlim = range(age_grid), ylim = c(-0.15, 1),
     xlab = "Age (years)", ylab = "P(injured)",
     main = "Injury: linear probability model vs logistic GLM")
rect(par("usr")[1], par("usr")[3], par("usr")[2], 0, col = "grey92", border = NA)
abline(h = c(0, 1), lty = 3)
text(33, -0.08, "impossible region (P < 0)", adj = 0, cex = 0.8, col = "grey40")
for (pr in prof) {
  nd <- data.frame(age = age_grid, training_load = pr$tl, prev_injuries = pr$prev)
  lines(age_grid, predict(lpm, nd), col = pr$col, lwd = 2, lty = 2)
  lines(age_grid, predict(bin_glm, nd, type = "response"), col = pr$col, lwd = 3)
}
legend("topleft", bty = "n", cex = 0.85,
       lwd = c(3, 3, 2, 3), lty = c(1, 1, 2, 1),
       col = c(prof$low$col, prof$high$col, "black", "black"),
       legend = c(prof$low$lab, prof$high$lab, "Linear (LPM)", "Logistic GLM"))

# (b) Goals: straight lines (LM) vs exponential curves (Poisson)
rank_grid <- 1:24
# lowest point of the LM prediction band, so the plot shows it in full
lm_lwr_min <- min(predict(lm_goals, data.frame(home_away = factor("Away", levels = c("Away", "Home")),
                                               opponent_rank = rank_grid),
                          interval = "prediction")[, "lwr"])
plot(jitter(matches$opponent_rank, 0.4), jitter(matches$goals_scored, 0.3),
     pch = 19, col = adjustcolor(venue_cols[as.character(matches$home_away)], 0.7),
     ylim = c(lm_lwr_min - 0.3, 8.5), xlab = "Opponent final rank (1 = best)",
     ylab = "Goals scored by Ashford",
     main = "Goals: normal linear model vs Poisson GLM")
rect(par("usr")[1], par("usr")[3], par("usr")[2], 0, col = "grey92", border = NA)
points(jitter(matches$opponent_rank, 0.4), jitter(matches$goals_scored, 0.3),
       pch = 19, col = adjustcolor(venue_cols[as.character(matches$home_away)], 0.7))
for (v in c("Away", "Home")) {
  nd <- data.frame(home_away = factor(v, levels = c("Away", "Home")),
                   opponent_rank = rank_grid)
  pi_lm <- predict(lm_goals, nd, interval = "prediction")
  lines(rank_grid, pi_lm[, "fit"], col = venue_cols[v], lwd = 2, lty = 2)
  if (v == "Away") lines(rank_grid, pi_lm[, "lwr"], col = venue_cols[v], lty = 3)
  lines(rank_grid, predict(pois_glm, nd, type = "response"), col = venue_cols[v], lwd = 3)
}
abline(h = 0, lty = 3)
text(12, lm_lwr_min / 2, "impossible region (goals < 0)", cex = 0.8, col = "grey40")
legend("topleft", bty = "n", cex = 0.85,
       lwd = c(1, 1, 2, 3, 1), lty = c(0, 0, 2, 1, 3), pch = c(19, 19, NA, NA, NA),
       col = c(venue_cols, "black", "black", venue_cols["Away"]),
       legend = c("Away", "Home", "Normal LM mean", "Poisson GLM mean",
                  "LM 95% prediction limit (away)"))
dev.off()


# ============================================================================
# 8. Key results in one place (copy into the decisions log)
# ============================================================================
cat("\n================ WEEK 3 KEY RESULTS ================\n")
cat("Responses: minutes (Normal), injured (Binomial), goals (Poisson)\n")
cat("LPM: fitted probabilities range", round(range(fitted(lpm)), 3),
    "with", sum(fitted(lpm) < 0), "below 0\n")
cat("Goals variance away / home:", round(tapply(matches$goals_scored, matches$home_away, var), 2), "\n")
cat("prev_injuries dispersion index (var/mean):",
    round(var(players$prev_injuries) / mean(players$prev_injuries), 2), "\n")
cat("Normal LM = Gaussian GLM (coefficients equal):",
    isTRUE(all.equal(coef(fit_lm), coef(fit_glm))), "\n")
cat("IWLS by hand matches glm() - Poisson:",
    isTRUE(all.equal(pois_hand$beta, coef(pois_glm), tolerance = 1e-6, check.attributes = FALSE)),
    "| Binomial:",
    isTRUE(all.equal(bin_hand$beta, coef(bin_glm), tolerance = 1e-6, check.attributes = FALSE)), "\n")
cat("Poisson home rate ratio:", round(exp(coef(pois_glm))["home_awayHome"], 2), "\n")
cat("Logistic odds ratios (age, load, prev):",
    round(exp(coef(bin_glm))[-1], 3), "\n")
cat("Figures saved in:", normalizePath(out_dir), "\n")
cat("====================================================\n")

sessionInfo()
