###############################################################################
# MTH6134 Statistical Modelling II - Group project
# Week 6 PC session: Poisson regression (lectured in Week 5)
#
# Data Brief task for this week:
#   "Consider a count outcome and fit a model for it."
#
# Count outcomes used:
#   1. goals_scored / goals_conceded by Ashford (46 matches)       - main Q2 analysis
#   2. prev_injuries per player (620 players)                      - overdispersion
#   3. injuries per age-band x training-load cell, with an OFFSET  - rate ratios
#   4. injuries per club (24 clubs), with an offset                - funnel plot
#
# Follows the Week 5 notes (log-linear models, overdispersion, quasi-
# Poisson, negative binomial, offsets and rate ratios), the Week 5 lecture
# R code (tortoises, polyps, train collisions) and the Week 6 practical
# (AIDS: log vs sqrt link; atomic bomb survivors: offset + interaction).
#
# Sections
#   0. Setup and data
#   1. The count outcomes: mean vs variance
#   2. Goals scored: Poisson log-linear model, LRTs, rate ratios
#   3. Log vs square-root link (AIDS practical)
#   4. Goodness of fit and overdispersion: Pearson phi, quasi-Poisson, NB
#   5. Goals conceded: the same model, and underdispersion
#   6. prev_injuries: an overdispersed count (polyps / tortoise examples)
#   7. Rates with an offset: injuries per player-season (atomic bomb practical)
#   8. Club injury rates with an offset: a funnel plot
#   9. Figures (three PNGs in outputs/)
#  10. Key results in one place
###############################################################################


# ============================================================================
# 0. Setup and data
# ============================================================================

library(MASS)    # glm.nb() for the negative binomial model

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
venue_cols <- c(Away = "grey45", Home = "#d95f02")
load_cols  <- c("#2166ac", "#67a9cf", "#969696", "#ef8a62", "#b2182b")

players <- read.csv(players_file, header = TRUE)
matches <- read.csv(matches_file, header = TRUE)
players$team      <- factor(players$team)
players$position  <- factor(players$position, levels = c("GK", "DEF", "MID", "FWD"))
matches$home_away <- factor(matches$home_away, levels = c("Away", "Home"))

# Pearson dispersion estimate: phi-hat = X^2 / residual df
dispersion <- function(fit) sum(residuals(fit, type = "pearson")^2) / df.residual(fit)

# Rate ratios with profile-likelihood CIs (exp of coefficients)
rate_ratios <- function(fit, digits = 3) {
  round(cbind(RR = exp(coef(fit)), exp(suppressMessages(confint(fit)))), digits)
}


# ============================================================================
# 1. The count outcomes: mean vs variance
# ============================================================================
# Log-linear model: log E(Y) = x'beta,  Y ~ Poisson(mu), Var(Y) = mu (phi = 1).
# First look: for a Poisson, variance = mean.
counts <- list(goals_scored   = matches$goals_scored,
               goals_conceded = matches$goals_conceded,
               prev_injuries  = players$prev_injuries)
t(sapply(counts, function(y) c(n = length(y), mean = mean(y), var = var(y),
                               var_over_mean = var(y) / mean(y),
                               zeros = sum(y == 0),
                               poisson_zeros = length(y) * dpois(0, mean(y)))))
# These are MARGINAL checks: a model with covariates can explain part of
# the extra variance, so the real test is the dispersion after fitting.


# ============================================================================
# 2. Goals scored: Poisson log-linear model
# ============================================================================
# Random: Y_i ~ Poisson(mu_i); systematic: eta_i = b0 + b1*Home + b2*rank;
# link: log(mu_i) = eta_i. Every match is 90 minutes, so no offset needed.
gs_full <- glm(goals_scored ~ home_away * opponent_rank, family = poisson, data = matches)
gs_fit  <- glm(goals_scored ~ home_away + opponent_rank, family = poisson, data = matches)

anova(gs_fit, gs_full, test = "Chisq")    # interaction not needed
summary(gs_fit)
drop1(gs_fit, test = "Chisq")             # LRT for each main effect

# Is a straight line in rank adequate? Compare with rank bands (not nested,
# so compare deviances/AIC informally) and with a quadratic (nested: LRT)
matches$rank_band <- cut(matches$opponent_rank, c(0, 8, 16, 24),
                         labels = c("Top 8", "Middle 8", "Bottom 8"))
gs_bands <- glm(goals_scored ~ home_away + rank_band, family = poisson, data = matches)
gs_quad  <- glm(goals_scored ~ home_away + opponent_rank + I(opponent_rank^2),
                family = poisson, data = matches)
c(linear_AIC = AIC(gs_fit), bands_AIC = AIC(gs_bands))
anova(gs_fit, gs_quad, test = "Chisq")

# Rate ratios: exp(beta) multiplies the expected number of goals
rate_ratios(gs_fit)
# - Home: Ashford's expected goals at home are exp(b1) times those away
# - opponent_rank: each place lower the opponent finished multiplies the
#   expected goals by exp(b2); over the whole table (rank 1 vs 24):
b_rank <- coef(gs_fit)["opponent_rank"]
exp(23 * b_rank)
exp(5 * b_rank)          # per 5 places

# Expected goals with 95% CIs (built on the log scale, then exponentiated)
grid <- expand.grid(home_away = factor(c("Away", "Home"), levels = c("Away", "Home")),
                    opponent_rank = c(1, 12, 24))
pr <- predict(gs_fit, newdata = grid, type = "link", se.fit = TRUE)
grid$expected_goals <- exp(pr$fit)
grid$lwr <- exp(pr$fit - 1.96 * pr$se.fit)
grid$upr <- exp(pr$fit + 1.96 * pr$se.fit)
grid$P_scores_0 <- dpois(0, grid$expected_goals)   # chance of a blank
round(grid[, -(1:2)], 3)
grid


# ============================================================================
# 3. Log vs square-root link (AIDS practical)
# ============================================================================
# log link:  mu = exp(eta)  -> multiplicative effects (rate ratios)
# sqrt link: mu = eta^2     -> additive effects on the sqrt scale
gs_sqrt <- glm(goals_scored ~ home_away + opponent_rank,
               family = poisson(link = "sqrt"), data = matches)
summary(gs_sqrt)
c(log_deviance = deviance(gs_fit), sqrt_deviance = deviance(gs_sqrt),
  log_AIC = AIC(gs_fit), sqrt_AIC = AIC(gs_sqrt))
# Here the log link fits slightly better (opposite to the AIDS data) and
# gives rate ratios, so keep it.
# Aside: with the sqrt link the IWLS weights are (dmu/deta)^2 / V(mu) =
# (2 eta)^2 / eta^2 = 4 for every observation - constant, because sqrt is
# the variance-stabilising transformation for the Poisson. So the standard
# errors depend only on X:
all.equal(sqrt(diag(vcov(gs_sqrt))),
          sqrt(diag(solve(crossprod(model.matrix(gs_sqrt))) / 4)))


# ============================================================================
# 4. Goodness of fit and overdispersion
# ============================================================================
# Deviance GOF: D ~ chi^2_{n-p} (rough here: all fitted means < 5)
c(D = deviance(gs_fit), df = df.residual(gs_fit),
  p = pchisq(deviance(gs_fit), df.residual(gs_fit), lower.tail = FALSE))
sum(fitted(gs_fit) < 5)

# Pearson dispersion: phi-hat = X^2 / (n - p). Near 1 = no overdispersion.
phi_gs <- dispersion(gs_fit)
phi_gs

# Quasi-Poisson: same estimates, SEs multiplied by sqrt(phi-hat), t-tests
gs_quasi <- glm(goals_scored ~ home_away + opponent_rank,
                family = quasipoisson, data = matches)
round(cbind(poisson_se = sqrt(diag(vcov(gs_fit))),
            quasi_se   = sqrt(diag(vcov(gs_quasi))),
            ratio      = sqrt(diag(vcov(gs_quasi))) / sqrt(diag(vcov(gs_fit)))), 4)
sqrt(summary(gs_quasi)$dispersion)       # = the ratio above

# Negative binomial: Var(Y) = mu + mu^2 / theta. Large theta -> Poisson.
gs_nb <- suppressWarnings(glm.nb(goals_scored ~ home_away + opponent_rank, data = matches))
c(theta = gs_nb$theta, se_theta = gs_nb$SE.theta)
round(rbind(poisson = coef(gs_fit), negbin = coef(gs_nb)), 4)
c(AIC_poisson = AIC(gs_fit), AIC_negbin = AIC(gs_nb))
# Large theta, identical estimates, higher AIC: the extra NB parameter is
# not needed. Conclusion: plain Poisson is adequate for goals scored.
# (Influence of the 8-0 match was checked in the week 5 script.)


# ============================================================================
# 5. Goals conceded
# ============================================================================
gc_fit <- glm(goals_conceded ~ home_away + opponent_rank, family = poisson, data = matches)
summary(gc_fit)
drop1(gc_fit, test = "Chisq")
anova(gc_fit, update(gc_fit, . ~ . + home_away:opponent_rank), test = "Chisq")
rate_ratios(gc_fit)
phi_gc <- dispersion(gc_fit)
phi_gc
# phi < 1: UNDERdispersion (goals conceded vary less than a Poisson). A
# quasi-Poisson fit would SHRINK the standard errors and make the effects
# look stronger. Keeping the plain Poisson is the conservative choice.
gc_quasi <- glm(goals_conceded ~ home_away + opponent_rank,
                family = quasipoisson, data = matches)
round(cbind(poisson_p = summary(gc_fit)$coefficients[, "Pr(>|z|)"],
            quasi_p   = summary(gc_quasi)$coefficients[, "Pr(>|t|)"]), 4)


# ============================================================================
# 6. prev_injuries: an overdispersed count
# ============================================================================
# prev_injuries is mainly an EXPLANATORY variable (it is measured before the
# season), but it is a good count to practise overdispersion on: does
# anything about a player predict his injury history?
pi_fit <- glm(prev_injuries ~ age + position + training_load + bmi,
              family = poisson, data = players)
summary(pi_fit)
c(D = deviance(pi_fit), df = df.residual(pi_fit),
  p = pchisq(deviance(pi_fit), df.residual(pi_fit), lower.tail = FALSE))
phi_pi <- dispersion(pi_fit)
phi_pi        # > 1: overdispersion. Poisson SEs are too small.

pi_quasi <- glm(prev_injuries ~ age + position + training_load + bmi,
                family = quasipoisson, data = players)
pi_nb    <- glm.nb(prev_injuries ~ age + position + training_load + bmi, data = players)
summary(pi_nb)
c(theta = pi_nb$theta, se_theta = pi_nb$SE.theta)

# Compare the three: same (or near) estimates, different uncertainty
round(cbind(poisson_se = sqrt(diag(vcov(pi_fit))),
            quasi_se   = sqrt(diag(vcov(pi_quasi))),
            negbin_se  = sqrt(diag(vcov(pi_nb)))), 4)

# With overdispersion, use F-tests (quasi) or the NB LRT, not chi^2 on the Poisson
drop1(pi_quasi, test = "F")
anova(glm.nb(prev_injuries ~ 1, data = players), pi_nb)
c(AIC_poisson = AIC(pi_fit), AIC_negbin = AIC(pi_nb))

# Is there extra variation between clubs?
anova(glm(prev_injuries ~ 1, family = quasipoisson, data = players),
      glm(prev_injuries ~ team, family = quasipoisson, data = players), test = "F")
# Conclusion: injury history is not explained by age, position, load,
# BMI or club - it behaves like an overdispersed count with more zeros
# than a Poisson (see figure 1). That supports using it as an explanatory
# variable for injury this season rather than modelling it as a response.


# ============================================================================
# 7. Rates with an offset (atomic bomb practical)
# ============================================================================
# Group players into age-band x training-load cells. Response: number of
# injured players in the cell. Exposure: number of players (or total
# minutes / 90). Model:
#   log(mu) = log(exposure) + x'beta   ->   exp(beta) = RATE RATIO
players$age_band <- cut(players$age, c(16, 21, 24, 27, 30, 36))
cells <- aggregate(cbind(injured, minutes_played) ~ age_band + training_load,
                   data = players, FUN = sum)
cells$players <- aggregate(injured ~ age_band + training_load, data = players,
                           FUN = length)$injured
cells$games   <- cells$minutes_played / 90           # 90-minute games played
cells$age_mid <- c(19, 23, 26, 29, 33)[as.integer(cells$age_band)] - 25   # centred
cells$load_c  <- cells$training_load - 3
nrow(cells); sum(cells$players < 5)                  # sparse cells to note
head(cells)

# (a) Factor model with interaction = saturated here, so start additive
rate_add <- glm(injured ~ offset(log(players)) + age_band + factor(training_load),
                family = poisson, data = cells)
summary(rate_add)
c(D = deviance(rate_add), df = df.residual(rate_add),
  p = pchisq(deviance(rate_add), df.residual(rate_add), lower.tail = FALSE),
  phi = dispersion(rate_add))

# (b) Linear-by-linear interaction, as in the binomial model of week 4
rate_lin <- glm(injured ~ offset(log(players)) + age_mid + load_c,
                family = poisson, data = cells)
rate_int <- glm(injured ~ offset(log(players)) + age_mid * load_c,
                family = poisson, data = cells)
anova(rate_lin, rate_int, test = "Chisq")
rate_ratios(rate_int)
# The interaction appears again with a completely different model
# (Poisson rate model on grouped cells vs binomial on individual players).

# (c) Different exposure: per 90 minutes played instead of per player.
#     Older or harder-training players may simply play more.
rate_int_90 <- glm(injured ~ offset(log(games)) + age_mid * load_c,
                   family = poisson, data = cells)
anova(update(rate_int_90, . ~ . - age_mid:load_c), rate_int_90, test = "Chisq")
round(rbind(per_player = coef(rate_int), per_90_minutes = coef(rate_int_90)), 4)
# Same story: the interaction is not an artefact of playing time.

# Estimated injury rate (per player-season) at age 25, load 3:
exp(coef(rate_int)["(Intercept)"])
# Rate ratio for 5 more years of age at each training load:
sapply(1:5, function(L) exp(5 * (coef(rate_int)["age_mid"] +
                                 coef(rate_int)["age_mid:load_c"] * (L - 3))))
# Note: with an injury rate of ~19% the Poisson rate ratio is close to, but
# smaller than, the binomial odds ratio (odds ratios exaggerate risk ratios
# when the outcome is not rare).


# ============================================================================
# 8. Club injury rates with an offset: a funnel plot
# ============================================================================
clubs <- aggregate(cbind(injured, minutes_played) ~ team, data = players, FUN = sum)
clubs$players <- as.vector(table(players$team)[as.character(clubs$team)])
club_null <- glm(injured ~ offset(log(players)), family = poisson, data = clubs)
c(D = deviance(club_null), df = df.residual(club_null),
  p = pchisq(deviance(club_null), df.residual(club_null), lower.tail = FALSE),
  phi = dispersion(club_null))
# No more variation between clubs than chance (phi near 1): no evidence of
# a club effect. Revisit with a random effect in week 11.

# Do club-average load and age explain club rates?
clubs$mean_load <- as.vector(tapply(players$training_load, players$team, mean)[as.character(clubs$team)])
clubs$mean_age  <- as.vector(tapply(players$age, players$team, mean)[as.character(clubs$team)])
club_cov <- glm(injured ~ offset(log(players)) + mean_load + mean_age,
                family = poisson, data = clubs)
anova(club_null, club_cov, test = "Chisq")

# Any single club outside the Poisson 95% limits? With 24 clubs we expect
# about 24 x 0.05 = 1.2 outside by chance alone, so one is not evidence of
# a genuinely high-risk club unless it is also outside the 99.8% limits.
overall_rate <- sum(clubs$injured) / sum(clubs$players)
clubs$lim95_upr  <- qpois(0.975, overall_rate * clubs$players)
clubs$lim998_upr <- qpois(0.999, overall_rate * clubs$players)
clubs[clubs$injured > clubs$lim95_upr, c("team", "injured", "players", "lim95_upr", "lim998_upr")]


# ============================================================================
# 9. Figures
# ============================================================================

# Expected frequency of each count under a fitted model: sum over
# observations of P(Y_i = k) (a "hanging rootogram" in table form)
expected_freq <- function(mu, kmax, theta = NULL) {
  sapply(0:kmax, function(k) {
    if (is.null(theta)) sum(dpois(k, mu)) else sum(dnbinom(k, size = theta, mu = mu))
  })
}

# ---- FIGURE 1: observed vs fitted count distributions ---------------------------
save_png("w6_dist_counts.png", width = 1500, height = 1000)
par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3.5, 1))

kmax <- max(matches$goals_scored)
obs <- table(factor(matches$goals_scored, levels = 0:kmax))
barplot(rbind(Observed = obs, Poisson = expected_freq(fitted(gs_fit), kmax)),
        beside = TRUE, col = c("grey30", "#d95f02"), border = "white", names.arg = 0:kmax,
        xlab = "Goals scored in a match", ylab = "Number of matches",
        main = sprintf("Goals scored: observed vs Poisson model\n(phi-hat = %.2f)", phi_gs))
legend("topright", fill = c("grey30", "#d95f02"), bty = "n",
       legend = c("Observed", "Fitted Poisson (home + rank)"))

kmax <- max(matches$goals_conceded)
obs <- table(factor(matches$goals_conceded, levels = 0:kmax))
barplot(rbind(Observed = obs, Poisson = expected_freq(fitted(gc_fit), kmax)),
        beside = TRUE, col = c("grey30", "#d95f02"), border = "white", names.arg = 0:kmax,
        xlab = "Goals conceded in a match", ylab = "Number of matches",
        main = sprintf("Goals conceded: observed vs Poisson model\n(phi-hat = %.2f: underdispersed)", phi_gc))
legend("topright", fill = c("grey30", "#d95f02"), bty = "n",
       legend = c("Observed", "Fitted Poisson (home + rank)"))

kmax <- max(players$prev_injuries)
obs <- table(factor(players$prev_injuries, levels = 0:kmax))
barplot(rbind(Observed = obs,
              Poisson = expected_freq(fitted(pi_fit), kmax),
              NegBin  = expected_freq(fitted(pi_nb), kmax, theta = pi_nb$theta)),
        beside = TRUE, col = c("grey30", "#d95f02", "#7570b3"), border = "white",
        names.arg = 0:kmax, xlab = "Injuries in prior 3 seasons", ylab = "Number of players",
        main = sprintf("prev_injuries: Poisson vs negative binomial\n(phi-hat = %.2f, theta-hat = %.1f)",
                       phi_pi, pi_nb$theta))
legend("topright", fill = c("grey30", "#d95f02", "#7570b3"), bty = "n",
       legend = c("Observed", "Poisson", "Negative binomial"))

kmax <- max(clubs$injured)
obs <- table(factor(clubs$injured, levels = 0:kmax))
barplot(rbind(Observed = obs, Poisson = expected_freq(fitted(club_null), kmax)),
        beside = TRUE, col = c("grey30", "#d95f02"), border = "white", names.arg = 0:kmax,
        xlab = "Injured players in the club", ylab = "Number of clubs",
        main = sprintf("Injuries per club: observed vs Poisson\n(phi-hat = %.2f)", dispersion(club_null)))
legend("topright", fill = c("grey30", "#d95f02"), bty = "n",
       legend = c("Observed", "Poisson, offset = squad size"))
dev.off()

# ---- FIGURE 2: the goals models -------------------------------------------------
save_png("w6_goals_model.png", width = 1600, height = 600)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))

# (a) Expected goals scored vs opponent rank, with 95% CI bands
rank_grid <- 1:24
plot(jitter(matches$opponent_rank, 0.3), jitter(matches$goals_scored, 0.3), pch = 19,
     col = adjustcolor(venue_cols[as.character(matches$home_away)], 0.7),
     xlab = "Opponent final rank (1 = best)", ylab = "Goals scored by Ashford",
     main = "Goals scored: Poisson fit with 95% CIs", ylim = c(0, 8.5))
for (v in c("Away", "Home")) {
  nd <- data.frame(home_away = factor(v, levels = c("Away", "Home")), opponent_rank = rank_grid)
  pr <- predict(gs_fit, nd, type = "link", se.fit = TRUE)
  polygon(c(rank_grid, rev(rank_grid)),
          exp(c(pr$fit - 1.96 * pr$se.fit, rev(pr$fit + 1.96 * pr$se.fit))),
          col = adjustcolor(venue_cols[v], 0.2), border = NA)
  lines(rank_grid, exp(pr$fit), col = venue_cols[v], lwd = 3)
  lines(rank_grid, predict(gs_sqrt, nd, type = "response"), col = venue_cols[v], lwd = 2, lty = 3)
}
legend("topleft", bty = "n", cex = 0.85, lwd = c(3, 3, 2), lty = c(1, 1, 3),
       col = c(venue_cols, "black"), legend = c("Away (log link)", "Home (log link)", "sqrt link"))

# (b) Expected goals conceded
plot(jitter(matches$opponent_rank, 0.3), jitter(matches$goals_conceded, 0.3), pch = 19,
     col = adjustcolor(venue_cols[as.character(matches$home_away)], 0.7),
     xlab = "Opponent final rank (1 = best)", ylab = "Goals conceded by Ashford",
     main = "Goals conceded: Poisson fit with 95% CIs", ylim = c(0, 3.5))
for (v in c("Away", "Home")) {
  nd <- data.frame(home_away = factor(v, levels = c("Away", "Home")), opponent_rank = rank_grid)
  pr <- predict(gc_fit, nd, type = "link", se.fit = TRUE)
  polygon(c(rank_grid, rev(rank_grid)),
          exp(c(pr$fit - 1.96 * pr$se.fit, rev(pr$fit + 1.96 * pr$se.fit))),
          col = adjustcolor(venue_cols[v], 0.2), border = NA)
  lines(rank_grid, exp(pr$fit), col = venue_cols[v], lwd = 3)
}
legend("topright", bty = "n", cex = 0.85, lwd = 3, col = venue_cols, legend = names(venue_cols))

# (c) Rate ratios: Poisson vs quasi-Poisson CIs (Wald, for comparability)
rr_rows <- function(fit, label) {
  est <- coef(fit)[-1]; se <- sqrt(diag(vcov(fit)))[-1]
  mult <- c(home_awayHome = 1, opponent_rank = 5)     # rank per 5 places
  data.frame(label = paste(label, c("Home vs away", "Rank +5 places")),
             RR = exp(mult * est), lwr = exp(mult * (est - 1.96 * se)),
             upr = exp(mult * (est + 1.96 * se)))
}
rr <- rbind(rr_rows(gs_fit, "Scored:"), rr_rows(gs_quasi, "Scored (quasi):"),
            rr_rows(gc_fit, "Conceded:"), rr_rows(gc_quasi, "Conceded (quasi):"))
yy <- rev(seq_len(nrow(rr)))
plot(rr$RR, yy, log = "x", pch = 15, cex = 1.4, xlim = range(c(rr$lwr, rr$upr)),
     yaxt = "n", ylab = "", xlab = "Rate ratio (log scale, 95% CI)",
     main = "Rate ratios: Poisson vs quasi-Poisson",
     col = rep(c("#d95f02", "#d95f02", "grey30", "grey30"), each = 2))
segments(rr$lwr, yy, rr$upr, yy, lwd = 2,
         col = rep(c("#d95f02", "#d95f02", "grey30", "grey30"), each = 2))
axis(2, at = yy, labels = rr$label, las = 1, cex.axis = 0.7)
abline(v = 1, lty = 2)
dev.off()

# ---- FIGURE 3: rates with an offset ---------------------------------------------
# (the load-5 curve above age ~31 rests on very few players: extrapolation)
save_png("w6_rates_offset.png", width = 1400, height = 600)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))

# (a) Observed injury rate per player by age band, one line per load,
#     with the fitted rate-model curves
age_mids <- c(19, 23, 26, 29, 33)
plot(NULL, xlim = c(17, 35), ylim = c(0, 0.9), xlab = "Age (band midpoint)",
     ylab = "Injuries per player-season", main = "Injury rate: observed (points) and\nPoisson rate model with offset (lines)")
age_grid <- seq(17, 35, by = 0.5)
for (L in 1:5) {
  sub <- cells[cells$training_load == L, ]
  points(age_mids[as.integer(sub$age_band)], sub$injured / sub$players,
         pch = 19, col = load_cols[L], cex = sqrt(sub$players) / 3)
  nd <- data.frame(age_mid = age_grid - 25, load_c = L - 3, players = 1)
  lines(age_grid, predict(rate_int, nd, type = "response"), col = load_cols[L], lwd = 2.5)
}
legend("topleft", bty = "n", lwd = 2.5, pch = 19, col = load_cols,
       legend = paste("Load", 1:5), cex = 0.85, title = "Point size = players in cell")

# (b) Funnel plot for clubs: rate vs exposure with Poisson 95% limits
x_grid <- seq(min(clubs$players) - 1, max(clubs$players) + 1, by = 0.1)
plot(clubs$players, clubs$injured / clubs$players, pch = 19, cex = 1.3,
     ylim = c(0, max(0.65, max(clubs$injured / clubs$players) + 0.05)),
     xlab = "Squad size (exposure)", ylab = "Injured players per squad member",
     main = "Club injury rates: funnel plot\n(95% and 99.8% Poisson limits)")
for (q in list(c(0.025, 0.975), c(0.001, 0.999))) {
  lty <- if (q[1] == 0.025) 2 else 3
  lines(x_grid, qpois(q[1], overall_rate * x_grid) / x_grid, lty = lty, col = "red")
  lines(x_grid, qpois(q[2], overall_rate * x_grid) / x_grid, lty = lty, col = "red")
}
abline(h = overall_rate, lwd = 2)
out <- clubs$injured > qpois(0.975, overall_rate * clubs$players) |
       clubs$injured < qpois(0.025, overall_rate * clubs$players)
if (any(out)) text(clubs$players[out], (clubs$injured / clubs$players)[out],
                   as.character(clubs$team[out]), pos = 4, cex = 0.75)
dev.off()


# ============================================================================
# 10. Key results in one place (copy into the decisions log)
# ============================================================================
rr_gs <- rate_ratios(gs_fit); rr_gc <- rate_ratios(gc_fit)
cat("\n================ WEEK 6 KEY RESULTS ================\n")
cat("GOALS SCORED ~ home_away + opponent_rank (Poisson, log link)\n")
cat("  Home RR", rr_gs["home_awayHome", 1], "(", rr_gs["home_awayHome", 2], "-", rr_gs["home_awayHome", 3], ")\n")
cat("  Rank RR per place", rr_gs["opponent_rank", 1], "; rank 24 vs 1:", round(exp(23 * b_rank), 2), "\n")
cat("  Interaction LRT p =", signif(anova(gs_fit, gs_full, test = "Chisq")$"Pr(>Chi)"[2], 3), "\n")
cat("  Deviance", round(deviance(gs_fit), 2), "on", df.residual(gs_fit), "df; phi-hat", round(phi_gs, 2),
    "; NB theta", round(gs_nb$theta, 1), "\n")
cat("  log vs sqrt link deviance:", round(deviance(gs_fit), 2), "vs", round(deviance(gs_sqrt), 2), "\n")
cat("GOALS CONCEDED: Home RR", rr_gc["home_awayHome", 1], "(", rr_gc["home_awayHome", 2], "-",
    rr_gc["home_awayHome", 3], "); phi-hat", round(phi_gc, 2), "(underdispersed)\n")
cat("PREV_INJURIES: phi-hat", round(phi_pi, 2), "; NB theta", round(pi_nb$theta, 2),
    "; no covariate predicts it\n")
cat("RATE MODEL (offset log players): age x load LRT p =",
    signif(anova(rate_lin, rate_int, test = "Chisq")$"Pr(>Chi)"[2], 3), "\n")
cat("CLUBS: phi-hat", round(dispersion(club_null), 2), "- no evidence of club differences\n")
cat("Figures saved in:", normalizePath(out_dir), "\n")
cat("====================================================\n")

sessionInfo()
