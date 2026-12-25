#!/usr/bin/env Rscript
# Group report: every number, table and figure in report.tex comes from here.
#
#   cd reports/group && Rscript report.R
#
# The script is self-contained. It reads league_players.csv and
# ashford_matches.csv from the top of the shared workspace, or from the
# working directory if they have been copied next to this file. Each printed
# result is also saved to output/<name>.txt and each figure to figures/.
# Packages: MASS, nnet and survival ship with R; lme4 must be installed.
# Run with R 4.6.1 and lme4 2.1.0.

library(survival)
library(lme4)
options(width = 80, show.signif.stars = FALSE)

data_dir <- if (file.exists("league_players.csv")) "." else "../.."
players <- read.csv(file.path(data_dir, "league_players.csv"))
matches <- read.csv(file.path(data_dir, "ashford_matches.csv"))
dir.create("output", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
missing_values <- c(players = sum(is.na(players)), matches = sum(is.na(matches)))

# Reference levels: defenders are the largest position group and Away is the
# baseline for a home advantage. Age is centred at 25 and training load at 3.
players$team <- factor(players$team)
players$position <- factor(players$position, levels = c("DEF", "MID", "FWD", "GK"))
players$age_c <- players$age - 25
players$load_c <- players$training_load - 3
matches$home_away <- factor(matches$home_away, levels = c("Away", "Home"))
matches$opponent <- factor(matches$opponent_rank)
matches$result <- cut(matches$goals_scored - matches$goals_conceded,
                      breaks = c(-Inf, -1, 0, Inf),
                      labels = c("Loss", "Draw", "Win"), ordered_result = TRUE)

# ---- helpers ---------------------------------------------------------

# Print x under a heading and save what was printed to output/<name>.txt.
out <- function(x, name) {
  lines <- capture.output(print(x))
  writeLines(lines, file.path("output", paste0(name, ".txt")))
  cat("\n== ", name, " ==\n", sep = "")
  cat(lines, sep = "\n")
}

# Likelihood-ratio test of a smaller model against a larger one.
lrt <- function(small, big) {
  chisq <- as.numeric(2 * (logLik(big) - logLik(small)))
  df <- attr(logLik(big), "df") - attr(logLik(small), "df")
  c(chisq = chisq, df = df, p = pchisq(chisq, df, lower.tail = FALSE))
}

# Estimate and Wald 95% interval for the linear combination w of est, where V
# is the covariance matrix of est. The interval is formed on the model scale
# and then transformed (exp for ratios, plogis for probabilities).
lincom <- function(est, V, w, transform = exp) {
  e <- sum(w * est)
  se <- sqrt(drop(t(w) %*% V %*% w))
  transform(c(estimate = e, lower = e - 1.96 * se, upper = e + 1.96 * se))
}

# Cook's distance guide used in the module: 8 / (n - 2p).
cook_guide <- function(fit) 8 / (nobs(fit) - 2 * length(coef(fit)))

# Colours. Blue and orange separate two groups; grey is the neutral middle of
# loss, draw, win; the three blues order training load from light to dark.
blue <- "#2a78d6"
orange <- "#eb6834"
ink <- "#52514e"
pal_result <- c(Loss = orange, Draw = "#c9c8c1", Win = blue)
pal_load <- c("#86b6ef", "#2a78d6", "#0d366b")

# Open figures/<name>.pdf at the text width of the report (17 cm).
fig <- function(name, height, panels, widths = rep(1, panels)) {
  pdf(file.path("figures", paste0(name, ".pdf")), width = 6.7, height = height,
      pointsize = 10)
  layout(matrix(seq_len(panels), nrow = 1), widths = widths)
  par(mar = c(3.2, 3.3, 1.5, 0.6), mgp = c(2.1, 0.55, 0), tcl = -0.25,
      bty = "l", las = 1, cex = 0.74, cex.main = 1, font.main = 1,
      col.axis = ink, col.lab = ink)
}

# ======================================================================
# Section 2. Data and exploratory analysis
# ======================================================================

out(missing_values, "eda-missing")
out(summary(players[, c("age", "minutes_played", "training_load",
                        "prev_injuries", "bmi")]), "eda-summary")
out(table(players$position), "eda-position")
out(table(training_load = players$training_load), "eda-load")
out(rbind(players = table(players$prev_injuries),
          injury_rate = round(tapply(players$injured, players$prev_injuries, mean), 3)),
    "eda-previous-injuries")
out(c(players = nrow(players), clubs = nlevels(players$team),
      injured = sum(players$injured), rate = round(mean(players$injured), 3),
      no_previous_injury = round(mean(players$prev_injuries == 0), 3)),
    "eda-injury")

# Injury rate by age band and training load band (Figure 1a).
players$age_band <- cut(players$age, c(16, 22, 25, 28, 36),
                        labels = c("17-22", "23-25", "26-28", "29-36"))
players$load_band <- factor(ifelse(players$training_load >= 4, "4-5", "1-3"))
band_n <- with(players, table(age = age_band, load = load_band))
band_injured <- with(players, tapply(injured, list(age = age_band, load = load_band), sum))
out(list(players = band_n, injured = band_injured,
         rate = round(band_injured / band_n, 2)), "eda-injury-by-age-load")

# Position and injury: chi-squared test of association.
chi <- chisq.test(table(players$position, players$injured))
out(c(chisq = unname(chi$statistic), df = unname(chi$parameter), p = chi$p.value,
      smallest_expected = min(chi$expected)), "eda-position-injury")

# Matches: results and goals by venue. Each opponent appears once at home and
# once away, and the one rank missing from 1 to 24 is Ashford's own.
out(table(venue = matches$home_away, result = matches$result), "eda-results")
out(aggregate(cbind(goals_scored, goals_conceded) ~ home_away, matches,
              function(x) c(total = sum(x), mean = round(mean(x), 2))), "eda-goals")
out(list(matches_per_opponent = table(table(matches$opponent_rank)),
         once_at_each_venue = all(table(matches$opponent_rank, matches$home_away) == 1),
         ashford_rank = setdiff(1:24, matches$opponent_rank)), "eda-opponents")

# Minutes played, and the pile-up at 3960.
cap <- 3960
players$capped <- players$minutes_played == cap
out(rbind(mean_minutes = round(tapply(players$minutes_played, players$position, mean)),
          players = table(players$position),
          at_3960 = tapply(players$capped, players$position, sum)), "eda-minutes-position")
out(rbind(mean_minutes = round(tapply(players$minutes_played, players$training_load, mean))),
    "eda-minutes-load")
out(c(correlation_minutes_load = round(cor(players$minutes_played, players$training_load), 2),
      at_3960 = sum(players$capped),
      next_highest = max(players$minutes_played[!players$capped]),
      from_3800_to_3959 = sum(players$minutes_played >= 3800 & !players$capped),
      season_minutes_46_matches = 46 * 90), "eda-minutes-cap")

# ---- Figure 1 --------------------------------------------------------
fig("eda", height = 1.8, panels = 4)
par(mar = c(3.2, 3.9, 1.5, 0.4))

# (a) Injury rate with exact binomial 95% intervals.
x <- seq_len(nlevels(players$age_band))
plot(NA, xlim = c(0.6, 4.4), ylim = c(0, 0.65), xaxt = "n", xlab = "Age", ylab = "",
     main = "(a) Injury by age and load")
title(ylab = "Proportion injured", line = 2.6)
axis(1, at = x, labels = levels(players$age_band), cex.axis = 0.85, gap.axis = 0)
for (j in 1:2) {
  shift <- c(-0.08, 0.08)[j]
  colour <- c(orange, blue)[j]
  rate <- band_injured[, j] / band_n[, j]
  ci <- sapply(x, function(i) binom.test(band_injured[i, j], band_n[i, j])$conf.int)
  segments(x + shift, ci[1, ], x + shift, ci[2, ], col = colour)
  lines(x + shift, rate, col = colour)
  points(x + shift, rate, col = colour, pch = c(1, 16)[j])
}
legend("topleft", c("Load 4-5", "Load 1-3"), col = c(blue, orange), pch = c(16, 1),
       lty = 1, bty = "n", text.col = ink)

# (b) Results by venue.
counts <- t(table(matches$home_away, matches$result))
mid <- barplot(counts, beside = TRUE, col = pal_result, border = NA, ylim = c(0, 21),
               ylab = "", main = "(b) Ashford results by venue")
title(ylab = "Matches", line = 2.6)
text(mid, counts, counts, pos = 3, cex = 0.9, col = ink)
legend("top", rownames(counts), fill = pal_result, border = NA, bty = "n",
       horiz = TRUE, x.intersp = 0.4, text.col = ink)

# (c) Minutes by position, with the 3960 pile-up marked.
boxplot(minutes_played ~ position, data = players, col = "grey92", border = ink,
        pch = 16, cex = 0.5, ylim = c(0, 4600), xlab = "Position", ylab = "",
        xaxt = "n", main = "(c) Minutes by position")
axis(1, at = 1:4, labels = levels(players$position), cex.axis = 0.85, gap.axis = 0)
title(ylab = "Minutes played", line = 2.9)
abline(h = cap, lty = 2, col = ink)
text(2.5, cap, "3960", pos = 3, offset = 0.3, cex = 0.9, col = ink)

# (d) Minutes by training load.
boxplot(minutes_played ~ training_load, data = players, col = "grey92", border = ink,
        pch = 16, cex = 0.5, ylim = c(0, 4600), xlab = "Training load", ylab = "",
        main = "(d) Minutes by training load")
title(ylab = "Minutes played", line = 2.9)
abline(h = cap, lty = 2, col = ink)
invisible(dev.off())

# ======================================================================
# Section 3. Question 1: injury risk (logistic regression)
# ======================================================================

fit_main <- glm(injured ~ age_c + load_c + prev_injuries,
                family = binomial, data = players)
fit_all <- update(fit_main, . ~ . + position + bmi)
# Product interaction: the load effect changes linearly with age at all ages.
fit_prod <- update(fit_main, . ~ . + age_c:load_c)
# Hinge: training load has no effect up to age 25 and a growing one after it.
fit_hinge <- glm(injured ~ age_c + prev_injuries + I(pmax(age_c, 0) * load_c),
                 family = binomial, data = players)
hinge <- "I(pmax(age_c, 0) * load_c)"
# Checks on the hinge model: a free load effect below 25, a load effect that
# depends on previous injuries, and differences between the 24 clubs.
fit_free <- update(fit_hinge, . ~ . + load_c)
fit_load_prev <- update(fit_hinge, . ~ . + load_c:prev_injuries)
fit_team <- update(fit_hinge, . ~ . + team)

out(round(rbind(
  "drop position and BMI" = lrt(fit_main, fit_all),
  "add age x load (product)" = lrt(fit_main, fit_prod),
  "hinge: add free load effect" = lrt(fit_hinge, fit_free),
  "hinge: add load x previous injuries" = lrt(fit_hinge, fit_load_prev),
  "hinge: add club (24 levels)" = lrt(fit_hinge, fit_team)
), 4), "q1-tests")

# Hosmer-Lemeshow test: observed and expected injuries in g groups of fitted
# risk. Returns the p-value and the table behind it.
hosmer <- function(fit, g) {
  p <- fitted(fit)
  group <- cut(p, unique(quantile(p, 0:g / g)), include.lowest = TRUE)
  observed <- tapply(fit$y, group, sum)
  expected <- tapply(p, group, sum)
  n <- tapply(p, group, length)
  x2 <- sum((observed - expected)^2 / (expected * (1 - expected / n)))
  list(p = pchisq(x2, length(n) - 2, lower.tail = FALSE),
       table = cbind(n, observed, expected))
}
hl_groups <- c(5, 8, 10, 12, 15)
hl_p <- function(fit) sapply(hl_groups, function(g) hosmer(fit, g)$p)
young <- players$age <= 21 & players$training_load >= 4
compare <- rbind(
  product = c(length(coef(fit_prod)), AIC(fit_prod), hl_p(fit_prod),
              sum(fitted(fit_prod)[young])),
  hinge = c(length(coef(fit_hinge)), AIC(fit_hinge), hl_p(fit_hinge),
            sum(fitted(fit_hinge)[young]))
)
colnames(compare) <- c("coefficients", "AIC", paste0("HL p, g=", hl_groups),
                       "young high-load expected")
out(round(compare, 3), "q1-compare")
out(c(young_high_load_players = sum(young),
      injured = sum(players$injured[young])), "q1-young")

# The age of 25 was chosen after looking at Figure 1a: AIC for other choices.
knot_aic <- sapply(20:30, function(k) {
  AIC(glm(injured ~ age_c + prev_injuries + I(pmax(age - k, 0) * load_c),
          family = binomial, data = players))
})
out(round(setNames(knot_aic, 20:30), 1), "q1-knot")

# Load effect at age 20 in the product model, and below 25 when the hinge
# model is given a free load effect there.
w_prod <- setNames(numeric(length(coef(fit_prod))), names(coef(fit_prod)))
w_prod[c("load_c", "age_c:load_c")] <- c(1, -5)
out(round(rbind(
  "product model, load +1 at age 20" = lincom(coef(fit_prod), vcov(fit_prod), w_prod),
  "free load effect below 25 (profile CI)" =
    exp(c(coef(fit_free)["load_c"], confint(fit_free)["load_c", ]))
), 2), "q1-load-when-young")
# Age at which the load effect changes sign in the product model.
out(round(25 - coef(fit_prod)[["load_c"]] / coef(fit_prod)[["age_c:load_c"]], 1),
    "q1-product-sign-change")

# Table 1: odds ratios with profile-likelihood 95% intervals. The load effect
# at a given age is (age - 25) times the hinge coefficient.
b <- coef(fit_hinge)
ci <- confint(fit_hinge)
odds <- function(term, times = 1) exp(times * c(b[term], ci[term, ]))
table1 <- rbind(
  "previous injuries +1" = odds("prev_injuries"),
  "age +5 years (load 3, or age up to 25)" = odds("age_c", 5),
  "load +1 at age 28" = odds(hinge, 3),
  "load +1 at age 30" = odds(hinge, 5),
  "load +1 at age 32" = odds(hinge, 7)
)
colnames(table1) <- c("odds_ratio", "lower", "upper")
out(round(table1, 2), "q1-odds-ratios")
out(round(coef(summary(fit_hinge)), 4), "q1-coefficients")

# Fitted risk for three example players, with 95% intervals formed on the
# logit scale.
risk <- function(fit, newdata) {
  p <- predict(fit, newdata, se.fit = TRUE)
  cbind(newdata, round(plogis(cbind(risk = p$fit, lower = p$fit - 1.96 * p$se.fit,
                                    upper = p$fit + 1.96 * p$se.fit)), 3))
}
examples <- data.frame(age_c = c(22, 30, 30) - 25, load_c = c(3, 5, 5) - 3,
                       prev_injuries = c(0, 0, 2))
out(risk(fit_hinge, examples), "q1-example-risks")

# Fit: influence and clubs.
flagged <- which(cooks.distance(fit_hinge) > cook_guide(fit_hinge))
fit_drop <- update(fit_hinge, data = players[-flagged, ])
fit_glmm <- glmer(injured ~ age_c + prev_injuries + I(pmax(age_c, 0) * load_c) +
                    (1 | team), family = binomial, data = players)
out(round(c(cook_guide = cook_guide(fit_hinge), flagged = length(flagged),
            max_cook = max(cooks.distance(fit_hinge)),
            load_or_age_30 = unname(exp(5 * b[hinge])),
            load_or_age_30_without_flagged = unname(exp(5 * coef(fit_drop)[hinge])),
            previous_or_without_flagged = unname(exp(coef(fit_drop)["prev_injuries"])),
            club_sd = attr(VarCorr(fit_glmm)$team, "stddev")[[1]]), 4), "q1-fit")

# ======================================================================
# Section 4. Question 2: match results (proportional odds) and goals (Poisson)
# ======================================================================

fit_ord <- MASS::polr(result ~ home_away + opponent_rank, data = matches, Hess = TRUE)
fit_ord_int <- update(fit_ord, . ~ . + home_away:opponent_rank)
fit_multi <- nnet::multinom(result ~ home_away + opponent_rank, data = matches,
                            trace = FALSE)
out(round(rbind(
  "drop venue" = lrt(update(fit_ord, . ~ . - home_away), fit_ord),
  "drop opponent rank" = lrt(update(fit_ord, . ~ . - opponent_rank), fit_ord),
  "add venue x rank" = lrt(fit_ord, fit_ord_int),
  "proportional odds against multinomial" = lrt(fit_ord, fit_multi)
), 4), "q2-tests")

# Table 2, left: odds ratios for a better result, profile-likelihood intervals.
out(round(exp(cbind(odds_ratio = coef(fit_ord), confint(fit_ord))), 2),
    "q2-odds-ratios")

# Probability of a win and of a loss against the strongest, a mid-table and
# the weakest opponent, with Wald 95% intervals formed on the logit scale:
# logit P(win) = eta - cut2 and logit P(loss) = cut1 - eta.
est_ord <- c(coef(fit_ord), fit_ord$zeta)
V_ord <- vcov(fit_ord)
stopifnot(identical(names(est_ord), colnames(V_ord)))
result_prob <- function(home, rank, what) {
  w <- if (what == "Win") c(home, rank, 0, -1) else c(-home, -rank, 1, 0)
  lincom(est_ord, V_ord, w, transform = plogis)
}
grid <- expand.grid(rank = c(1, 12, 24), venue = c("Home", "Away"),
                    result = c("Win", "Loss"), stringsAsFactors = FALSE)
probs <- t(mapply(result_prob, grid$venue == "Home", grid$rank, grid$result))
out(cbind(grid, round(probs, 2)), "q2-probabilities")

# Fit: expected against observed numbers of each result.
fitted_ord <- predict(fit_ord, type = "probs")
home <- matches$home_away == "Home"
out(round(rbind(observed = table(matches$result),
                expected = colSums(fitted_ord),
                observed_home = table(matches$result[home]),
                expected_home = colSums(fitted_ord[home, ])), 1), "q2-fit")

# Goals scored and conceded: Poisson regression (Table 2, right).
fit_gs <- glm(goals_scored ~ home_away + opponent_rank, family = poisson, data = matches)
fit_gc <- glm(goals_conceded ~ home_away + opponent_rank, family = poisson, data = matches)
out(round(rbind(
  "scored: drop venue" = lrt(update(fit_gs, . ~ . - home_away), fit_gs),
  "scored: drop opponent rank" = lrt(update(fit_gs, . ~ . - opponent_rank), fit_gs),
  "scored: add venue x rank" = lrt(fit_gs, update(fit_gs, . ~ . + home_away:opponent_rank)),
  "conceded: drop venue" = lrt(update(fit_gc, . ~ . - home_away), fit_gc),
  "conceded: drop opponent rank" = lrt(update(fit_gc, . ~ . - opponent_rank), fit_gc),
  "conceded: add venue x rank" = lrt(fit_gc, update(fit_gc, . ~ . + home_away:opponent_rank))
), 4), "q2-goals-tests")
out(round(rbind(
  scored = exp(cbind(rate_ratio = coef(fit_gs), confint(fit_gs)))[-1, ],
  conceded = exp(cbind(rate_ratio = coef(fit_gc), confint(fit_gc)))[-1, ]
), 3), "q2-rate-ratios")

# Dispersion (Pearson statistic over residual degrees of freedom). Goals
# conceded vary less than a Poisson count, so a quasi-Poisson fit rescales
# their standard errors.
dispersion <- function(fit) sum(residuals(fit, "pearson")^2) / df.residual(fit)
fit_gc_quasi <- update(fit_gc, family = quasipoisson)
out(round(c(dispersion_scored = dispersion(fit_gs),
            dispersion_conceded = dispersion(fit_gc),
            exp(c(quasi_home_conceded = unname(coef(fit_gc_quasi)["home_awayHome"]),
                  confint.default(fit_gc_quasi)["home_awayHome", ]))), 2),
    "q2-dispersion")

# Influence: one match dominates the goals-scored model. Refit every match
# model without it.
cook_gs <- cooks.distance(fit_gs)
big <- which.max(cook_gs)
out(list(match = matches[big, 1:4],
         cook = round(c(guide = cook_guide(fit_gs), this_match = max(cook_gs),
                        next_largest = max(cook_gs[-big]),
                        largest_standardised_residual = max(abs(rstandard(fit_gs)))), 2)),
    "q2-influence")
fit_gs_drop <- update(fit_gs, data = matches[-big, ])
fit_ord_drop <- update(fit_ord, data = matches[-big, ])
without_big <- rbind(
  "scored, home rate ratio" = c(exp(c(coef(fit_gs_drop)["home_awayHome"],
                                      confint(fit_gs_drop)["home_awayHome", ])),
    p = lrt(update(fit_gs_drop, . ~ . - home_away), fit_gs_drop)[["p"]]),
  "scored, rank rate ratio" = c(exp(c(coef(fit_gs_drop)["opponent_rank"],
                                      confint(fit_gs_drop)["opponent_rank", ])),
    p = lrt(update(fit_gs_drop, . ~ . - opponent_rank), fit_gs_drop)[["p"]]),
  "result, home odds ratio" = c(exp(c(coef(fit_ord_drop)["home_awayHome"],
                                      confint(fit_ord_drop)["home_awayHome", ])),
    p = lrt(update(fit_ord_drop, . ~ . - home_away), fit_ord_drop)[["p"]]),
  "result, rank odds ratio" = c(exp(c(coef(fit_ord_drop)["opponent_rank"],
                                      confint(fit_ord_drop)["opponent_rank", ])),
    p = lrt(update(fit_ord_drop, . ~ . - opponent_rank), fit_ord_drop)[["p"]])
)
colnames(without_big) <- c("ratio", "lower", "upper", "p")
out(cbind(round(without_big[, 1:3], 2), p = round(without_big[, "p"], 3)),
    "q2-without-big-win")

# Each opponent is met twice: a random opponent effect on goals scored.
fit_gs_mixed <- glmer(goals_scored ~ home_away + opponent_rank + (1 | opponent),
                      family = poisson, data = matches)
opponent_sd <- function(fit) attr(VarCorr(fit)$opponent, "stddev")[[1]]
out(round(c(opponent_sd = opponent_sd(fit_gs_mixed),
            opponent_sd_without_big_win = opponent_sd(update(fit_gs_mixed,
                                                             data = matches[-big, ])),
            home_rate_ratio_mixed = unname(exp(fixef(fit_gs_mixed)["home_awayHome"]))),
          3), "q2-opponent")

# ======================================================================
# Section 5. Question 3: playing time (Tobit regression)
# ======================================================================

# Minutes recorded as 3960 are treated as right-censored: the player's
# playing time is at least 3960. Surv() takes TRUE for an observed value.
fit_tobit <- survreg(Surv(minutes_played, !capped) ~ position + load_c,
                     data = players, dist = "gaussian")
fit_tobit_all <- update(fit_tobit, . ~ . + age + I(age^2) + prev_injuries + bmi + injured)
fit_tobit_int <- update(fit_tobit, . ~ position * load_c)
fit_tobit_fac <- update(fit_tobit, . ~ position + factor(training_load))
fit_tobit_team <- update(fit_tobit, . ~ . + team)
# The ordinary linear model, which takes 3960 at face value, for comparison.
fit_lm <- lm(minutes_played ~ position + load_c, data = players)

out(round(rbind(
  "drop age, age^2, previous injuries, BMI, injured" = lrt(fit_tobit, fit_tobit_all),
  "load as a five-level factor" = lrt(fit_tobit, fit_tobit_fac),
  "add position x load" = lrt(fit_tobit, fit_tobit_int),
  "add club (24 levels)" = lrt(fit_tobit, fit_tobit_team)
), 4), "q3-tests")

# Injured against uninjured players, adjusted for everything else.
injured_effect <- c(estimate = unname(coef(fit_tobit_all)["injured"]),
                    confint(fit_tobit_all)["injured", ])
out(list(minutes = round(injured_effect), matches_of_90 = round(injured_effect / 90, 1)),
    "q3-injured")

# Table 3: linear and Tobit estimates, with Wald 95% intervals for the Tobit.
out(round(cbind(linear = coef(fit_lm), tobit = coef(fit_tobit), confint(fit_tobit))),
    "q3-coefficients")
out(round(c(sigma_linear = sigma(fit_lm), sigma_tobit = fit_tobit$scale,
            r_squared_linear = summary(fit_lm)$r.squared,
            load_in_matches = unname(coef(fit_tobit)["load_c"]) / 90), 3), "q3-scale")

# Fit: the Tobit model implies how many players should reach 3960.
mu <- predict(fit_tobit)
p_cap <- pnorm((cap - mu) / fit_tobit$scale, lower.tail = FALSE)
out(round(rbind(observed = c(tapply(players$capped, players$position, sum),
                             all = sum(players$capped)),
                expected = c(tapply(p_cap, players$position, sum), all = sum(p_cap))), 1),
    "q3-capped")

# Residuals. In the linear model the goalkeepers' residuals are cut off at the
# top; the Tobit residual of a capped player is a lower bound.
gk <- players$position == "GK"
skewness <- function(x) mean(((x - mean(x)) / sd(x))^3)
resid_tobit <- (players$minutes_played - mu) / fit_tobit$scale
out(round(c(shapiro_p_linear_all = shapiro.test(residuals(fit_lm))$p.value,
            shapiro_p_linear_goalkeepers = shapiro.test(residuals(fit_lm)[gk])$p.value,
            skewness_linear_goalkeepers = skewness(residuals(fit_lm)[gk]),
            largest_uncapped_tobit_residual = max(abs(resid_tobit[!players$capped]))), 3),
    "q3-residuals")

# Influence (judged on the linear model) and clubs.
flagged_min <- which(cooks.distance(fit_lm) > cook_guide(fit_lm))
fit_tobit_drop <- update(fit_tobit, data = players[-flagged_min, ])
fit_lmm <- lmer(minutes_played ~ position + load_c + (1 | team), data = players)
variance <- as.data.frame(VarCorr(fit_lmm))$vcov
out(round(c(flagged = length(flagged_min),
            goalkeeper = unname(coef(fit_tobit)["positionGK"]),
            goalkeeper_without_flagged = unname(coef(fit_tobit_drop)["positionGK"]),
            load = unname(coef(fit_tobit)["load_c"]),
            load_without_flagged = unname(coef(fit_tobit_drop)["load_c"]),
            goalkeeper_with_club = unname(coef(fit_tobit_team)["positionGK"]),
            load_with_club = unname(coef(fit_tobit_team)["load_c"]),
            club_sd = sqrt(variance[1]), within_club_sd = sqrt(variance[2]),
            club_share_of_variance = variance[1] / sum(variance)), 3), "q3-fit")

# ======================================================================
# Figure 2: fitted models
# ======================================================================
fig("fitted", height = 1.9, panels = 3, widths = c(1.35, 1, 1))

# (a) Fitted injury risk against age at training loads 1, 3 and 5, for a
# player with one previous injury, with pointwise 95% bands.
ages <- seq(17, 36, by = 0.25)
plot(NA, xlim = c(17, 38.5), ylim = c(0, 1), xlab = "Age", ylab = "Fitted risk of injury",
     main = "(a) Injury risk, one previous injury")
for (j in 1:3) {
  load <- c(1, 3, 5)[j]
  p <- predict(fit_hinge, data.frame(age_c = ages - 25, load_c = load - 3,
                                     prev_injuries = 1), se.fit = TRUE)
  polygon(c(ages, rev(ages)),
          plogis(c(p$fit - 1.96 * p$se.fit, rev(p$fit + 1.96 * p$se.fit))),
          col = adjustcolor(pal_load[j], 0.18), border = NA)
  lines(ages, plogis(p$fit), col = pal_load[j], lwd = 1.6)
  text(36.2, plogis(p$fit[length(ages)]), paste("load", load), pos = 4, offset = 0.1,
       cex = 0.9, col = ink)
}
abline(v = 25, lty = 3, col = ink)

# (b), (c) Fitted probability of each result against the opponent's rank.
ranks <- 1:24
for (venue in c("Away", "Home")) {
  p <- predict(fit_ord, data.frame(home_away = factor(venue, levels = c("Away", "Home")),
                                   opponent_rank = ranks), type = "probs")
  top <- t(apply(p, 1, cumsum))
  plot(NA, xlim = c(1, 24), ylim = c(0, 1), xaxs = "i", yaxs = "i", xaxt = "n",
       xlab = "Opponent's final rank (1 = strongest)", ylab = "Fitted probability",
       main = sprintf("(%s) Result %s", if (venue == "Away") "b" else "c", tolower(venue)))
  axis(1, at = c(1, 6, 12, 18, 24))
  bottom <- cbind(0, top[, 1:2])
  for (k in 1:3) {
    polygon(c(ranks, rev(ranks)), c(bottom[, k], rev(top[, k])),
            col = pal_result[k], border = "white", lwd = 0.8)
  }
  at <- if (venue == "Away") c(6, 12, 20) else c(4, 9, 16)
  text(at, ((bottom + top) / 2)[cbind(at, 1:3)], colnames(p),
       col = c("white", ink, "white"), cex = 0.95)
}
invisible(dev.off())

# ======================================================================
# Figure 3: model checks
# ======================================================================
fig("diagnostics", height = 1.8, panels = 4)

# (a) Observed against expected proportion injured in ten groups of fitted risk.
hl_hinge <- hosmer(fit_hinge, 10)$table
hl_prod <- hosmer(fit_prod, 10)$table
plot(NA, xlim = c(0, 0.65), ylim = c(0, 0.65), xlab = "Mean fitted risk",
     ylab = "Proportion injured", main = "(a) Q1: calibration")
abline(0, 1, lty = 2, col = ink)
points(hl_prod[, "expected"] / hl_prod[, "n"], hl_prod[, "observed"] / hl_prod[, "n"],
       pch = 1, col = orange)
points(hl_hinge[, "expected"] / hl_hinge[, "n"], hl_hinge[, "observed"] / hl_hinge[, "n"],
       pch = 16, col = blue)
legend("topleft", c("Hinge (final)", "Product"), pch = c(16, 1), col = c(blue, orange),
       bty = "n", text.col = ink)

# (b) Cook's distance in the goals-scored model.
plot(cook_gs, type = "h", col = blue, xlab = "Match", ylab = "Cook's distance",
     ylim = c(0, 0.7), main = "(b) Q2: influence, goals scored")
abline(h = cook_guide(fit_gs), lty = 2, col = ink)
text(big, max(cook_gs), "8-0 home win", pos = 4, cex = 0.9, col = ink)

# (c) Tobit residuals against fitted minutes. A capped player's residual is a
# lower bound, drawn hollow.
plot(mu, resid_tobit, pch = ifelse(players$capped, 1, 16), cex = 0.5,
     col = ifelse(players$capped, orange, adjustcolor(blue, 0.45)),
     ylim = c(-3.2, 3.8), xlab = "Fitted minutes", ylab = "Standardised residual",
     main = "(c) Q3: Tobit residuals")
abline(h = 0, lty = 2, col = ink)
legend("topleft", "at 3960 (lower bound)", pch = 1, col = orange, bty = "n",
       text.col = ink)

# (d) Normal quantile plot of the Tobit residuals. The Kaplan-Meier estimate
# of their distribution allows for the capped players, so if the normal
# assumption holds the points follow the line.
km <- survfit(Surv(resid_tobit, !players$capped) ~ 1)
keep <- km$n.event > 0 & km$surv > 0
plot(qnorm(1 - km$surv[keep]), km$time[keep], pch = 16, cex = 0.5,
     col = adjustcolor(blue, 0.45), xlab = "Normal quantile",
     ylab = "Standardised residual", main = "(d) Q3: normal quantiles")
abline(0, 1, lty = 2, col = ink)
invisible(dev.off())

sessionInfo()
