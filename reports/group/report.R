#!/usr/bin/env Rscript
# Group report: every number, table and figure in report.tex comes from here.
#
#   cd reports/group && Rscript report.R && latexmk report.tex
#
# The data, factor levels, palette and the helpers out(), save_fig(),
# base_fig() and qresid() come from code/common.R, printed in Appendix A.
# Packages: tidyverse, MASS, nnet, survival, lme4.

source("../../code/common.R")
library(survival)
library(lme4)

# Wald interval for a linear combination w of the coefficients of fit,
# returned on the odds-ratio scale.
or_ci <- function(fit, w) {
  est <- sum(w * coef(fit))
  se <- sqrt(drop(t(w) %*% vcov(fit) %*% w))
  exp(c(odds_ratio = est, lower = est - 1.96 * se, upper = est + 1.96 * se))
}

lrt <- function(small, big) {
  test <- anova(small, big, test = "Chisq")
  c(deviance = test$Deviance[2], df = test$Df[2], p = test$`Pr(>Chi)`[2])
}

# ======================================================================
# Q1. Which players are most at risk of injury?
# ======================================================================

players <- players |>
  mutate(
    age_c = age - 25,
    load_c = training_load - 3,
    age_band = cut(age, c(16, 22, 25, 28, 36),
                   labels = c("17-22", "23-25", "26-28", "29-36")),
    load_band = factor(ifelse(training_load >= 4, "4-5", "1-3"))
  )

# Exploratory: observed injury rate by age band and training load band.
out(round(with(players, tapply(injured, list(age = age_band, load = load_band),
                               mean)), 2), "q1-rates")
out(c(players = nrow(players), injured = sum(players$injured),
      rate = round(mean(players$injured), 3)), "q1-overall")

# Selection: start from every player variable, drop what adds nothing, then
# test the interactions the exploratory table suggests.
fit_all <- glm(injured ~ position + age_c + load_c + prev_injuries + bmi,
               family = binomial, data = players)
fit_main <- glm(injured ~ age_c + load_c + prev_injuries,
                family = binomial, data = players)
fit_prod <- update(fit_main, . ~ . + age_c:load_c)
# Load matters only above 25, and more so the older the player.
fit_hinge <- glm(injured ~ age_c + prev_injuries + I(pmax(age_c, 0) * load_c),
                 family = binomial, data = players)
fit_team <- update(fit_hinge, . ~ . + team)

out(round(rbind(
  "drop position, bmi" = lrt(fit_main, fit_all),
  "add age x load" = lrt(fit_main, fit_prod),
  "add load x previous" = lrt(fit_prod, update(fit_prod, . ~ . + load_c:prev_injuries)),
  "add team (24 clubs)" = lrt(fit_hinge, fit_team)
), 4), "q1-tests")

# Hosmer-Lemeshow statistic over g groups of fitted risk.
hosmer <- function(fit, g) {
  p <- fitted(fit)
  group <- cut(p, unique(quantile(p, 0:g / g)), include.lowest = TRUE)
  o <- tapply(fit$y, group, sum)
  e <- tapply(p, group, sum)
  n <- tapply(p, group, length)
  x2 <- sum((o - e)^2 / (e * (1 - e / n)))
  pchisq(x2, length(o) - 2, lower.tail = FALSE)
}
young <- players$age <= 21 & players$training_load >= 4
hl_groups <- c(5, 8, 10, 12, 15)
compare <- rbind(
  product = c(AIC = AIC(fit_prod), sapply(hl_groups, hosmer, fit = fit_prod),
              young_expected = sum(fitted(fit_prod)[young])),
  hinge = c(AIC = AIC(fit_hinge), sapply(hl_groups, hosmer, fit = fit_hinge),
            young_expected = sum(fitted(fit_hinge)[young]))
)
colnames(compare)[2:6] <- paste0("HL p, g=", hl_groups)
out(round(compare, 3), "q1-compare")
out(c(young_players = sum(young), young_injured = sum(players$injured[young])),
    "q1-young")

# Evidence for a zero load effect at young ages comes from the product model,
# where it is estimated freely: the odds ratio for one more level of load at
# age 20 is load_c + (20 - 25) * age_c:load_c.
bp <- setNames(numeric(length(coef(fit_prod))), names(coef(fit_prod)))
bp[c("load_c", "age_c:load_c")] <- c(1, -5)
out(round(or_ci(fit_prod, bp), 2), "q1-product-load-at-20")

# Final model: odds ratios with 95% intervals.
b <- names(coef(fit_hinge))
w <- function(...) { v <- setNames(numeric(length(b)), b); v[c(...)] <- 1; v }
k <- function(name, mult) { v <- setNames(numeric(length(b)), b); v[name] <- mult; v }
hinge_term <- "I(pmax(age_c, 0) * load_c)"
out(round(rbind(
  "one more previous injury" = or_ci(fit_hinge, w("prev_injuries")),
  "five years older, below age 25" = or_ci(fit_hinge, k("age_c", 5)),
  "load +1 at age 28" = or_ci(fit_hinge, k(hinge_term, 3)),
  "load +1 at age 32" = or_ci(fit_hinge, k(hinge_term, 7))
), 2), "q1-odds-ratios")
out(round(coef(summary(fit_hinge)), 4), "q1-coef")

# Fit: binned residuals, influence and club effects.
bins <- tibble(fitted = fitted(fit_hinge),
               residual = players$injured - fitted(fit_hinge)) |>
  mutate(bin = ntile(fitted, 20)) |>
  group_by(bin) |>
  summarise(mean_fitted = mean(fitted), mean_residual = mean(residual),
            bound = 2 * sqrt(sum(fitted * (1 - fitted))) / n())
cook <- cooks.distance(fit_hinge)
flagged <- which(cook > 8 / (nobs(fit_hinge) - 2 * length(coef(fit_hinge))))
fit_drop <- update(fit_hinge, data = players[-flagged, ])
fit_glmm <- glmer(injured ~ age_c + prev_injuries +
                    I(pmax(age_c, 0) * load_c) + (1 | team),
                  family = binomial, data = players)
out(c(bins_outside = sum(abs(bins$mean_residual) > bins$bound),
      flagged = length(flagged),
      max_coef_change_without_flagged = round(max(abs(coef(fit_drop) - coef(fit_hinge))), 3),
      club_sd = round(attr(VarCorr(fit_glmm)$team, "stddev")[[1]], 3)),
    "q1-fit")

# Figure 1: observed rates (points, 95% interval) and fitted curves at each
# band's mean training load and the overall mean of previous injuries.
observed <- players |>
  group_by(age_band, load_band) |>
  summarise(age = mean(age), n = n(), rate = mean(injured),
            se = sqrt(rate * (1 - rate) / n), .groups = "drop") |>
  mutate(age = age + ifelse(load_band == "4-5", 0.3, -0.3))  # side by side
band_load <- players |> group_by(load_band) |>
  summarise(training_load = mean(training_load))
grid <- expand_grid(age = 17:36, band_load) |>
  mutate(age_c = age - 25, load_c = training_load - 3,
         prev_injuries = mean(players$prev_injuries))
grid$rate <- predict(fit_hinge, grid, type = "response")
fig <- ggplot(observed, aes(age, rate, colour = load_band)) +
  geom_pointrange(aes(ymin = pmax(rate - 1.96 * se, 0),
                      ymax = rate + 1.96 * se),
                  size = 0.25) +
  geom_line(data = grid, aes(group = load_band)) +
  scale_colour_manual(values = c("1-3" = pal_load[1], "4-5" = pal_load[5]),
                      name = "Training load") +
  labs(x = "Age", y = "Proportion injured")
save_fig(fig, "q1", height = 2.3, width = 3.4)

# ======================================================================
# Q2. How much do venue and opponent strength shape Ashford's results?
# ======================================================================

out(table(venue = matches$home_away, result = matches$result), "q2-table")

fit_ord <- MASS::polr(result ~ home_away + opponent_rank, data = matches,
                      Hess = TRUE)
fit_ord_int <- MASS::polr(result ~ home_away * opponent_rank, data = matches,
                          Hess = TRUE)
fit_multi <- nnet::multinom(result ~ home_away + opponent_rank,
                            data = matches, trace = FALSE)
lr <- function(small, big, df) {
  d <- deviance(small) - deviance(big)
  c(deviance = d, df = df, p = pchisq(d, df, lower.tail = FALSE))
}
out(round(rbind(
  "drop venue" = lr(update(fit_ord, . ~ . - home_away), fit_ord, 1),
  "drop opponent rank" = lr(update(fit_ord, . ~ . - opponent_rank), fit_ord, 1),
  "add venue x rank" = lr(fit_ord, fit_ord_int, 1),
  "proportional odds vs multinomial" = lr(fit_ord, fit_multi, 2)
), 4), "q2-tests")
out(round(exp(cbind(odds_ratio = coef(fit_ord), confint(fit_ord))), 2),
    "q2-odds-ratios")

# Fit: expected against observed counts of each result, by venue.
probs <- predict(fit_ord, type = "probs")
out(round(rbind(
  observed = table(matches$result),
  expected = colSums(probs),
  observed_home = table(matches$result[matches$home_away == "Home"]),
  expected_home = colSums(probs[matches$home_away == "Home", ])
), 1), "q2-fit")

# Opponent as a random effect on goals scored (week 11): variance near zero.
fit_goals_mm <- glmer(goals_scored ~ home_away + opponent_rank + (1 | opponent),
                      family = poisson, data = matches)
opponent_sd <- function(fit) attr(VarCorr(fit)$opponent, "stddev")[[1]]
out(round(c(opponent_sd = opponent_sd(fit_goals_mm),
            without_match_8 = opponent_sd(update(fit_goals_mm,
                                                 data = matches[-8, ]))), 3),
    "q2-opponent")

# Figure 2: predicted result probabilities across opponent rank.
grid <- expand_grid(home_away = factor(c("Away", "Home"), levels = c("Away", "Home")),
                    opponent_rank = 1:24)
grid <- bind_cols(grid, as_tibble(predict(fit_ord, grid, type = "probs"))) |>
  pivot_longer(Loss:Win, names_to = "result", values_to = "probability") |>
  mutate(result = factor(result, levels = c("Win", "Draw", "Loss")))
fig <- ggplot(grid, aes(opponent_rank, probability, fill = result)) +
  geom_area() +
  facet_wrap(~home_away) +
  scale_fill_manual(values = c(Win = blue, Draw = "#c9c8c1", Loss = orange),
                    name = NULL) +
  scale_x_continuous(breaks = c(1, 12, 24)) +
  labs(x = "Opponent's final rank (1 = strongest)", y = "Probability")
save_fig(fig, "q2", height = 2.3, width = 3.4)

grid_tab <- expand_grid(home_away = c("Home", "Away"), opponent_rank = c(1, 12, 24))
out(cbind(grid_tab, round(predict(fit_ord, grid_tab, type = "probs"), 2)),
    "q2-probabilities")

# ======================================================================
# Q3. What determines a player's playing time?
# ======================================================================

out(players |> group_by(position) |>
      summarise(n = n(), mean_minutes = round(mean(minutes_played)),
                at_ceiling = sum(minutes_played == 3960)),
    "q3-position")

fit_lm_all <- lm(minutes_played ~ position + training_load + age +
                   prev_injuries + bmi, data = players)
fit_lm <- lm(minutes_played ~ position + training_load, data = players)
fit_lm_int <- lm(minutes_played ~ position * training_load, data = players)
fit_lm_fac <- lm(minutes_played ~ position + factor(training_load),
                 data = players)
ftest <- function(small, big) {
  a <- anova(small, big)
  c(F = a$F[2], df = a$Df[2], p = a$`Pr(>F)`[2])
}
out(round(rbind(
  "drop age, previous injuries, bmi" = ftest(fit_lm, fit_lm_all),
  "load as a factor" = ftest(fit_lm, fit_lm_fac),
  "add position x load" = ftest(fit_lm, fit_lm_int)
), 4), "q3-tests")

# Minutes cannot exceed 38 x 90 + stoppages = 3960; 16 players sit there.
# A Tobit model treats those as right-censored.
fit_tobit <- survreg(
  Surv(minutes_played, minutes_played < 3960) ~ position + training_load,
  data = players, dist = "gaussian"
)
ci <- confint(fit_tobit)
out(round(cbind(lm = coef(fit_lm), tobit = coef(fit_tobit),
                lower = ci[, 1], upper = ci[, 2]), 0), "q3-tobit")
out(round(c(sigma_lm = sigma(fit_lm), sigma_tobit = fit_tobit$scale,
            r_squared_lm = summary(fit_lm)$r.squared), 3), "q3-scale")

# Fit: residual normality and constant variance (on the lm, which the Tobit
# shares apart from the ceiling), and the club intraclass correlation.
fit_lmm <- lmer(minutes_played ~ position + training_load + (1 | team),
                data = players)
v <- as.data.frame(VarCorr(fit_lmm))$vcov
out(round(c(shapiro_p = shapiro.test(rstandard(fit_lm))$p.value,
            max_abs_rstudent = max(abs(rstudent(fit_lm))),
            club_icc = v[1] / sum(v)), 3), "q3-fit")

# Figure 3: minutes by position with the ceiling marked.
fig <- ggplot(players, aes(factor(training_load), minutes_played)) +
  geom_jitter(aes(colour = position), width = 0.2, height = 0,
              alpha = 0.6, size = 0.8) +
  geom_hline(yintercept = 3960, linetype = 2, colour = grey) +
  scale_colour_manual(values = pal_position, name = NULL) +
  labs(x = "Training load", y = "Minutes played")
save_fig(fig, "q3", height = 2.3, width = 3.4)

# Residual diagnostics figure for the appendix-free narrative: one row,
# one panel per model.
q <- qresid(fit_hinge)
base_fig("diagnostics", mfrow = c(1, 3), height = 2.1)
plot(bins$mean_fitted, bins$mean_residual, col = blue,
     ylim = range(-bins$bound, bins$bound, bins$mean_residual),
     xlab = "Mean fitted risk (bin)", ylab = "Mean residual",
     main = "Q1 injury: binned residuals")
abline(h = 0)
lines(bins$mean_fitted, bins$bound, lty = 2)
lines(bins$mean_fitted, -bins$bound, lty = 2)
qqnorm(q, main = "Q1 injury: quantile residuals", col = pt)
qqline(q, lwd = 2)
qqnorm(rstandard(fit_lm), main = "Q3 minutes: residuals", col = pt)
qqline(rstandard(fit_lm), lwd = 2)
dev.off()
