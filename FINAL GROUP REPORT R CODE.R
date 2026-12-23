# =====================================================================
# MTH6134 Statistical Modelling II Group project: R code appendix
# Reproduces every number, table and figure in the report.
# please put league_players.csv and ashford_matches.csv in the working
# directory, then run the whole script in a fresh R session for review. Thank you!
# Packages: lme4 (install once beforehand). Tested with R 4.3.3, lme4 1.1-35.
# Tiana
# =====================================================================
library(lme4)

players <- read.csv("league_players.csv")
matches <- read.csv("ashford_matches.csv")
players$position  <- relevel(factor(players$position), ref = "DEF")
matches$home_away <- factor(matches$home_away, levels = c("Away", "Home"))
players$age_c  <- players$age - 25              # centred age (years)
players$load_c <- players$training_load - 3     # centred training load
pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a")

# Linear combination of coefficients, named: e.g. c(load_c = 1, "load_c:age_c" = 5).
# Wald CI from the full covariance matrix, returned on the exp() scale.
lin_ci <- function(fit, w) {
  L <- setNames(rep(0, length(coef(fit))), names(coef(fit)))
  L[names(w)] <- w
  est <- sum(L * coef(fit)); se <- sqrt(drop(t(L) %*% vcov(fit) %*% L))
  round(exp(c(est = est, lower = est - 1.96 * se, upper = est + 1.96 * se)), 3)
}
# Fitted probability with 95% CI (CI on the logit scale, back-transformed)
prob_ci <- function(fit, nd) {
  nd$age_c <- nd$age - 25; nd$load_c <- nd$training_load - 3
  p <- predict(fit, nd, se.fit = TRUE)
  cbind(nd[, c("training_load", "age", "prev_injuries")],
        round(cbind(p = plogis(p$fit), lower = plogis(p$fit - 1.96 * p$se.fit),
                    upper = plogis(p$fit + 1.96 * p$se.fit)), 3))
}
# One row of the model-comparison table: LRT (GLMs) or partial F-test (lm)
cmp <- function(small, big) {
  a <- anova(small, big, test = if (inherits(big, "glm")) "Chisq" else "F")
  if (inherits(big, "glm"))
    c(round(c(stat = a$Deviance[2], df = a$Df[2]), 3), p = signif(a[2, "Pr(>Chi)"], 3),
      round(c(AIC_small = AIC(small), AIC_big = AIC(big)), 2))
  else c(round(c(F = a$F[2], df1 = a$Df[2], df2 = a$Res.Df[2]), 3),
         p = signif(a[2, "Pr(>F)"], 3),
         round(c(AIC_small = AIC(small), AIC_big = AIC(big)), 2))
}

# ---------------------------------------------------------------------
# 0. Data description and exploratory analysis (Sections 1-2, Figure 1)
# ---------------------------------------------------------------------
str(players); str(matches)
colSums(is.na(players)); colSums(is.na(matches))   # no missing values
summary(players[, c("age", "minutes_played", "training_load",
                    "prev_injuries", "bmi")])
table(players$position)
c(n_injured = sum(players$injured), rate = round(mean(players$injured), 3))
table(players$training_load)

# Injury proportions (not counts) with group sizes
inj_by <- function(x) rbind(n = table(x), injured = tapply(players$injured, x, sum),
                            prop = round(tapply(players$injured, x, mean), 3))
inj_by(players$prev_injuries)                       # few players with 3-4
players$age_group <- cut(players$age, c(16, 22, 27, 36),
                         labels = c("17-22", "23-27", "28-36"))
table(players$age_group, players$training_load)    # sparse cells at load 1
round(tapply(players$injured,
             list(players$age_group, players$training_load), mean), 2)
# Are the explanatory variables related to each other? (confounding check)
round(cor(players[, c("age", "training_load", "prev_injuries", "bmi")]), 2)
chi <- chisq.test(table(players$position, players$injured))  # Weeks 6 and 8
chi; min(chi$expected)

# Matches
table(table(matches$opponent_rank))     # 23 opponents, each played twice
setdiff(1:24, matches$opponent_rank)    # Ashford's own rank (9) is absent
aggregate(cbind(goals_scored, goals_conceded) ~ home_away, matches, mean)
result <- with(matches, ifelse(goals_scored > goals_conceded, "W",
                               ifelse(goals_scored == goals_conceded, "D", "L")))
table(matches$home_away, result)
table(matches$goals_scored); table(matches$goals_conceded)
round(c(mean_conceded = mean(matches$goals_conceded),
        var_conceded = var(matches$goals_conceded)), 2)

# Playing time: position and load jointly
round(tapply(players$minutes_played, players$position, mean))
round(tapply(players$training_load, players$position, mean), 2)  # load by position
round(tapply(players$minutes_played,
             list(players$position, players$training_load), mean))
round(cor(players$minutes_played, players$training_load), 2)

png("fig1_eda.png", width = 2400, height = 800, res = 300)
par(mfrow = c(1, 3), mar = c(4, 4.2, 2, 0.5), cex = 0.85, mgp = c(2.4, 0.8, 0))
rates <- tapply(players$injured, list(players$training_load, players$age_group), mean)
cells <- table(players$training_load, players$age_group)
matplot(1:5, rates, type = "l", lty = 1, lwd = 2, col = pal[1:3],
        xlab = "Training load", ylab = "Proportion injured",
        main = "(a) Injury", ylim = c(0, 0.75))
for (j in 1:3) points(1:5, rates[, j], col = pal[j], cex = 1.2,
                      pch = ifelse(cells[, j] < 15, 1, 16))
legend("topleft", legend = paste("Age", colnames(rates)), col = pal[1:3],
       lwd = 2, pch = 16, bty = "n", cex = 0.9)
set.seed(1)
with(matches, plot(opponent_rank, jitter(goals_scored, 0.4),
                   pch = ifelse(home_away == "Home", 16, 1),
                   col = ifelse(home_away == "Home", pal[1], pal[2]), cex = 1.2,
                   xlab = "Opponent rank (1 = top)", ylab = "Goals scored",
                   main = "(b) Goals scored"))
text(24, 8, "8-0", pos = 2, cex = 0.9)
legend("topleft", c("Home", "Away"), pch = c(16, 1), col = pal[1:2], bty = "n")
mins <- tapply(players$minutes_played, list(players$training_load, players$position), mean)
matplot(1:5, mins, type = "b", lty = 1, lwd = 2, pch = 16, col = pal,
        xlab = "Training load", ylab = "Mean minutes played",
        main = "(c) Minutes played", ylim = c(1500, 3900))
legend("topleft", colnames(mins), col = pal, lwd = 2, pch = 16, bty = "n",
       ncol = 2, cex = 0.9)
dev.off()

# ---------------------------------------------------------------------
# 1. Q1 Injury risk: Bernoulli GLM with logit link (Sections 3-4, Tables 1-2, Figure 2)
# ---------------------------------------------------------------------
inj1 <- glm(injured ~ load_c + age_c + prev_injuries, family = binomial, data = players)
inj2 <- glm(injured ~ load_c * age_c + prev_injuries, family = binomial, data = players)
inj_conf <- update(inj2, . ~ . + bmi + position + minutes_played)
inj_age2 <- update(inj2, . ~ . + I(age_c^2))
inj_loadf <- glm(injured ~ factor(training_load) * age_c + prev_injuries,
                 family = binomial, data = players)
inj_prevf <- glm(injured ~ load_c * age_c + factor(prev_injuries),
                 family = binomial, data = players)
inj3 <- update(inj2, . ~ . + load_c:prev_injuries)
inj_club <- update(inj2, . ~ . + team)
# Table 1, Q1 rows (H0: added terms have zero coefficients)
rbind(interaction = cmp(inj1, inj2), bmi_pos_min = cmp(inj2, inj_conf),
      load_factor = cmp(inj2, inj_loadf), age_sq = cmp(inj2, inj_age2),
      prev_factor = cmp(inj2, inj_prevf), load_x_prev = cmp(inj2, inj3),
      club = cmp(inj2, inj_club),
      remove_prev = cmp(update(inj2, . ~ . - prev_injuries), inj2))
BIC(inj2, inj3)

# Table 2: odds ratios (profile-likelihood CIs for single coefficients)
round(cbind(OR = exp(coef(inj2)), exp(confint(inj2))), 2)
# Combined effects (Wald CIs from the full covariance matrix)
for (a in c(20, 30, 34))    # +1 load point at age a
  print(c(age = a, lin_ci(inj2, c(load_c = 1, "load_c:age_c" = a - 25))))
-coef(inj2)["load_c"] / coef(inj2)["load_c:age_c"] + 25   # age where load OR = 1
for (l in c(1, 3, 5))       # +5 years of age at load l
  print(c(load = l, lin_ci(inj2, c(age_c = 5, "load_c:age_c" = 5 * (l - 3)))))

# Fitted probabilities isolating one variable at a time
prob_ci(inj2, expand.grid(training_load = c(3, 5), age = c(20, 30), prev_injuries = 1))
prob_ci(inj2, data.frame(training_load = 3, age = 25, prev_injuries = c(0, 2)))

# Goodness of fit: Hosmer-Lemeshow on g groups of fitted risk (Week 4: grouped)
hosmer <- function(fit, g = 10) {
  p <- fitted(fit); y <- fit$y; br <- quantile(p, 0:g / g)
  grp <- cut(p, br, include.lowest = TRUE)
  O <- tapply(y, grp, sum); E <- tapply(p, grp, sum); n <- tapply(p, grp, length)
  HL <- sum((O - E)^2 / (E * (1 - E / n)))
  list(stat = round(c(HL = HL, groups = nlevels(grp), df = nlevels(grp) - 2,
                      p = 1 - pchisq(HL, nlevels(grp) - 2)), 3),
       distinct_breaks = length(unique(br)),
       table = cbind(n, O, E = round(E, 1), contrib = round((O - E)^2 / (E * (1 - E / n)), 1)))
}
hl2 <- hosmer(inj2); hl3 <- hosmer(inj3); hl2; hl3
rbind(simple = sapply(8:12, function(g) hosmer(inj2, g)$stat["p"]),
      extended = sapply(8:12, function(g) hosmer(inj3, g)$stat["p"]))
# Who is in the lowest-risk group, and where is the misfit?
low <- fitted(inj2) <= quantile(fitted(inj2), 0.1)
table(age_le_22 = players$age[low] <= 22, load_ge_3 = players$training_load[low] >= 3)
yh <- players$age <= 21 & players$training_load >= 4   # young, high load
round(c(n = sum(yh), observed = mean(players$injured[yh]),
        fitted_simple = mean(fitted(inj2)[yh]),
        fitted_extended = mean(fitted(inj3)[yh])), 3)

# Agreement of the two models' fitted probabilities
dp <- abs(fitted(inj3) - fitted(inj2))
round(c(median = median(dp), within5_all = mean(dp < 0.05),
        within5_prev0to2 = mean(dp[players$prev_injuries <= 2] < 0.05),
        within5_prev3to4 = mean(dp[players$prev_injuries >= 3] < 0.05),
        n_prev3to4 = sum(players$prev_injuries >= 3)), 3)
# Key estimates under the extended model
round(cbind(OR = exp(coef(inj3)), exp(confint(inj3))), 2)
for (P in c(0, 2)) for (a in c(20, 30))
  print(c(prev = P, age = a, lin_ci(inj3, c(load_c = 1, "load_c:age_c" = a - 25,
                                            "load_c:prev_injuries" = P))))

# Influence: Cook's distance, Week 1 guide 8/(n - 2p)
cd_inj <- cooks.distance(inj2); thr_inj <- 8 / (nrow(players) - 2 * length(coef(inj2)))
round(c(threshold = thr_inj, n_above = sum(cd_inj > thr_inj), max = max(cd_inj)), 4)
inj2_drop <- update(inj2, data = players[cd_inj <= thr_inj, ])
lin_ci(inj2_drop, c(load_c = 1, "load_c:age_c" = 5))       # +1 load at age 30

# Clustering by club: random intercept (Week 10), ML via Laplace
inj_mixed <- glmer(injured ~ load_c * age_c + prev_injuries + (1 | team),
                   family = binomial, data = players)
VarCorr(inj_mixed); isSingular(inj_mixed); AIC(inj2, inj_mixed)
round(c(clubs = length(unique(players$team)),
        per_club = nrow(players) / length(unique(players$team))), 1)

# ---------------------------------------------------------------------
# 2. Q2 Ashford results: Poisson GLMs with log link (Sections 3 and 5, Table 1)
# ---------------------------------------------------------------------
gs0 <- glm(goals_scored ~ 1, family = poisson, data = matches)
gs_h <- glm(goals_scored ~ opponent_rank, family = poisson, data = matches)
gs_r <- glm(goals_scored ~ home_away, family = poisson, data = matches)
gs1 <- glm(goals_scored ~ home_away + opponent_rank, family = poisson, data = matches)
gs2 <- update(gs1, . ~ . + home_away:opponent_rank)
gs_q <- update(gs1, . ~ . + I(opponent_rank^2))
gc_h <- glm(goals_conceded ~ opponent_rank, family = poisson, data = matches)
gc_r <- glm(goals_conceded ~ home_away, family = poisson, data = matches)
gc1 <- glm(goals_conceded ~ home_away + opponent_rank, family = poisson, data = matches)
gc2 <- update(gc1, . ~ . + home_away:opponent_rank)
rbind(gs_interaction = cmp(gs1, gs2), gs_venue = cmp(gs_h, gs1),
      gs_rank = cmp(gs_r, gs1), gs_rank_sq = cmp(gs1, gs_q),
      gc_interaction = cmp(gc1, gc2), gc_venue = cmp(gc_h, gc1),
      gc_rank = cmp(gc_r, gc1))
AIC(gs0)
round(cbind(RR = exp(coef(gs1)), exp(confint(gs1))), 3)
round(cbind(RR = exp(coef(gc1)), exp(confint(gc1))), 3)

# Expected goals scored, with 95% CIs
nd_q2 <- data.frame(home_away = c("Home", "Away", "Home", "Away", "Home", "Away"),
                    opponent_rank = c(1, 1, 12, 12, 24, 24))
pq <- predict(gs1, nd_q2, se.fit = TRUE)
cbind(nd_q2, round(cbind(mu = exp(pq$fit), lower = exp(pq$fit - 1.96 * pq$se.fit),
                         upper = exp(pq$fit + 1.96 * pq$se.fit)), 2))

# Fit (Week 4): fitted means are all below 5, so the chi-squared approximation
# for the deviance is unreliable and no goodness-of-fit p-value is computed.
# Instead: deviance and df, Pearson dispersion (Week 5), residuals, zero counts.
range(fitted(gs1)); range(fitted(gc1))
disp <- function(fit) sum(residuals(fit, "pearson")^2) / df.residual(fit)
q2fit <- function(f, y) round(c(dev = deviance(f), df = df.residual(f),
                                dispersion = disp(f), n_resid_above2 = sum(abs(rstandard(f)) > 2),
                                max_abs_resid = max(abs(rstandard(f))),
                                cor_resid_rank = cor(rstandard(f), matches$opponent_rank),
                                zeros_obs = sum(y == 0), zeros_exp = sum(dpois(0, fitted(f)))), 2)
q2fit(gs1, matches$goals_scored); q2fit(gc1, matches$goals_conceded)
which(abs(rstandard(gs1)) > 2)
# Quasi-Poisson for goals conceded: same estimates, SEs scaled by sqrt(phi);
# F-tests because phi is estimated; no AIC for quasi-likelihood.
qc1 <- glm(goals_conceded ~ home_away + opponent_rank, family = quasipoisson, data = matches)
summary(qc1)$dispersion
drop1(qc1, test = "F")
round(exp(cbind(RR = coef(qc1), confint.default(qc1))), 3)

# Influence: Cook's distance, guide 8/(n - 2p)
cd_gs <- cooks.distance(gs1)
c(threshold = 8 / (nrow(matches) - 2 * 3)); round(sort(cd_gs, decreasing = TRUE)[1:3], 3)
matches[which.max(cd_gs), ]                         # the 8-0 home win
gs1_drop <- update(gs1, data = matches[-which.max(cd_gs), ])
drop1(gs1_drop, test = "Chisq")
round(cbind(RR = exp(coef(gs1_drop)), exp(confint(gs1_drop))), 3)
anova(gs1_drop, update(gs_q, data = matches[-which.max(cd_gs), ]), test = "Chisq")

# Matched fixtures. If home and away goals against one opponent are
# independent Poisson with means mu_a*RR and mu_a, then given their total n,
# home goals ~ Binomial(n, RR/(1+RR)) (Weeks 6 and 8); the opponent's rate
# mu_a cancels. Intercept-only binomial GLM: exp(intercept) = RR.
pairs <- merge(matches[matches$home_away == "Home", ],
               matches[matches$home_away == "Away", ],
               by = "opponent_rank", suffixes = c(".h", ".a"))
within_rr <- function(h, a) {
  f1 <- glm(cbind(h, a) ~ 1, family = binomial)
  f0 <- glm(cbind(h, a) ~ 0, family = binomial)     # RR fixed at 1
  lrt <- deviance(f0) - deviance(f1)
  round(c(home = sum(h), away = sum(a), RR = exp(coef(f1)), exp(confint(f1)),
          LRT = lrt, p = pchisq(lrt, 1, lower.tail = FALSE)), 3)
}
within_rr(pairs$goals_scored.h, pairs$goals_scored.a)
with(pairs[pairs$opponent_rank != 24, ], within_rr(goals_scored.h, goals_scored.a))
within_rr(pairs$goals_conceded.h, pairs$goals_conceded.a)
# Common-RR check: deviance over pairs with goals; trend in home share with rank
pk <- pairs[pairs$goals_scored.h + pairs$goals_scored.a > 0, ]
bp0 <- glm(cbind(goals_scored.h, goals_scored.a) ~ 1, family = binomial, data = pk)
c(pairs = nrow(pk), deviance = round(deviance(bp0), 1), df = df.residual(bp0))
anova(bp0, update(bp0, . ~ . + opponent_rank), test = "Chisq")
# Opponent random intercept (ML, Laplace)
matches$opponent <- factor(matches$opponent_rank)
gs_mixed <- glmer(goals_scored ~ home_away + opponent_rank + (1 | opponent),
                  family = poisson, data = matches)
VarCorr(gs_mixed); isSingular(gs_mixed); round(exp(fixef(gs_mixed)), 3)
AIC(gs1, gs_mixed)
gc_mixed <- glmer(goals_conceded ~ home_away + opponent_rank + (1 | opponent),
                  family = poisson, data = matches)
VarCorr(gc_mixed); isSingular(gc_mixed); AIC(gc1, gc_mixed)

# ---------------------------------------------------------------------
# 3. Q3 Playing time: normal linear model (Sections 3 and 6, Table 1)
# ---------------------------------------------------------------------
min_full <- lm(minutes_played ~ position + age + I(age^2) + load_c +
                 prev_injuries + bmi + injured, data = players)
min1c <- lm(minutes_played ~ position + load_c, data = players)
min_int <- lm(minutes_played ~ position * load_c, data = players)
min_fac <- lm(minutes_played ~ position + factor(training_load), data = players)
min_club <- update(min1c, . ~ . + team)
rbind(five_terms = cmp(min1c, min_full), pos_x_load = cmp(min1c, min_int),
      load_factor = cmp(min1c, min_fac), club = cmp(min1c, min_club),
      remove_position = cmp(update(min1c, . ~ . - position), min1c),
      remove_load = cmp(update(min1c, . ~ . - load_c), min1c))
# Injury in the adjustment model (not in the final model)
round(c(coef(min_full)["injured"], confint(min_full)["injured", ]))
round(confint(min_full)["injured", ] / 90, 1)            # in 90-minute matches
# Load slope without and with position (confounding check)
round(c(unadjusted = unname(coef(lm(minutes_played ~ load_c, players))[2]),
        adjusted = unname(coef(min1c)["load_c"])))

summary(min1c)
round(cbind(est = coef(min1c), confint(min1c)))
round(coef(min1c)["load_c"] / 90, 1)                     # load effect in matches
predict(min1c, data.frame(position = "DEF", load_c = 0), interval = "prediction")

# Diagnostics
shapiro.test(residuals(min1c))
range(fitted(min1c))
round(tapply(residuals(min1c), players$position, sd))   # spread by position
round(1 - pnorm(4140, max(fitted(min1c)), sigma(min1c)), 3)  # mass above 46 x 90
cd_min <- cooks.distance(min1c); thr_min <- 8 / (nrow(players) - 2 * length(coef(min1c)))
round(c(threshold = thr_min, n_above = sum(cd_min > thr_min), max = max(cd_min)), 4)
min1c_drop <- update(min1c, data = players[cd_min <= thr_min, ])
round(cbind(all = coef(min1c), without = coef(min1c_drop)))

# Club random intercept: REML for variance components, ML to compare with lm
min_mixed <- lmer(minutes_played ~ position + load_c + (1 | team), data = players)
isSingular(min_mixed)
vc <- as.data.frame(VarCorr(min_mixed))[, c("grp", "sdcor", "vcov")]; vc
round(vc$vcov[1] / sum(vc$vcov), 3)                     # ICC
min_mixed_ml <- update(min_mixed, REML = FALSE)
AIC(min1c, min_mixed_ml)
lrt <- as.numeric(2 * (logLik(min_mixed_ml) - logLik(min1c)))
round(c(LRT = lrt, p_boundary = 0.5 * pchisq(lrt, 1, lower.tail = FALSE)), 3)
round(cbind(lm = coef(min1c), lmm = fixef(min_mixed)), 1)

# ---------------------------------------------------------------------
# Figure 2: injury model; Figure 3: diagnostics
# ---------------------------------------------------------------------
png("fig2_injury.png", width = 1900, height = 720, res = 300)
par(mfrow = c(1, 2), mar = c(4, 4.2, 2, 0.5), cex = 0.85, mgp = c(2.4, 0.8, 0))
loads <- seq(1, 5, by = 0.1); ages <- c(20, 25, 30)
plot(NA, xlim = c(1, 5), ylim = c(0, 0.8), xlab = "Training load",
     ylab = "Fitted P(injury)", main = "(a) Fitted risk, 1 previous injury")
for (i in 1:3) {
  nd <- data.frame(load_c = loads - 3, age_c = ages[i] - 25, prev_injuries = 1)
  p <- predict(inj2, nd, se.fit = TRUE)
  polygon(c(loads, rev(loads)),
          plogis(c(p$fit - 1.96 * p$se.fit, rev(p$fit + 1.96 * p$se.fit))),
          col = adjustcolor(pal[i], 0.2), border = NA)
  lines(loads, plogis(p$fit), col = pal[i], lwd = 2.5)
}
legend("topleft", paste("Age", ages), col = pal[1:3], lwd = 2.5, bty = "n")
t2 <- hl2$table; t3 <- hl3$table
plot(t2[, "E"] / t2[, "n"], t2[, "O"] / t2[, "n"], pch = 16, col = pal[3], cex = 1.3,
     xlim = c(0, 0.65), ylim = c(0, 0.65), xlab = "Mean fitted P(injury) in group",
     ylab = "Observed proportion", main = "(b) Calibration (10 groups)")
points(t3[, "E"] / t3[, "n"], t3[, "O"] / t3[, "n"], pch = 1, col = pal[2], cex = 1.3)
abline(0, 1, lty = 2)
legend("topleft", c("Selected model", "Extended model"), pch = c(16, 1),
       col = pal[3:2], bty = "n")
dev.off()

png("fig3_diag.png", width = 2400, height = 780, res = 300)
par(mfrow = c(1, 4), mar = c(4, 4.2, 2, 0.5), cex = 0.85, mgp = c(2.4, 0.8, 0))
plot(fitted(gs1), rstandard(gs1), pch = 16, col = pal[1], ylim = c(-2.5, 3.6),
     xlim = c(0, 3.1), xlab = "Fitted goals", ylab = "Std. deviance residual",
     main = "(a) Q2 residuals")
points(fitted(gc1), rstandard(gc1), pch = 1, col = pal[2])
abline(h = c(-2, 0, 2), lty = c(3, 2, 3))
legend("topleft", c("Scored", "Conceded"), pch = c(16, 1), col = pal[1:2],
       bg = "white", box.col = NA)
qqnorm(rstandard(gs1), pch = 16, col = pal[1], main = "(b) Q2 Q-Q plot",
       xlab = "Theoretical quantiles", ylab = "Std. deviance residual")
qq_gc <- qqnorm(rstandard(gc1), plot.it = FALSE)
points(qq_gc, pch = 1, col = pal[2]); abline(0, 1, lty = 2)
plot(fitted(min1c), rstandard(min1c), pch = 16, cex = 0.6,
     col = adjustcolor(pal[as.integer(players$position)], 0.7),
     xlab = "Fitted minutes", ylab = "Std. residual", main = "(c) Q3 residuals")
abline(h = 0, lty = 2)   # colours: DEF, FWD, GK, MID as in Figure 1(c)
qqnorm(rstandard(min1c), pch = 16, cex = 0.5, col = "grey40",
       main = "(d) Q3 Q-Q plot", xlab = "Theoretical quantiles",
       ylab = "Sample quantiles")
qqline(rstandard(min1c), lty = 2)
dev.off()

sessionInfo()
