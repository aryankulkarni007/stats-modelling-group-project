###############################################################################
# MTH6134 Statistical Modelling II - Group project
# Week 9 PC session: Contingency tables II (lectured in week 9)
#
# Data Brief task:
#   "Continue with the categorical analyses from the previous session."
#
# Follows the Week 9 notes (proportional odds, matched pairs: marginal
# homogeneity, McNemar, conditional logistic regression, symmetry and
# quasi-symmetry; Bradley-Terry models with an order effect) and the
# Week 10 practical (mental health: proportional odds; residence mobility:
# symmetry / quasi-symmetry; baseball: Bradley-Terry with home advantage).
#
# KEY DESIGN FACT: Ashford (who finished 9th - rank 9 is missing from the
# data) played each of the other 23 clubs exactly twice, once at home and
# once away. So the 46 matches are 23 MATCHED PAIRS: home vs away against
# the same opponent. Pairing removes everything about the opponent from the
# home-away comparison, with no model for opponent strength needed.
#
# Sections
#   0. Setup
#   1. Ordinal response: match result L < D < W (proportional odds)
#   2. Checking the proportional odds assumption
#   3. Ordinal response for players: training load (allocation check for Q1)
#   4. Matched pairs: home vs away against the same opponent
#        4a. Paired result table, McNemar and Bowker tests
#        4b. Conditional logistic regression (matched pairs)
#        4c. Paired goals: paired tests and the conditional binomial model
#   5. Square table: goals scored x goals conceded (symmetry, quasi-symmetry)
#   6. Bradley-Terry model with a home (order) effect
#   7. Figures (three PNGs in outputs/)
#   8. Key results in one place
###############################################################################


# ============================================================================
# 0. Setup
# ============================================================================

library(MASS)      # polr(): proportional odds logistic regression
library(nnet)      # multinom(): to compare with the nominal model
library(survival)  # clogit(): conditional logistic regression (ships with R)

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
venue_cols  <- c(Away = "grey45", Home = "#d95f02")
result_cols <- c(L = "#b2182b", D = "#bdbdbd", W = "#2166ac")
pos_cols    <- c(GK = "#1b9e77", DEF = "#d95f02", MID = "#7570b3", FWD = "#e7298a")

players <- read.csv(players_file, header = TRUE)
matches <- read.csv(matches_file, header = TRUE)
players$position <- factor(players$position, levels = c("GK", "DEF", "MID", "FWD"))

matches$Venue  <- factor(matches$home_away, levels = c("Away", "Home"))
# ORDERED factor: polr needs the categories in their natural order
matches$Result <- factor(ifelse(matches$goals_scored > matches$goals_conceded, "W",
                         ifelse(matches$goals_scored == matches$goals_conceded, "D", "L")),
                         levels = c("L", "D", "W"), ordered = TRUE)
matches$Opp    <- cut(matches$opponent_rank, c(0, 8, 16, 24),
                      labels = c("Top 8", "Middle 8", "Bottom 8"))

# Check the matched-pairs structure: every opponent exactly once home, once away
pair_check <- table(matches$opponent_rank, matches$Venue)
stopifnot(all(pair_check == 1))
setdiff(1:24, matches$opponent_rank)     # Ashford's own final position


# ============================================================================
# 1. Ordinal response: match result L < D < W
# ============================================================================
# Proportional odds model (polr's parameterisation, notes p.5):
#   logit P(Y <= j) = zeta_j - eta,   eta = b1*Home + b2*rank,   j = L, D
# One set of betas for both cut-points. With the MINUS sign, a POSITIVE
# beta moves results UP the scale (towards a win).
table(matches$Venue, matches$Result)

po_add <- polr(Result ~ Venue + opponent_rank, data = matches, Hess = TRUE)
summary(po_add)

# z-values and p-values (polr does not print them)
ctab <- coef(summary(po_add))
cbind(ctab, p = 2 * pnorm(-abs(ctab[, "t value"])))

# LRTs for each term and for an interaction
po_rank  <- polr(Result ~ opponent_rank, data = matches, Hess = TRUE)
po_venue <- polr(Result ~ Venue, data = matches, Hess = TRUE)
po_int   <- polr(Result ~ Venue * opponent_rank, data = matches, Hess = TRUE)
anova(po_rank, po_add)     # does venue matter, given rank?
anova(po_venue, po_add)    # does rank matter, given venue?
anova(po_add, po_int)      # is the venue effect the same against all opponents?

# Odds ratios with profile-likelihood CIs. For ANY cut-point j:
# odds(result better than j) at home = exp(b1) x the odds away.
round(cbind(OR = exp(coef(po_add)), exp(confint(po_add))), 3)
exp(5 * coef(po_add)["opponent_rank"])   # per 5 places lower the opponent finished

# Cumulative probabilities by hand for one case (as in practical Q5):
# away vs the champions (rank 1)
zeta <- po_add$zeta
eta  <- sum(coef(po_add) * c(0, 1))
cum_p <- plogis(zeta - eta)
c(P_L = cum_p[1], P_L_or_D = cum_p[2], P_W = 1 - cum_p[2])

# Fitted probabilities for a grid of fixtures
grid <- expand.grid(Venue = factor(c("Away", "Home"), levels = c("Away", "Home")),
                    opponent_rank = c(1, 8, 16, 24))
cbind(grid, round(predict(po_add, newdata = grid, type = "probs"), 2))

# Ordinal vs nominal (multinomial) model: 4 vs 6 parameters
mn_add <- multinom(Result ~ Venue + opponent_rank, data = matches, trace = FALSE)
c(AIC_proportional_odds = AIC(po_add), AIC_multinomial = AIC(mn_add),
  dev_PO = deviance(po_add), dev_MN = deviance(mn_add))


# ============================================================================
# 2. Checking the proportional odds assumption
# ============================================================================
# (a) Fit a separate binary logistic regression for each cumulative split
#     and compare the slopes (practical Q4). Note glm models P(Y > j), so
#     its slopes have the same sign as polr's.
split_fits <- list(
  "W or D vs L" = glm(Result > "L" ~ Venue + opponent_rank, family = binomial, data = matches),
  "W vs D or L" = glm(Result > "D" ~ Venue + opponent_rank, family = binomial, data = matches))
split_tab <- t(sapply(split_fits, function(f) {
  c(home = unname(coef(f)["VenueHome"]), se_home = sqrt(vcov(f)["VenueHome", "VenueHome"]),
    rank = unname(coef(f)["opponent_rank"]), se_rank = sqrt(vcov(f)["opponent_rank", "opponent_rank"]))
}))
rbind(split_tab,
      "Proportional odds" = c(coef(po_add)[1], sqrt(diag(vcov(po_add)))[1],
                              coef(po_add)[2], sqrt(diag(vcov(po_add)))[2]))
# Slopes from the two splits are within about one standard error of each
# other and of the common polr slope: the assumption looks reasonable.

# (b) Housing-style check: from the NOMINAL model, the difference between the
#     two cumulative logits should be roughly constant across fixtures if
#     proportional odds holds (it equals zeta_2 - zeta_1 under the PO model)
cum_mn <- t(apply(predict(mn_add, newdata = grid, type = "probs"), 1, cumsum))
logit_diff <- qlogis(cum_mn[, "D"]) - qlogis(cum_mn[, "L"])
round(cbind(grid, logit_diff), 3)
c(PO_value = unname(diff(po_add$zeta)), summary(logit_diff))


# ============================================================================
# 3. Ordinal response for players: training load (1 < 2 < ... < 5)
# ============================================================================
# Is training load ALLOCATED differently by age or position? If older players
# were given higher loads, the age x load injury interaction (weeks 4-8)
# would be harder to interpret.
players$Load <- factor(players$training_load, levels = 1:5, ordered = TRUE)
po_load  <- polr(Load ~ position + age, data = players, Hess = TRUE)
summary(po_load)
anova(polr(Load ~ age, data = players, Hess = TRUE), po_load)        # position
anova(polr(Load ~ position, data = players, Hess = TRUE), po_load)   # age
round(exp(coef(po_load)), 3)
# Neither age nor position predicts training load (both p > 0.1): load is
# not systematically assigned by age, which supports reading the age x load
# interaction as effect modification rather than an allocation artefact.

# PO check for load: binary splits at each cut-point, age slope
sapply(1:4, function(j) coef(glm(training_load > j ~ position + age,
                                 family = binomial, data = players))["age"])


# ============================================================================
# 4. Matched pairs: home vs away against the same opponent
# ============================================================================
home <- matches[matches$Venue == "Home", ]
away <- matches[matches$Venue == "Away", ]
pairs <- merge(home, away, by = "opponent_rank", suffixes = c("_home", "_away"))
nrow(pairs)   # 23 matched pairs

# ---- 4a. Paired result table, McNemar and Bowker --------------------------------
paired_results <- with(pairs, table(Home = Result_home, Away = Result_away))
paired_results        # rows: result at home, columns: result away, same opponent
# Marginal homogeneity question: is the distribution of results the same at
# home and away? Off-diagonal cells are the informative (discordant) pairs.
rowSums(paired_results); colSums(paired_results)

# Bowker's test of symmetry for a k x k table (mcnemar.test does this for k > 2)
mcnemar.test(paired_results)

# Collapse to win / not win: a 2 x 2 matched-pairs table
pairs$win_home <- pairs$Result_home == "W"
pairs$win_away <- pairs$Result_away == "W"
win_tab <- with(pairs, table(Home_win = factor(win_home, c(TRUE, FALSE)),
                             Away_win = factor(win_away, c(TRUE, FALSE))))
win_tab
n12 <- win_tab["TRUE", "FALSE"]   # beat them at home only
n21 <- win_tab["FALSE", "TRUE"]   # beat them away only
z <- (n12 - n21) / sqrt(n12 + n21)                    # notes p.18
c(n12 = n12, n21 = n21, z = z, z2 = z^2, p = pchisq(z^2, 1, lower.tail = FALSE))
mcnemar.test(win_tab)                                 # with continuity correction
binom.test(n12, n12 + n21)                            # exact version (small n*)

# ---- 4b. Conditional logistic regression ---------------------------------------
# logit P(win_i) = alpha_opponent + beta * home: one alpha per opponent,
# removed by conditioning (notes p.21-24). Pairs with the same outcome
# home and away carry no information about beta.
matches$win  <- as.numeric(matches$Result == "W")
matches$home <- as.numeric(matches$Venue == "Home")
cl_fit <- clogit(win ~ home + strata(opponent_rank), method = "exact", data = matches)
summary(cl_fit)
c(conditional_OR = exp(unname(coef(cl_fit))), n12_over_n21 = n12 / n21)
# For 1:1 matched pairs the conditional MLE of the OR is exactly n12 / n21.

# ---- 4c. Paired goals -------------------------------------------------------------
pairs$diff_scored   <- pairs$goals_scored_home - pairs$goals_scored_away
pairs$diff_conceded <- pairs$goals_conceded_home - pairs$goals_conceded_away
t.test(pairs$goals_scored_home, pairs$goals_scored_away, paired = TRUE)
wilcox.test(pairs$goals_scored_home, pairs$goals_scored_away, paired = TRUE, exact = FALSE)
t.test(pairs$goals_conceded_home, pairs$goals_conceded_away, paired = TRUE)
wilcox.test(pairs$goals_conceded_home, pairs$goals_conceded_away, paired = TRUE, exact = FALSE)

# Conditional Poisson = binomial (notes, Week 6/8 p.19): if home and away
# goals against opponent k are Poisson with means RR*mu_k and mu_k, then
# home goals GIVEN the total are Binomial(total, RR / (1 + RR)), and the
# opponent effect mu_k cancels. So the home rate ratio is estimated with
# NO model for opponent strength:
cond_fit <- glm(cbind(goals_scored_home, goals_scored_away) ~ 1,
                family = binomial, data = pairs[pairs$goals_scored_home + pairs$goals_scored_away > 0, ])
RR_cond <- exp(coef(cond_fit))       # odds of a goal being "home" = rate ratio
c(RR_home = unname(RR_cond), exp(confint(cond_fit)))
# Same as the Poisson model of week 6 (RR = 2.00), now without assuming a
# straight-line effect of rank. Is the home advantage the same against every
# opponent? (residual deviance = homogeneity test) and does it change with
# opponent strength?
c(dev = deviance(cond_fit), df = df.residual(cond_fit),
  p = pchisq(deviance(cond_fit), df.residual(cond_fit), lower.tail = FALSE))
anova(cond_fit, update(cond_fit, . ~ opponent_rank), test = "Chisq")
# (counts are small, so these chi^2 p-values are approximate)


# ============================================================================
# 5. Square table: goals scored x goals conceded in the same match
# ============================================================================
# Classify each match by Ashford's goals (0, 1, 2+) and the opponent's goals
# (0, 1, 2+). Symmetry: P(score i-j) = P(score j-i), e.g. 2-0 as likely as 0-2.
matches$GS <- factor(pmin(matches$goals_scored, 2),   levels = 0:2, labels = c("0", "1", "2+"))
matches$GC <- factor(pmin(matches$goals_conceded, 2), levels = 0:2, labels = c("0", "1", "2+"))
square <- with(matches, table(Scored = GS, Conceded = GC))
square
sq <- as.data.frame(square)

# Symmetry: one parameter per unordered pair {i, j} (residence practical)
i <- as.integer(sq$Scored); j <- as.integer(sq$Conceded)
sq$symm <- factor(paste(pmin(i, j), pmax(i, j), sep = ","))
sq$Row  <- sq$Scored                                     # row effect for QS
sym_fit <- glm(Freq ~ symm,       family = poisson, data = sq)
qs_fit  <- glm(Freq ~ symm + Row, family = poisson, data = sq)
gof <- function(f) c(dev = deviance(f), df = df.residual(f),
                     p = pchisq(deviance(f), df.residual(f), lower.tail = FALSE))
rbind(symmetry = gof(sym_fit), quasi_symmetry = gof(qs_fit))
# Marginal homogeneity given quasi-symmetry: S vs QS (Caussinus' result)
anova(sym_fit, qs_fit, test = "Chisq")
mcnemar.test(square)                                     # Bowker, same idea
# Margins: Ashford's goals vs opponents' goals per match
rbind(scored = rowSums(square), conceded = colSums(square))
# Interpretation: symmetry is not rejected at 5%, but the margins lean
# towards Ashford (more 2+ scored than conceded); with only 46 matches the
# tests have little power. Note the small cells.

# 2 x 2 version: did Ashford score? did the opponent score? (McNemar)
score_tab <- with(matches, table(Ashford_scored = goals_scored > 0,
                                 Opponent_scored = goals_conceded > 0))
score_tab
mcnemar.test(score_tab)


# ============================================================================
# 6. Bradley-Terry model with a home (order) effect
# ============================================================================
# BT: logit P(i beats j) = beta_i - beta_j + delta * z, with z = +1 if i is at
# home and -1 if j is at home (notes p.34; baseball practical). Ties are not
# allowed, so use the 35 matches that were won or lost.
# Each opponent only played Ashford, so 23 separate opponent abilities
# would just reproduce the data. Instead give abilities a structure through
# final rank: beta_opp = -gamma * rank (a lower-ranked team is weaker).
wl <- droplevels(matches[matches$Result != "D", ])
wl$win <- as.numeric(wl$Result == "W")
wl$z   <- ifelse(wl$Venue == "Home", 1, -1)
nrow(wl)
bt_fit  <- glm(win ~ z + opponent_rank, family = binomial, data = wl)
bt_null <- glm(win ~ opponent_rank,     family = binomial, data = wl)
summary(bt_fit)
anova(bt_null, bt_fit, test = "Chisq")         # LRT for the home (order) effect
# Coefficients:
#   (Intercept) + gamma * rank = beta_Ashford - beta_opponent at a neutral venue
#   z: delta, half the home-away difference on the logit scale (2 * delta total)
round(c(delta = unname(coef(bt_fit)["z"]),
        home_vs_away_OR = unname(exp(2 * coef(bt_fit)["z"]))), 3)

# P(Ashford beats the opponent) with 95% CIs built on the logit scale,
# using the covariance matrix (as on the tennis slides)
bt_prob <- function(rank, z) {
  L <- c(1, z, rank); eta <- sum(L * coef(bt_fit))
  se <- sqrt(drop(t(L) %*% vcov(bt_fit) %*% L))
  c(p = plogis(eta), lwr = plogis(eta - 1.96 * se), upr = plogis(eta + 1.96 * se))
}
bt_table <- t(sapply(list("Champions (1), home" = c(1, 1), "Champions (1), neutral" = c(1, 0),
                          "Champions (1), away" = c(1, -1), "Rank 12, neutral" = c(12, 0),
                          "Bottom (24), away" = c(24, -1)),
                     function(a) bt_prob(a[1], a[2])))
round(bt_table, 3)
# Which opponent rank gives an even contest at a neutral venue? beta diff = 0
-coef(bt_fit)["(Intercept)"] / coef(bt_fit)["opponent_rank"]
# Optional cross-check with the BradleyTerry2 package, if installed: BTm
# needs results among the opponents too, which these data do not have.


# ============================================================================
# 7. Figures
# ============================================================================

# ---- FIGURE 1: ordinal match results -----------------------------------------------
save_png("w9_ordinal_results.png", width = 1600, height = 600)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3.5, 1))

# (a) Observed result distribution by venue and opponent band
obs <- with(matches, prop.table(table(interaction(Venue, Opp, sep = "\n"), Result), 1))
barplot(t(obs), col = result_cols, border = "white", las = 1, cex.names = 0.8,
        ylab = "Proportion of matches", main = "Observed results (L / D / W)\nby venue and opponent band")
legend("topright", fill = rev(result_cols), legend = rev(names(result_cols)), bty = "n",
       inset = c(0, -0.02), cex = 0.9)

# (b) Fitted P(win) and P(not lose) from the proportional odds model
rk <- 1:24
plot(NULL, xlim = c(1, 24), ylim = c(0, 1), xlab = "Opponent final rank (1 = best)",
     ylab = "Fitted probability", main = "Proportional odds model:\nP(win) and P(win or draw)")
for (v in c("Away", "Home")) {
  pr <- predict(po_add, newdata = data.frame(Venue = factor(v, levels = c("Away", "Home")),
                                             opponent_rank = rk), type = "probs")
  lines(rk, pr[, "W"], col = venue_cols[v], lwd = 3)
  lines(rk, pr[, "W"] + pr[, "D"], col = venue_cols[v], lwd = 2, lty = 2)
}
legend("bottomright", bty = "n", lwd = c(3, 3, 3, 2), lty = c(1, 1, 1, 2),
       col = c(venue_cols, "black", "black"), cex = 0.85,
       legend = c("Away", "Home", "P(win)", "P(win or draw)"))

# (c) Proportional odds check: slope from each binary split vs the common slope
pc <- rbind(split_tab[, c("home", "se_home")], PO = c(coef(po_add)[1], sqrt(diag(vcov(po_add)))[1]))
pr2 <- rbind(split_tab[, c("rank", "se_rank")], PO = c(coef(po_add)[2], sqrt(diag(vcov(po_add)))[2]))
yy <- c(6, 5, 4, 3, 2, 1)
est <- c(pc[, 1], 5 * pr2[, 1]); se <- c(pc[, 2], 5 * pr2[, 2])
plot(est, yy, pch = c(19, 19, 15, 19, 19, 15), cex = 1.4, xlim = range(c(est - 2 * se, est + 2 * se, 0)),
     col = rep(c("grey40", "grey40", "black"), 2), yaxt = "n", ylab = "",
     xlab = "Log-odds coefficient (95% CI)", main = "Proportional odds check:\nseparate splits vs common slope")
segments(est - 1.96 * se, yy, est + 1.96 * se, yy, lwd = 2, col = rep(c("grey40", "grey40", "black"), 2))
axis(2, at = yy, las = 1, cex.axis = 0.7,
     labels = c("Home: W/D vs L", "Home: W vs D/L", "Home: common (polr)",
                "Rank x5: W/D vs L", "Rank x5: W vs D/L", "Rank x5: common (polr)"))
abline(v = 0, lty = 2); abline(h = 3.5, col = "grey80")
dev.off()

# ---- FIGURE 2: matched pairs, home vs away against the same opponent ----------------
save_png("w9_matched_pairs.png", width = 1600, height = 600)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3.5, 1))

dumbbell <- function(h, a, ylab, main) {
  plot(NULL, xlim = c(0.5, 24.5), ylim = c(-0.3, max(h, a) + 0.5), xlab = "Opponent final rank",
       ylab = ylab, main = main)
  segments(pairs$opponent_rank, a, pairs$opponent_rank, h,
           col = ifelse(h > a, "#d95f02", ifelse(h < a, "grey45", "grey80")), lwd = 3)
  points(pairs$opponent_rank, a, pch = 19, col = venue_cols["Away"], cex = 1.3)
  points(pairs$opponent_rank, h, pch = 17, col = venue_cols["Home"], cex = 1.4)
  legend("topleft", bty = "n", pch = c(17, 19), col = venue_cols[c("Home", "Away")],
         legend = c("Home", "Away"), cex = 0.9)
}
dumbbell(pairs$goals_scored_home, pairs$goals_scored_away, "Goals scored by Ashford",
         sprintf("Goals scored vs the SAME opponent\nmean home - away = %.2f (paired p = %.3f)",
                 mean(pairs$diff_scored),
                 t.test(pairs$goals_scored_home, pairs$goals_scored_away, paired = TRUE)$p.value))
dumbbell(pairs$goals_conceded_home, pairs$goals_conceded_away, "Goals conceded by Ashford",
         sprintf("Goals conceded vs the SAME opponent\nmean home - away = %.2f (paired p = %.3f)",
                 mean(pairs$diff_conceded),
                 t.test(pairs$goals_conceded_home, pairs$goals_conceded_away, paired = TRUE)$p.value))

# (c) Paired result table as a heat map: below the diagonal = better at home
pr_mat <- unclass(paired_results)
image(1:3, 1:3, t(pr_mat)[, 3:1], col = colorRampPalette(c("white", "#d95f02"))(20),
      axes = FALSE, xlab = "Result AWAY", ylab = "Result at HOME",
      main = sprintf("Paired results (23 opponents)\nwins: home only %d, away only %d", n12, n21))
axis(1, at = 1:3, labels = colnames(pr_mat)); axis(2, at = 1:3, labels = rev(rownames(pr_mat)), las = 1)
for (r in 1:3) for (cc in 1:3) text(cc, 4 - r, pr_mat[r, cc], cex = 1.6, font = 2)
box()
dev.off()

# ---- FIGURE 3: square table, Bradley-Terry, ordinal training load ------------------
save_png("w9_square_bt_load.png", width = 1600, height = 600)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3.5, 1))

# (a) Scored x conceded square table with symmetry-model fitted counts
fit_sym <- matrix(fitted(sym_fit), 3, 3, dimnames = dimnames(square))
image(1:3, 1:3, t(unclass(square))[, 3:1], col = colorRampPalette(c("white", "#7570b3"))(20),
      axes = FALSE, xlab = "Goals conceded", ylab = "Goals scored",
      main = sprintf("Scorelines: observed (fitted under symmetry)\nsymmetry p = %.2f, QS p = %.2f",
                     gof(sym_fit)["p"], gof(qs_fit)["p"]))
axis(1, at = 1:3, labels = colnames(square)); axis(2, at = 1:3, labels = rev(rownames(square)), las = 1)
for (r in 1:3) for (cc in 1:3) text(cc, 4 - r, sprintf("%d\n(%.1f)", square[r, cc], fit_sym[r, cc]), cex = 1.1)
box()

# (b) Bradley-Terry: P(Ashford wins) vs opponent rank, home / neutral / away
plot(NULL, xlim = c(1, 24), ylim = c(0, 1), xlab = "Opponent final rank (1 = best)",
     ylab = "P(Ashford wins | not a draw)", main = "Bradley-Terry with home effect\n(95% CI bands)")
for (zz in c(-1, 0, 1)) {
  band <- t(sapply(rk, function(r) bt_prob(r, zz)))
  cl <- c("-1" = "grey45", "0" = "black", "1" = "#d95f02")[as.character(zz)]
  polygon(c(rk, rev(rk)), c(band[, "lwr"], rev(band[, "upr"])), col = adjustcolor(cl, 0.15), border = NA)
  lines(rk, band[, "p"], col = cl, lwd = 3, lty = if (zz == 0) 2 else 1)
}
points(wl$opponent_rank, jitter(wl$win, 0.15), pch = ifelse(wl$z == 1, 17, 19),
       col = adjustcolor(ifelse(wl$z == 1, "#d95f02", "grey45"), 0.7))
abline(h = 0.5, lty = 3)
legend("bottomright", bty = "n", lwd = 3, lty = c(1, 2, 1), cex = 0.85,
       col = c("#d95f02", "black", "grey45"), legend = c("Home", "Neutral", "Away"))

# (c) Training load as an ordinal response: fitted distribution by position
load_grid <- data.frame(position = factor(levels(players$position), levels = levels(players$position)),
                        age = median(players$age))
load_pr <- predict(po_load, newdata = load_grid, type = "probs")
obs_load <- prop.table(table(players$position, players$Load), 1)
bp <- barplot(t(load_pr), col = colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(5),
              border = "white", names.arg = levels(players$position), ylab = "Probability",
              main = paste0("Training load (ordinal) by position, age ", median(players$age),
                            "\nfitted (bars) vs observed (dots)"))
for (k in 1:4) points(bp, apply(obs_load, 1, function(r) sum(r[1:k])), pch = 19, cex = 0.9)
legend("topright", fill = colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(5),
       legend = paste("Load", 1:5), bty = "n", cex = 0.75, inset = c(0, 0.02))
dev.off()


# ============================================================================
# 8. Key results in one place (copy into the decisions log)
# ============================================================================
or_po <- exp(coef(po_add))
cat("\n================ WEEK 9 KEY RESULTS ================\n")
cat("PROPORTIONAL ODDS (Result L<D<W ~ Venue + rank):\n")
cat("  Home OR", round(or_po["VenueHome"], 2), "; rank OR per place", round(or_po["opponent_rank"], 3),
    "; LRT home p =", signif(anova(po_rank, po_add)$"Pr(Chi)"[2], 3),
    "; rank p =", signif(anova(po_venue, po_add)$"Pr(Chi)"[2], 3), "\n")
cat("  AIC: PO", round(AIC(po_add), 1), "vs multinomial", round(AIC(mn_add), 1), "\n")
cat("TRAINING LOAD (ordinal) ~ position + age: position p =",
    signif(anova(polr(Load ~ age, data = players), po_load)$"Pr(Chi)"[2], 3), "; age p =",
    signif(anova(polr(Load ~ position, data = players), po_load)$"Pr(Chi)"[2], 3), "\n")
cat("MATCHED PAIRS (23 opponents, home vs away):\n")
cat("  Wins home only / away only:", n12, "/", n21, "; McNemar p =",
    signif(mcnemar.test(win_tab)$p.value, 3), "; exact p =", signif(binom.test(n12, n12 + n21)$p.value, 3), "\n")
cat("  Conditional OR (clogit):", round(exp(coef(cl_fit)), 2), "\n")
cat("  Goals scored home - away:", round(mean(pairs$diff_scored), 2), "(paired t p =",
    signif(t.test(pairs$goals_scored_home, pairs$goals_scored_away, paired = TRUE)$p.value, 3), ")\n")
cat("  Conditional binomial home RR:", round(RR_cond, 2), "\n")
cat("SQUARE TABLE scored x conceded: symmetry p =", round(gof(sym_fit)["p"], 3),
    "; quasi-symmetry p =", round(gof(qs_fit)["p"], 3), "\n")
cat("BRADLEY-TERRY (W/L only, n =", nrow(wl), "): home-vs-away OR", round(exp(2 * coef(bt_fit)["z"]), 2),
    "; LRT p =", signif(anova(bt_null, bt_fit, test = "Chisq")$"Pr(>Chi)"[2], 3), "\n")
cat("Figures saved in:", normalizePath(out_dir), "\n")
cat("====================================================\n")

sessionInfo()
