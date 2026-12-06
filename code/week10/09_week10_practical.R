###############################################################################
# MTH6134 Statistical Modelling II - Group project
# Week 10 PRACTICAL (on the Week 9 lectures): proportional odds, symmetry
# models for square tables, and Bradley-Terry models
#
# PART A works through the practical and the Week 9 lecture examples:
#        A1 Mental health (mental.txt)       - proportional odds model
#        A2 Residence mobility               - symmetry, quasi-symmetry,
#                                              marginal homogeneity
#        A3 Tennis (lecture) and Baseball    - Bradley-Terry, home advantage,
#                                              CIs for win probabilities
# PART B applies the same methods to the project data (new analyses, not
#        repeated from 07_week9_contingency_tables_II.R):
#        B1 Goals scored 0/1/2/3+ as an ORDINAL response vs the Poisson model
#        B2 Paired home/away results: symmetry, QS, marginal homogeneity
#        B3 Bradley-Terry ranking of Ashford against opponent bands
#
# Files needed: mental.txt, league_players.csv, ashford_matches.csv
# Packages: MASS, nnet (ship with R); BradleyTerry2 is OPTIONAL (only for the
# baseball exercise - everything else is done with glm()).
###############################################################################


# ============================================================================
# 0. Setup
# ============================================================================
library(MASS)    # polr()
library(nnet)    # multinom()

out_dir <- "outputs"
if (!dir.exists(out_dir)) dir.create(out_dir)
graphics.off()
for (f in c("mental.txt", "ashford_matches.csv")) {
  if (!file.exists(f)) stop("Cannot find ", f, " - check the working directory (getwd())")
}
# (For JPEG instead, swap png() for jpeg(..., quality = 95) and use .jpg names.)
save_png <- function(name, width = 1000, height = 700) {
  png(file.path(out_dir, name), width = width, height = height, res = 120)
}
gof <- function(f) c(dev = deviance(f), df = df.residual(f),
                     p = pchisq(deviance(f), df.residual(f), lower.tail = FALSE))

# Symmetry coding for a k x k table stored row by row (practical A2):
# one factor level per unordered pair {i, j}
symm_factor <- function(row, col) {
  i <- as.integer(row); j <- as.integer(col)
  factor(paste(pmin(i, j), pmax(i, j), sep = ","))
}

# Bradley-Terry design matrix: +1 for player1, -1 for player2, reference
# player's column dropped. logit P(player1 wins) = beta_1 - beta_2
bt_design <- function(p1, p2, players, ref) {
  X <- matrix(0, length(p1), length(players), dimnames = list(NULL, players))
  X[cbind(seq_along(p1), match(p1, players))] <- 1
  X[cbind(seq_along(p2), match(p2, players))] <- X[cbind(seq_along(p2), match(p2, players))] - 1
  X[, colnames(X) != ref, drop = FALSE]
}

# P(i beats j) with a 95% CI from beta_i - beta_j and the covariance matrix
# (Week 9 notes p.33: Var(X - Y) = Var(X) + Var(Y) - 2 Cov(X, Y))
bt_prob <- function(beta, V, i, j, extra = 0, ref = "REF") {
  b <- c(beta, 0); names(b)[length(b)] <- ref
  Vf <- rbind(cbind(V, 0), 0); dimnames(Vf) <- list(names(b), names(b))
  d <- b[i] - b[j] + extra
  se <- sqrt(Vf[i, i] + Vf[j, j] - 2 * Vf[i, j])
  c(p = plogis(unname(d)), lwr = plogis(unname(d - 1.96 * se)), upr = plogis(unname(d + 1.96 * se)))
}


###############################################################################
# PART A - PRACTICAL AND LECTURE EXAMPLES
###############################################################################

# ============================================================================
# A1. Mental health: proportional odds model
# ============================================================================
# y: 1 well, 2 mild, 3 moderate, 4 impaired; x1 life events index; x2 SES (1 high)
mental <- read.table("mental.txt", header = TRUE)
mental$y <- factor(mental$y, levels = 1:4, ordered = TRUE)
table(mental$y)
summary(mental[, c("x1", "x2")])

# Q2: additive and interaction models.
# polr's parameterisation: logit P(Y <= j) = zeta_j - (b1 x1 + b2 x2), so a
# POSITIVE b pushes towards the IMPAIRED end of the scale.
polr1 <- polr(y ~ x1 + x2, data = mental, Hess = TRUE)
polr2 <- polr(y ~ x1 * x2, data = mental, Hess = TRUE)
summary(polr1)
ct <- coef(summary(polr1)); cbind(ct, p = 2 * pnorm(-abs(ct[, "t value"])))

# Q3: is the interaction needed? (LRT and AIC)
anova(polr1, polr2)
c(deviance_additive = deviance(polr1), deviance_interaction = deviance(polr2),
  AIC_additive = AIC(polr1), AIC_interaction = AIC(polr2))
# Drop in deviance < 1 on 1 df and AIC goes up: no interaction.

# Q4: checking proportional odds - separate binary logistic regressions for
# each cumulative split. glm models P(Y > j), so its slopes have the same
# sign as polr's betas; under PO they should all be about equal.
splits <- t(sapply(1:3, function(j) {
  f <- glm(as.integer(y) > j ~ x1 + x2, family = binomial, data = mental)
  c(split = j, x1 = unname(coef(f)["x1"]), se_x1 = sqrt(vcov(f)["x1", "x1"]),
    x2 = unname(coef(f)["x2"]), se_x2 = sqrt(vcov(f)["x2", "x2"]))
}))
rbind(splits, c(NA, coef(polr1)[1], sqrt(diag(vcov(polr1)))[1],
                    coef(polr1)[2], sqrt(diag(vcov(polr1)))[2]))
# Slopes across splits are well within one SE of each other: PO is reasonable.
# A second check (lecture housing example): the multinomial model, which
# drops the PO assumption, should not fit much better for its extra parameters
mn1 <- multinom(y ~ x1 + x2, data = mental, trace = FALSE)
c(AIC_proportional_odds = AIC(polr1), AIC_multinomial = AIC(mn1))

# Q5 (a)-(c): cumulative probabilities by hand from the fitted model
zeta <- polr1$zeta; b <- coef(polr1)
cum_logits <- sapply(list("x1=0,x2=0" = c(0, 0), "x1=5,x2=0" = c(5, 0), "x1=5,x2=1" = c(5, 1)),
                     function(x) zeta - sum(b * x))
round(rbind(cum_logits, plogis(cum_logits)), 4)   # top: logits, bottom: P(Y <= j)
# Odds ratios as in the practical, exp(-beta): multiply the odds of being in
# a BETTER (lower) category
round(c(OR_x1 = exp(-b["x1"]), OR_x2 = exp(-b["x2"])), 3)
exp(-confint(polr1))          # profile-likelihood CIs (note the order flips)

# Q6: probability of the last two categories (moderate or impaired)
x1_grid <- 0:9
p_bad <- sapply(0:1, function(s) rowSums(predict(polr1, newdata = data.frame(x1 = x1_grid, x2 = s),
                                                 type = "probs")[, 3:4]))
colnames(p_bad) <- c("SES low", "SES high"); round(cbind(x1 = x1_grid, p_bad), 3)


# ============================================================================
# A2. Residence mobility: symmetry and quasi-symmetry
# ============================================================================
residence <- data.frame(
  freq  = c(425, 17, 80, 36, 10, 555, 74, 47, 7, 34, 771, 33, 5, 14, 29, 452),
  R16   = factor(rep(c("NE", "MW", "S", "W"), each = 4), levels = c("NE", "MW", "S", "W")),
  R2004 = factor(rep(c("NE", "MW", "S", "W"), 4),       levels = c("NE", "MW", "S", "W")))
xtabs(freq ~ R16 + R2004, data = residence)
sum(residence$freq[residence$R16 == residence$R2004]) / sum(residence$freq)   # stayed put

# Q1: symmetry  pi_ij = pi_ji
residence$symm <- symm_factor(residence$R16, residence$R2004)
sym_res <- glm(freq ~ symm, family = poisson, data = residence)
# Q2: quasi-symmetry  log(pi_ij / pi_ji) = gamma_i - gamma_j  (row effect added)
qs_res  <- glm(freq ~ symm + R16, family = poisson, data = residence)
rbind(symmetry = gof(sym_res), quasi_symmetry = gof(qs_res))
# Q3: check the parameterisation numerically: log(mu_23) - log(mu_32) = gamma_2 - gamma_3
mu_qs <- matrix(fitted(qs_res), 4, byrow = TRUE, dimnames = list(levels(residence$R16), levels(residence$R2004)))
gam <- c(NE = 0, coef(qs_res)[grep("^R16", names(coef(qs_res)))])
names(gam) <- levels(residence$R16)
c(log_ratio_MW_S = log(mu_qs["MW", "S"] / mu_qs["S", "MW"]), gamma_MW_minus_S = unname(gam["MW"] - gam["S"]))
# Q4: symmetry fails badly; quasi-symmetry fits. Then
# symmetry = quasi-symmetry + marginal homogeneity, so S vs QS tests whether
# the regional distribution was the same at age 16 and in 2004:
anova(sym_res, qs_res, test = "Chisq")
rbind(at_16 = tapply(residence$freq, residence$R16, sum),
      in_2004 = tapply(residence$freq, residence$R2004, sum))
# Extra: quasi-independence - independence everywhere except the diagonal
residence$diag <- factor(ifelse(residence$R16 == residence$R2004, as.character(residence$R16), "off"))
qi_res <- glm(freq ~ R16 + R2004 + diag, family = poisson, data = residence)
rbind(independence = gof(glm(freq ~ R16 + R2004, family = poisson, data = residence)),
      quasi_independence = gof(qi_res))
# Independence is hopeless (85% never move); even among movers, where you
# move to depends on where you came from (QI is rejected too).


# ============================================================================
# A3. Bradley-Terry models
# ============================================================================
# ---- Tennis (lecture example), fitted with glm: BT is logistic regression ----
tennis <- data.frame(
  player1 = c(rep("Agassi", 5), rep("Federer", 4), rep("Henman", 3), rep("Hewitt", 2), "Roddick"),
  player2 = c("Agassi", "Federer", "Henman", "Hewitt", "Roddick", "Federer", "Henman", "Hewitt",
              "Roddick", "Henman", "Hewitt", "Roddick", "Hewitt", "Roddick", "Roddick"),
  win1 = c(0, 0, 0, 1, 1, 0, 3, 9, 5, 0, 0, 1, 0, 3, 0),
  win2 = c(0, 6, 0, 0, 0, 0, 1, 0, 0, 0, 2, 1, 0, 2, 0))
tennis <- tennis[tennis$win1 + tennis$win2 > 0, ]            # pairs that actually met
players_t <- c("Agassi", "Federer", "Henman", "Hewitt", "Roddick")
Xt <- bt_design(tennis$player1, tennis$player2, players_t, ref = "Roddick")
bt_tennis <- glm(cbind(win1, win2) ~ Xt - 1, family = binomial, data = tennis)
beta_t <- setNames(coef(bt_tennis), colnames(Xt)); V_t <- summary(bt_tennis)$cov.unscaled
dimnames(V_t) <- list(colnames(Xt), colnames(Xt))
round(sort(c(beta_t, Roddick = 0), decreasing = TRUE), 4)   # Federer 3.88 ... Roddick 0
round(V_t, 4)                                               # as on the slide
c(deviance = deviance(bt_tennis), df = df.residual(bt_tennis))
# P(Agassi beats Federer) with 95% CI: (0.008, 0.498) on the slide
round(bt_prob(beta_t, V_t, "Agassi", "Federer", ref = "Roddick"), 3)
round(bt_prob(beta_t, V_t, "Hewitt", "Roddick", ref = "Roddick"), 3)   # vs the reference player
# A match that never happened: Agassi vs Henman (0.78 on the slide)
round(bt_prob(beta_t, V_t, "Agassi", "Henman"), 3)
if (requireNamespace("BradleyTerry2", quietly = TRUE)) {
  tennis_f <- transform(tennis, player1 = factor(player1, levels = players_t),
                        player2 = factor(player2, levels = players_t))
  print(coef(BradleyTerry2::BTm(cbind(win1, win2), player1, player2, id = "player",
                                formula = ~ player, data = tennis_f, refcat = "Roddick")))
}

# ---- Baseball (practical), needs BradleyTerry2 for the data set --------------
if (requireNamespace("BradleyTerry2", quietly = TRUE)) {
  library(BradleyTerry2)
  data(baseball, package = "BradleyTerry2")
  baseball_raw <- baseball                                  # keep a plain copy
  # Q2: simple BT model, Baltimore is the reference (first level)
  baseballModel1 <- BTm(cbind(home.wins, away.wins), home.team, away.team,
                        data = baseball, id = "team")
  summary(baseballModel1)
  ab <- BTabilities(baseballModel1)
  ab[order(-ab[, "ability"]), ]                             # ranking
  abil <- ab[, "ability"]
  # Q3-Q4: win probabilities
  c(Milwaukee_beats_Baltimore = plogis(unname(abil["Milwaukee"] - abil["Baltimore"])),
    Cleveland_beats_NewYork   = plogis(unname(abil["Cleveland"] - abil["New York"])))
  # (labels follow levels(baseball_raw$home.team); check names(abil) below if NA)
  print(names(abil))
  # Q6: increase in Boston's ability for an even contest with Detroit
  unname(abil["Detroit"] - abil["Boston"])
  # Q7-Q8: home advantage
  baseball$home.team <- data.frame(team = baseball$home.team, at.home = 1)
  baseball$away.team <- data.frame(team = baseball$away.team, at.home = 0)
  baseballModel2 <- update(baseballModel1, formula = ~ team + at.home)
  summary(baseballModel2)
  anova(baseballModel1, baseballModel2)
  # Same models with glm: BT with home advantage = logistic regression with
  # +1/-1 team columns and an INTERCEPT (the home effect delta)
  teams <- levels(baseball_raw$home.team)
  Xb <- bt_design(as.character(baseball_raw$home.team), as.character(baseball_raw$away.team),
                  teams, ref = teams[1])
  glm_b1 <- glm(cbind(home.wins, away.wins) ~ Xb - 1, family = binomial, data = baseball_raw)
  glm_b2 <- glm(cbind(home.wins, away.wins) ~ Xb,     family = binomial, data = baseball_raw)
  round(cbind(BTm = coef(baseballModel1), glm = coef(glm_b1)), 4)
  anova(glm_b1, glm_b2, test = "Chisq")
} else {
  message("BradleyTerry2 not installed: skipping the baseball exercise. ",
          "Run install.packages('BradleyTerry2') to include it.")
}


###############################################################################
# PART B - THE SAME METHODS ON THE PROJECT DATA
###############################################################################
matches <- read.csv("ashford_matches.csv", header = TRUE)
matches$Venue  <- factor(matches$home_away, levels = c("Away", "Home"))
matches$Result <- factor(ifelse(matches$goals_scored > matches$goals_conceded, "W",
                         ifelse(matches$goals_scored == matches$goals_conceded, "D", "L")),
                         levels = c("L", "D", "W"))
matches$Band   <- factor(cut(matches$opponent_rank, c(0, 8, 16, 24), labels = c("Top8", "Mid8", "Bottom8")),
                         levels = c("Top8", "Mid8", "Bottom8"))


# ============================================================================
# B1. (mental health) Goals scored 0 / 1 / 2 / 3+ as an ORDINAL response
# ============================================================================
# The Poisson model (week 6) assumes a full count distribution; the
# proportional odds model only uses the ORDER of the goal categories.
matches$G <- factor(pmin(matches$goals_scored, 3), levels = 0:3,
                    labels = c("0", "1", "2", "3+"), ordered = TRUE)
table(matches$G)
po_goals <- polr(G ~ Venue + opponent_rank, data = matches, Hess = TRUE)
summary(po_goals)
anova(polr(G ~ opponent_rank, data = matches), po_goals)   # venue
anova(polr(G ~ Venue,         data = matches), po_goals)   # rank
round(cbind(OR = exp(coef(po_goals)), exp(confint(po_goals))), 3)
# Home: odds of scoring MORE goals (any cut-point) multiplied by exp(b_home)

# PO check (practical Q4): binary splits 0 | 1+, 0-1 | 2+, 0-2 | 3+
splits_g <- t(sapply(1:3, function(j) {
  f <- glm(as.integer(G) > j ~ Venue + opponent_rank, family = binomial, data = matches)
  c(split = j, home = unname(coef(f)["VenueHome"]), se_home = sqrt(vcov(f)["VenueHome", "VenueHome"]),
    rank = unname(coef(f)["opponent_rank"]), se_rank = sqrt(vcov(f)["opponent_rank", "opponent_rank"]))
}))
round(splits_g, 3)
# The home slope grows across splits, but the 3+ split rests on only 6
# matches (huge SE), so there is no clear evidence against PO.

# Poisson vs ordinal: P(Ashford scores 2 or more) for a few fixtures
pois_goals <- glm(goals_scored ~ Venue + opponent_rank, family = poisson, data = matches)
fx <- expand.grid(Venue = factor(c("Away", "Home"), levels = c("Away", "Home")), opponent_rank = c(1, 12, 24))
fx$P2plus_poisson <- 1 - ppois(1, predict(pois_goals, fx, type = "response"))
fx$P2plus_ordinal <- rowSums(predict(po_goals, fx, type = "probs")[, c("2", "3+")])
fx[, 3:4] <- round(fx[, 3:4], 3); fx
# The two models agree closely: the Poisson conclusions for Q2 do not hinge
# on the Poisson distribution being exactly right.


# ============================================================================
# B2. (residence) Paired results: home result vs away result, same opponent
# ============================================================================
home <- matches[matches$Venue == "Home", c("opponent_rank", "Result")]
away <- matches[matches$Venue == "Away", c("opponent_rank", "Result")]
pairs <- merge(home, away, by = "opponent_rank", suffixes = c("_home", "_away"))
paired <- as.data.frame(with(pairs, table(Home = Result_home, Away = Result_away)))
xtabs(Freq ~ Home + Away, data = paired)

paired$symm <- symm_factor(paired$Home, paired$Away)
sym_pr <- glm(Freq ~ symm,        family = poisson, data = paired)
qs_pr  <- glm(Freq ~ symm + Home, family = poisson, data = paired)
rbind(symmetry = gof(sym_pr), quasi_symmetry = gof(qs_pr))
mh_test <- anova(sym_pr, qs_pr, test = "Chisq")      # marginal homogeneity given QS
mh_test
round(coef(qs_pr)[grep("^Home", names(coef(qs_pr)))], 2)
# gamma_D, gamma_W > 0: for the same opponent, a "better at home than away"
# pair is more likely than the reverse. Marginal homogeneity (same
# distribution of results at home and away) is rejected - a sharper test
# than McNemar's on wins alone (07 script), because it uses draws too.
# Caveat: 23 pairs and a zero cell, so the chi^2 p-values are approximate.
rbind(home = table(pairs$Result_home), away = table(pairs$Result_away))


# ============================================================================
# B3. (tennis / baseball) Bradley-Terry ranking against opponent bands
# ============================================================================
# Each opponent only met Ashford, so 23 separate abilities cannot be
# estimated well (two games each, several all-win pairs -> separation).
# Group opponents into three "players" by final position and rank them
# against Ashford (reference, beta = 0), with a home order effect:
#   logit P(Ashford beats band b) = 0 - beta_b + delta * z,  z = +1 home, -1 away
# Draws are not allowed in the BT model, so the 35 decided matches are used.
wl <- droplevels(matches[matches$Result != "D", ])
wl$win <- as.numeric(wl$Result == "W")
wl$z   <- ifelse(wl$Venue == "Home", 1, -1)
nrow(wl); with(wl, table(Band, Venue, win))
Xband <- -sapply(levels(wl$Band), function(k) as.numeric(wl$Band == k))   # -beta_b columns
bt_band  <- glm(win ~ Xband + z - 1, family = binomial, data = wl)
bt_band0 <- glm(win ~ Xband - 1,     family = binomial, data = wl)
bt_equal <- glm(win ~ I(-rep(1, nrow(wl))) + z - 1, family = binomial, data = wl)
summary(bt_band)
anova(bt_band0, bt_band, test = "Chisq")   # home advantage
anova(bt_equal, bt_band, test = "Chisq")   # do the bands differ in ability?
beta_band <- coef(bt_band)[1:3]; names(beta_band) <- levels(wl$Band)
V_band <- vcov(bt_band)
ability <- c(Ashford = 0, beta_band)
round(sort(ability, decreasing = TRUE), 3)
# Ranking: Top 8 > Ashford > Middle 8 > Bottom 8, consistent with Ashford's
# 9th place. P(Ashford wins | decided) by venue, with CIs (notes p.33 method):
band_probs <- do.call(rbind, lapply(levels(wl$Band), function(k) {
  t(sapply(c(Home = 1, Neutral = 0, Away = -1), function(zv) {
    L <- setNames(rep(0, 4), names(coef(bt_band))); L[paste0("Xband", k)] <- -1; L["z"] <- zv
    e <- sum(L * coef(bt_band)); se <- sqrt(drop(t(L) %*% vcov(bt_band) %*% L))
    c(p = plogis(e), lwr = plogis(e - 1.96 * se), upr = plogis(e + 1.96 * se))
  }))
}))
rownames(band_probs) <- paste(rep(levels(wl$Band), each = 3), rownames(band_probs))
round(band_probs, 3)


# ============================================================================
# Figures
# ============================================================================

# ---- FIGURE 1: mental health ------------------------------------------------------
save_png("w10p_mental_health.png", width = 1600, height = 600)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3.5, 1))

plot(x1_grid, p_bad[, 1], type = "l", lwd = 3, ylim = c(0, 1), xlab = "Life events index",
     ylab = "P(Y > 2): moderate or impaired", main = "Q6: P(moderate or impaired)\nby life events and SES")
lines(x1_grid, p_bad[, 2], lwd = 3, lty = 2, col = "#2166ac")
obs_bad <- as.integer(mental$y) > 2
points(mental$x1 + ifelse(mental$x2 == 1, 0.15, -0.15), jitter(as.numeric(obs_bad), 0.1), pch = ifelse(mental$x2 == 1, 17, 19),
       col = adjustcolor(ifelse(mental$x2 == 1, "#2166ac", "black"), 0.6))
legend("topleft", bty = "n", lwd = 3, lty = c(1, 2), col = c("black", "#2166ac"),
       legend = c("SES low (x2 = 0)", "SES high (x2 = 1)"))

# Parallel cumulative logits: the proportional odds assumption made visible
plot(NULL, xlim = c(0, 9), ylim = c(-4, 5), xlab = "Life events index", ylab = "logit P(Y <= j)",
     main = "Fitted cumulative logits are parallel\n(the PO assumption)")
for (j in 1:3) for (s in 0:1) {
  abline(a = zeta[j] - b["x2"] * s, b = -b["x1"], lwd = 2, lty = s + 1,
         col = c("#1b9e77", "#d95f02", "#7570b3")[j])
}
legend("topright", bty = "n", lwd = 2, col = c("#1b9e77", "#d95f02", "#7570b3", "black", "black"),
       lty = c(1, 1, 1, 1, 2), cex = 0.85,
       legend = c("j = 1 (well)", "j = 2 (mild or better)", "j = 3 (moderate or better)", "SES low", "SES high"))

est <- c(splits[, "x1"], coef(polr1)["x1"], splits[, "x2"], coef(polr1)["x2"])
se  <- c(splits[, "se_x1"], sqrt(diag(vcov(polr1)))["x1"], splits[, "se_x2"], sqrt(diag(vcov(polr1)))["x2"])
yy  <- 8:1
plot(est, yy, pch = rep(c(19, 19, 19, 15), 2), cex = 1.4, xlim = range(est + 2 * se, est - 2 * se, 0),
     yaxt = "n", ylab = "", xlab = "Slope (95% CI)", main = "Q4: PO check, slope per split\nvs common polr slope",
     col = rep(c("grey40", "grey40", "grey40", "black"), 2))
segments(est - 1.96 * se, yy, est + 1.96 * se, yy, lwd = 2, col = rep(c("grey40", "grey40", "grey40", "black"), 2))
axis(2, at = yy, las = 1, cex.axis = 0.75,
     labels = c(paste("x1: Y >", 1:3), "x1: polr", paste("x2: Y >", 1:3), "x2: polr"))
abline(v = 0, lty = 2); abline(h = 4.5, col = "grey80")
dev.off()

# ---- FIGURE 2: residence and tennis -------------------------------------------------
save_png("w10p_residence_tennis.png", width = 1600, height = 600)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3.5, 1))

tab_r <- xtabs(freq ~ R16 + R2004, data = residence)
pct <- 100 * prop.table(tab_r, 1)
image(1:4, 1:4, t(log(unclass(tab_r)))[, 4:1], col = colorRampPalette(c("white", "#08519c"))(30),
      axes = FALSE, xlab = "Region in 2004", ylab = "Region at 16",
      main = sprintf("Residence mobility (row %%)\n%.0f%% never moved", 100 * sum(diag(tab_r)) / sum(tab_r)))
axis(1, at = 1:4, labels = colnames(tab_r)); axis(2, at = 1:4, labels = rev(rownames(tab_r)), las = 1)
for (r in 1:4) for (cc in 1:4) text(cc, 5 - r, sprintf("%d\n(%.0f%%)", tab_r[r, cc], pct[r, cc]),
                                   col = ifelse(r == cc, "white", "black"), cex = 0.9)
box()

off <- which(row(tab_r) != col(tab_r) & row(tab_r) < col(tab_r), arr.ind = TRUE)
obs_lr <- log(tab_r[off] / t(tab_r)[off])
fit_lr <- gam[off[, 1]] - gam[off[, 2]]
plot(fit_lr, obs_lr, pch = 19, cex = 1.4, xlim = range(c(fit_lr, obs_lr)) + c(-0.3, 0.3),
     ylim = range(c(fit_lr, obs_lr)) + c(-0.3, 0.3),
     xlab = "Quasi-symmetry: gamma_i - gamma_j", ylab = "Observed log(n_ij / n_ji)",
     main = sprintf("Quasi-symmetry fits (p = %.2f)\nsymmetry would put every point at 0",
                    gof(qs_res)["p"]))
abline(0, 1, lty = 2, col = "red"); abline(h = 0, v = 0, col = "grey80")
text(fit_lr, obs_lr, paste(rownames(tab_r)[off[, 1]], "vs", colnames(tab_r)[off[, 2]]), pos = 4, cex = 0.8)

ab_t <- sort(c(beta_t, Roddick = 0))
se_t <- c(sqrt(diag(V_t)), Roddick = 0)[names(ab_t)]
yy <- seq_along(ab_t)
plot(ab_t, yy, pch = 15, cex = 1.5, xlim = range(ab_t - 2 * se_t, ab_t + 2 * se_t), yaxt = "n", ylab = "",
     xlab = "Ability beta (Roddick = 0), 95% CI", main = "Tennis: Bradley-Terry abilities\n(lecture example)")
segments(ab_t - 1.96 * se_t, yy, ab_t + 1.96 * se_t, yy, lwd = 2)
axis(2, at = yy, labels = names(ab_t), las = 1)
abline(v = 0, lty = 2)
dev.off()

# ---- FIGURE 3: project data ---------------------------------------------------------
save_png("w10p_project.png", width = 1600, height = 600)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3.5, 1))

rk <- 1:24
plot(NULL, xlim = c(1, 24), ylim = c(0, 1), xlab = "Opponent final rank (1 = best)",
     ylab = "P(Ashford scores 2 or more)", main = "B1 Goals: ordinal (PO) vs Poisson model\nP(2+ goals)")
for (v in c("Away", "Home")) {
  nd <- data.frame(Venue = factor(v, levels = c("Away", "Home")), opponent_rank = rk)
  cl <- if (v == "Home") "#d95f02" else "grey40"
  lines(rk, rowSums(predict(po_goals, nd, type = "probs")[, c("2", "3+")]), col = cl, lwd = 3)
  lines(rk, 1 - ppois(1, predict(pois_goals, nd, type = "response")), col = cl, lwd = 2, lty = 2)
}
legend("topleft", bty = "n", lwd = c(3, 3, 3, 2), lty = c(1, 1, 1, 2), cex = 0.85,
       col = c("#d95f02", "grey40", "black", "black"),
       legend = c("Home", "Away", "Proportional odds", "Poisson"))

pt <- xtabs(Freq ~ Home + Away, data = paired)
fq <- matrix(fitted(qs_pr), 3, 3, dimnames = dimnames(pt))
image(1:3, 1:3, t(unclass(pt))[, 3:1], col = colorRampPalette(c("white", "#d95f02"))(20), axes = FALSE,
      xlab = "Result AWAY", ylab = "Result at HOME",
      main = sprintf("B2 Paired results: observed (QS fit)\nmarginal homogeneity p = %.3f", mh_test$"Pr(>Chi)"[2]))
axis(1, at = 1:3, labels = colnames(pt)); axis(2, at = 1:3, labels = rev(rownames(pt)), las = 1)
for (r in 1:3) for (cc in 1:3) text(cc, 4 - r, sprintf("%d\n(%.1f)", pt[r, cc], fq[r, cc]), cex = 1.2)
box()

ab_b <- sort(ability)
se_b <- c(Ashford = 0, sqrt(diag(V_band))[1:3])
names(se_b)[-1] <- levels(wl$Band); se_b <- se_b[names(ab_b)]
yy <- seq_along(ab_b)
plot(ab_b, yy, pch = 15, cex = 1.5, col = ifelse(names(ab_b) == "Ashford", "#d95f02", "black"),
     xlim = range(ab_b - 2 * se_b, ab_b + 2 * se_b), yaxt = "n", ylab = "",
     xlab = "Ability (Ashford = 0), 95% CI",
     main = sprintf("B3 Bradley-Terry: Ashford vs opponent bands\nhome effect delta = %.2f (p = %.3f)",
                    coef(bt_band)["z"], anova(bt_band0, bt_band, test = "Chisq")$"Pr(>Chi)"[2]))
segments(ab_b - 1.96 * se_b, yy, ab_b + 1.96 * se_b, yy, lwd = 2,
         col = ifelse(names(ab_b) == "Ashford", "#d95f02", "black"))
axis(2, at = yy, labels = names(ab_b), las = 1)
abline(v = 0, lty = 2)
dev.off()


# ============================================================================
# Key results in one place (copy into the decisions log)
# ============================================================================
cat("\n================ WEEK 10 PRACTICAL: KEY RESULTS ================\n")
cat("A1 mental: b(x1) =", round(b["x1"], 3), ", b(x2) =", round(b["x2"], 3),
    "; interaction LRT =", round(deviance(polr1) - deviance(polr2), 3),
    "; OR(x1) =", round(exp(-b["x1"]), 2), ", OR(x2) =", round(exp(-b["x2"]), 2), "\n")
cat("A2 residence: symmetry dev", round(deviance(sym_res), 1), "on", df.residual(sym_res),
    "df; QS dev", round(deviance(qs_res), 2), "on", df.residual(qs_res), "df (p =",
    round(gof(qs_res)["p"], 3), ")\n")
cat("A3 tennis: P(Agassi beats Federer) =", paste(round(bt_prob(beta_t, V_t, "Agassi", "Federer"), 3), collapse = ", "), "\n")
cat("B1 goals (ordinal): home OR", round(exp(coef(po_goals)["VenueHome"]), 2),
    "; rank OR", round(exp(coef(po_goals)["opponent_rank"]), 3), "\n")
cat("B2 paired results: symmetry p =", round(gof(sym_pr)["p"], 3), "; QS p =", round(gof(qs_pr)["p"], 3),
    "; marginal homogeneity p =", round(mh_test$"Pr(>Chi)"[2], 3), "\n")
cat("B3 BT bands: abilities", paste(names(ability), round(ability, 2), sep = "=", collapse = ", "),
    "; home delta", round(coef(bt_band)["z"], 2), "\n")
cat("Figures saved in:", normalizePath(out_dir), "\n")
cat("================================================================\n")

sessionInfo()
