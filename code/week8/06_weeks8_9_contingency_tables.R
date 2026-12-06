###############################################################################
# MTH6134 Statistical Modelling II - Group project
# Weeks 8 and 9 PC sessions: Contingency tables I and II (lectured weeks 6 and 8)
#
# Data Brief tasks:
#   Week 8: "Explore relationships between categorical variables in the data."
#   Week 9: "Continue with the categorical analyses from the previous session."
#
# This script answers project Q3 ("Is the training load-injury link the same
# across positions?") with contingency-table methods, and links back to the
# age x load interaction found with binomial regression (weeks 4-6).
#
# Follows the Weeks 6 and 8 notes and lecture R code (Jamaican lizards,
# belief in afterlife, alcohol/cigarette/marijuana, college plans,
# blue-collar workers) and the Weeks 8-9 practical (cakes: interaction as a
# difference of differences; housing: multinomial logit; student drug use:
# backward selection and independence graphs; Whickham: Simpson's paradox).
#
# Sections
#   0. Setup: categorical versions of the variables
#   1. Two-way tables and the chi-squared test of association
#   2. Logistic and log-linear models give the same odds ratio
#   3. Interaction = difference of differences of log-means (cakes practical)
#   4. Three-way tables: injured x load x position   (project Q3)
#   5. Three-way tables: injured x load x age        (the effect modifier)
#   6. Marginal vs conditional odds ratios: collapsibility and Simpson
#   7. Graphical log-linear model for injured x load x age x prev_injuries
#   8. Matches: result (W/D/L) by venue and opponent strength, multinomial logit
#   9. Figures (three PNGs in outputs/)
#  10. Key results in one place
###############################################################################


# ============================================================================
# 0. Setup
# ============================================================================

library(nnet)    # multinom() for the multinomial logit (ships with R)

players_file <- "league_players.csv"
matches_file <- "ashford_matches.csv"
out_dir <- "outputs"
if (!dir.exists(out_dir)) dir.create(out_dir)
graphics.off()
set.seed(6134)   # for simulated / Monte Carlo p-values
for (f in c(players_file, matches_file)) {
  if (!file.exists(f)) stop("Cannot find ", f, " - check the working directory (getwd())")
}

# (For JPEG instead, swap png() for jpeg(..., quality = 95) and use .jpg names.)
save_png <- function(name, width = 1000, height = 700) {
  png(file.path(out_dir, name), width = width, height = height, res = 120)
}

players <- read.csv(players_file, header = TRUE)
matches <- read.csv(matches_file, header = TRUE)

# Categorical versions. Bands are chosen so every cell of the main tables
# has a reasonable expected count (checked below).
players$Injured  <- factor(ifelse(players$injured == 1, "Yes", "No"), levels = c("No", "Yes"))
players$Position <- factor(players$position, levels = c("GK", "DEF", "MID", "FWD"))
players$Load     <- cut(players$training_load, c(0, 2, 3, 5), labels = c("1-2", "3", "4-5"))
players$Age      <- cut(players$age, c(16, 23, 27, 36), labels = c("17-23", "24-27", "28-36"))
players$Prev     <- cut(players$prev_injuries, c(-1, 0, 1, 4), labels = c("0", "1", "2+"))

matches$Venue  <- factor(matches$home_away, levels = c("Away", "Home"))
matches$Result <- factor(ifelse(matches$goals_scored > matches$goals_conceded, "W",
                         ifelse(matches$goals_scored == matches$goals_conceded, "D", "L")),
                         levels = c("L", "D", "W"))
matches$Opp    <- cut(matches$opponent_rank, c(0, 8, 16, 24), labels = c("Top 8", "Middle 8", "Bottom 8"))

# Odds ratio of a 2x2 table with Wald CI on the log scale.
# 0.5 is added to every cell only if a cell is zero (Haldane correction).
odds_ratio <- function(tab) {
  if (any(tab == 0)) tab <- tab + 0.5
  or <- (tab[1, 1] * tab[2, 2]) / (tab[1, 2] * tab[2, 1])
  se <- sqrt(sum(1 / tab))
  c(OR = or, lwr = exp(log(or) - 1.96 * se), upr = exp(log(or) + 1.96 * se))
}


# ============================================================================
# 1. Two-way tables and the chi-squared test of association
# ============================================================================
# H0: independence. Expected counts e_ij = n_i+ n_+j / n.
# X^2 = sum (n_ij - e_ij)^2 / e_ij ~ chi^2_{(r-1)(c-1)} (needs e_ij not too small)

# Worked by hand for injured x load (as in the lizards example)
tab_IL <- with(players, table(Load, Injured))
addmargins(tab_IL)
expected_IL <- outer(rowSums(tab_IL), colSums(tab_IL)) / sum(tab_IL)
round(expected_IL, 2)
X2_IL <- sum((tab_IL - expected_IL)^2 / expected_IL)
c(X2 = X2_IL, df = (nrow(tab_IL) - 1) * (ncol(tab_IL) - 1),
  p = pchisq(X2_IL, (nrow(tab_IL) - 1) * (ncol(tab_IL) - 1), lower.tail = FALSE))
chisq.test(tab_IL, correct = FALSE)          # same

# All the two-way tables of interest in one go
pairs_to_test <- list(c("Injured", "Position"), c("Injured", "Load"),
                      c("Injured", "Age"),      c("Injured", "Prev"),
                      c("Position", "Load"),    c("Age", "Load"),
                      c("Age", "Prev"),         c("Load", "Prev"),
                      c("Position", "Age"))
assoc <- do.call(rbind, lapply(pairs_to_test, function(v) {
  tab <- table(players[[v[1]]], players[[v[2]]])
  ct  <- suppressWarnings(chisq.test(tab, correct = FALSE))
  data.frame(table = paste(v, collapse = " x "), X2 = round(unname(ct$statistic), 2),
             df = unname(ct$parameter), p = signif(ct$p.value, 3),
             min_expected = round(min(ct$expected), 1))
}))
assoc
# Every minimum expected count is well above 5, so the chi^2 approximation
# is trustworthy here.

# Where does the association come from? Standardised (adjusted) residuals:
# values beyond +/- 2 mark cells with more / fewer players than independence predicts
round(chisq.test(tab_IL, correct = FALSE)$stdres, 2)
round(chisq.test(with(players, table(Prev, Injured)), correct = FALSE)$stdres, 2)
# Injury is associated with load, age and injury history but NOT with
# position on its own.


# ============================================================================
# 2. Logistic and log-linear models give the same odds ratio
# ============================================================================
# (Belief-in-afterlife example.) Treat injured as a response (binomial, fixed
# row totals) or model all cell counts as Poisson: the Load x Injured
# interaction in the log-linear model equals the Load effect in the logistic.
cells_IL <- as.data.frame(tab_IL)            # one row per cell, column Freq
loglin_IL <- glm(Freq ~ Load * Injured, family = poisson, data = cells_IL)

wide_IL <- data.frame(Load = levels(players$Load),
                      yes = tab_IL[, "Yes"], no = tab_IL[, "No"])
logit_IL <- glm(cbind(yes, no) ~ Load, family = binomial, data = wide_IL)

round(cbind(logistic = coef(logit_IL)[-1],
            loglinear_interaction = coef(loglin_IL)[c("Load3:InjuredYes", "Load4-5:InjuredYes")]), 5)
# Identical. exp() = odds ratio of injury vs load 1-2:
round(exp(coef(logit_IL)[-1]), 3)
# Check one by hand from the table (load 4-5 vs 1-2)
odds_ratio(tab_IL[c("4-5", "1-2"), c("Yes", "No")])

# The saturated log-linear model has deviance 0; dropping the interaction
# gives the independence model, whose deviance is the LR version of X^2
indep_IL <- glm(Freq ~ Load + Injured, family = poisson, data = cells_IL)
c(G2 = deviance(indep_IL), df = df.residual(indep_IL),
  p = pchisq(deviance(indep_IL), df.residual(indep_IL), lower.tail = FALSE), X2 = X2_IL)


# ============================================================================
# 3. Interaction = difference of differences of log-means (cakes practical)
# ============================================================================
# In the saturated model, u_12(rs) = (log mu_rs - log mu_r1) - (log mu_1s - log mu_11)
log_mu <- matrix(predict(loglin_IL, type = "link"), nrow = nlevels(players$Load),
                 dimnames = list(levels(players$Load), levels(players$Injured)))
# (as.data.frame(table) lists Load fastest, so fill by column)
log_mu
dd <- (log_mu["4-5", "Yes"] - log_mu["4-5", "No"]) - (log_mu["1-2", "Yes"] - log_mu["1-2", "No"])
c(difference_of_differences = dd, coefficient = unname(coef(loglin_IL)["Load4-5:InjuredYes"]))


# ============================================================================
# 4. Three-way table: injured x load x position  (project Q3)
# ============================================================================
# Is the load-injury association the same in every position?
# -> test the three-way interaction Load:Position:Injured (homogeneous association)
cells_ILP <- as.data.frame(with(players, table(Load, Position, Injured)))
sum(cells_ILP$Freq == 0); sum(cells_ILP$Freq < 5)        # sparseness check

ILP_sat  <- glm(Freq ~ Load * Position * Injured, family = poisson, data = cells_ILP)
anova(ILP_sat, test = "Chisq")      # terms added sequentially (college plans style)

ILP_homog <- glm(Freq ~ (Load + Position + Injured)^2, family = poisson, data = cells_ILP)
c(dev = deviance(ILP_homog), df = df.residual(ILP_homog),
  p = pchisq(deviance(ILP_homog), df.residual(ILP_homog), lower.tail = FALSE))
# Large p: no evidence that the load-injury odds ratios differ by position.

# Conditional independence of Injured and Position given Load
ILP_ci <- glm(Freq ~ Load * Position + Load * Injured, family = poisson, data = cells_ILP)
c(dev = deviance(ILP_ci), df = df.residual(ILP_ci),
  p = pchisq(deviance(ILP_ci), df.residual(ILP_ci), lower.tail = FALSE))
# Also not rejected: once load is known, position tells us nothing more
# about injury. So the table is COLLAPSIBLE over position for the
# load-injury association (collapsibility condition, notes p.45).

# The same answer from the logistic side: Load x Position interaction
anova(glm(Injured ~ Load + Position, family = binomial, data = players),
      glm(Injured ~ Load * Position, family = binomial, data = players), test = "Chisq")

# Load effect (4-5 vs 1-2) within each position, and a common
# Mantel-Haenszel odds ratio (valid because the ORs look homogeneous)
players$HighLoad <- factor(ifelse(players$training_load >= 4, "High (4-5)", "Not high (1-3)"),
                           levels = c("High (4-5)", "Not high (1-3)"))
mh_pos <- mantelhaen.test(with(players, table(HighLoad, Injured, Position))[, c("Yes", "No"), ])
mh_pos
or_by_position <- t(sapply(levels(players$Position), function(pos) {
  odds_ratio(with(players[players$Position == pos, ], table(HighLoad, Injured))[, c("Yes", "No")])
}))
round(or_by_position, 2)


# ============================================================================
# 5. Three-way table: injured x load x age  (the effect modifier)
# ============================================================================
cells_ILA <- as.data.frame(with(players, table(Load, Age, Injured)))
ILA_homog <- glm(Freq ~ (Load + Age + Injured)^2, family = poisson, data = cells_ILA)
ILA_sat   <- glm(Freq ~ Load * Age * Injured, family = poisson, data = cells_ILA)
anova(ILA_homog, ILA_sat, test = "Chisq")
# Small p: the load-injury association DIFFERS across age bands - the
# contingency-table version of the age x load interaction from week 4.

# Equivalent logistic model (injured as response, Load x Age interaction)
anova(glm(Injured ~ Load + Age, family = binomial, data = players),
      glm(Injured ~ Load * Age, family = binomial, data = players), test = "Chisq")

# Odds ratios of injury for HIGH (4-5) vs NOT HIGH (1-3) load within each age band
or_by_age <- t(sapply(levels(players$Age), function(a) {
  odds_ratio(with(players[players$Age == a, ], table(HighLoad, Injured))[, c("Yes", "No")])
}))
round(or_by_age, 2)
# A Mantel-Haenszel common OR would be MISLEADING here because the ORs are
# not homogeneous (young players: below 1; older players: well above 1).

# Partial tables, as in the notes (one 2x2 table per age band)
with(players, ftable(Age, HighLoad, Injured))


# ============================================================================
# 6. Marginal vs conditional odds ratios: collapsibility and Simpson
# ============================================================================
or_marginal <- odds_ratio(with(players, table(HighLoad, Injured))[, c("Yes", "No")])
or_compare <- rbind(Marginal = or_marginal, or_by_age, or_by_position)
round(or_compare, 2)
# - Over POSITION: conditional ORs are similar to each other and to the
#   marginal OR -> collapsing over position is safe.
# - Over AGE: conditional ORs range from below 1 to about 7, so the
#   marginal OR (about 2.5) describes nobody well -> NOT collapsible.
#   This is effect modification; in its extreme form (sign reversal in
#   every stratum) it becomes Simpson's paradox, as in the Whickham data.

# A Simpson-type check for position: goalkeepers look injury-prone overall
with(players, round(prop.table(table(Position == "GK", Injured), 1), 3))
# ... but is that because of who the goalkeepers are? Compare within age bands
round(with(players, tapply(injured, list(Age, GK = Position == "GK"), mean)), 3)
with(players, table(Age, GK = Position == "GK"))
# Young goalkeepers are rarely injured, older ones often: the GK effect
# depends on age (small numbers - only 62 goalkeepers - so treat as a lead,
# not a finding).


# ============================================================================
# 7. Graphical log-linear model: Injured x Load x Age x Prev
# ============================================================================
# Four variables, 2 x 3 x 3 x 3 = 54 cells. Start from all two-way
# interactions plus the Injured:Load:Age term found in section 5, then drop
# the term with the largest p-value one at a time while p > 0.05 (as in the
# student drug use practical). drop1() respects hierarchy, so a two-way term
# inside a three-way term cannot be dropped.
cells4 <- as.data.frame(with(players, table(Injured, Load, Age, Prev)))
c(cells = nrow(cells4), zeros = sum(cells4$Freq == 0), under5 = sum(cells4$Freq < 5))

fit4 <- glm(Freq ~ Injured * Load * Age + (Injured + Load + Age + Prev)^2,
            family = poisson, data = cells4)
c(dev = deviance(fit4), df = df.residual(fit4),
  p = pchisq(deviance(fit4), df.residual(fit4), lower.tail = FALSE))

selection_log <- NULL
repeat {
  d <- drop1(fit4, test = "Chisq")
  d <- d[rownames(d) != "<none>", ]
  worst <- rownames(d)[which.max(d$"Pr(>Chi)")]
  if (max(d$"Pr(>Chi)") < 0.05) break
  selection_log <- rbind(selection_log,
                         data.frame(dropped = worst, LRT = round(d[worst, "LRT"], 2),
                                    df = d[worst, "Df"], p = round(d[worst, "Pr(>Chi)"], 3)))
  fit4 <- update(fit4, as.formula(paste(". ~ . -", worst)))
}
selection_log
formula(fit4)
drop1(fit4, test = "Chisq")
c(dev = deviance(fit4), df = df.residual(fit4),
  p = pchisq(deviance(fit4), df.residual(fit4), lower.tail = FALSE))
# Several cells are small, so treat the overall chi^2 GOF with some caution
# (as the practical notes for the drug-use data).

# Edges of the independence graph = pairs of variables that appear
# together in some term of the selected model
term_vars <- strsplit(attr(terms(fit4), "term.labels"), ":")
edges <- unique(do.call(rbind, lapply(term_vars[lengths(term_vars) > 1], function(v) {
  t(combn(sort(v), 2))
})))
edges
# Expected: Injured-Load, Injured-Age, Load-Age (from the 3-way term) and
# Injured-Prev. Prev is linked only to Injured, so Injured SEPARATES Prev
# from {Load, Age}: by the multiway collapsibility result, the
# Injured-Load-Age analysis is not distorted by ignoring Prev.


# ============================================================================
# 8. Matches: result (W/D/L) by venue and opponent strength
# ============================================================================
tab_VR <- with(matches, table(Venue, Result))
addmargins(tab_VR)
ct_VR <- chisq.test(tab_VR, correct = FALSE)
ct_VR; round(ct_VR$expected, 1); round(ct_VR$stdres, 2)
fisher.test(tab_VR)                               # exact test, small n

tab_OR <- with(matches, table(Opp, Result))
tab_OR
suppressWarnings(chisq.test(tab_OR)$expected)     # some expected counts < 5
chisq.test(tab_OR, simulate.p.value = TRUE, B = 20000)   # Monte Carlo p-value
fisher.test(tab_OR)

# Multinomial logit (housing practical): Result as a 3-category response,
# baseline = Loss. log(pi_j / pi_L) = b_j0 + b_j1 Home + b_j2 rank
mn_null <- multinom(Result ~ 1, data = matches, trace = FALSE)
mn_add  <- multinom(Result ~ Venue + opponent_rank, data = matches, trace = FALSE)
summary(mn_add)
anova(mn_null, mn_add)                            # LRT for both terms together
round(exp(coef(mn_add)), 3)                       # odds of D or W relative to L
c(AIC_null = AIC(mn_null), AIC_additive = AIC(mn_add))
grid_m <- expand.grid(Venue = factor(c("Away", "Home"), levels = c("Away", "Home")),
                      opponent_rank = c(1, 12, 24))
cbind(grid_m, round(predict(mn_add, newdata = grid_m, type = "probs"), 2))

# Equivalence with logistic regression for one category (housing Q5):
# Win vs Loss only, using the matches that ended in W or L
wl <- droplevels(matches[matches$Result != "D", ])
round(rbind(multinom_W_vs_L = coef(mn_add)["W", ],
            logistic_W_vs_L = coef(glm(Result == "W" ~ Venue + opponent_rank,
                                       family = binomial, data = wl))), 3)
# Close but not identical: the multinomial estimates all logits jointly
# (and uses the draws), while the binary model only sees W and L matches.


# ============================================================================
# 9. Figures
# ============================================================================

# ---- FIGURE 1: mosaic plots of the two-way tables -------------------------------
# Tile area = cell count; colour = standardised residual under independence
# (blue: more than expected, red: fewer; |res| > 2 solid, > 4 darker).
save_png("w8_mosaic_two_way.png", width = 1500, height = 1000)
par(mfrow = c(2, 3))
mosaicplot(with(players, table(Position, Injured)), shade = TRUE,
           main = sprintf("Position x Injured (p = %.2f)", assoc$p[1]))
mosaicplot(with(players, table(Load, Injured)), shade = TRUE,
           main = sprintf("Training load x Injured (p = %.3f)", assoc$p[2]))
mosaicplot(with(players, table(Age, Injured)), shade = TRUE,
           main = sprintf("Age x Injured (p = %.3f)", assoc$p[3]))
mosaicplot(with(players, table(Prev, Injured)), shade = TRUE,
           main = sprintf("Previous injuries x Injured (p = %.1e)", assoc$p[4]))
mosaicplot(with(players, table(Position, Load)), shade = TRUE,
           main = sprintf("Position x Training load (p = %.3f)", assoc$p[5]))
mosaicplot(tab_VR, shade = TRUE,
           main = sprintf("Ashford: Venue x Result (p = %.3f)", ct_VR$p.value))
dev.off()

# ---- FIGURE 2: conditional vs marginal odds ratios (Q3 answer) -------------------
save_png("w8_conditional_odds_ratios.png", width = 1500, height = 650)
par(mfrow = c(1, 2), mar = c(4.5, 9, 3.5, 1))

# (a) Forest plot: OR of injury, high vs not-high load
fp <- or_compare
grp_col <- c("black", rep("#b2182b", nlevels(players$Age)), rep("#1b9e77", nlevels(players$Position)))
yy <- rev(seq_len(nrow(fp)))
plot(fp[, "OR"], yy, log = "x", pch = 15, cex = 1.4, col = grp_col,
     xlim = range(fp[, c("lwr", "upr")]) * c(1, 3), yaxt = "n", ylab = "",
     xlab = "Odds ratio of injury: load 4-5 vs load 1-3 (log scale, 95% CI)",
     main = "Load-injury odds ratio: marginal and conditional")
segments(fp[, "lwr"], yy, fp[, "upr"], yy, lwd = 2, col = grp_col)
axis(2, at = yy, las = 1, cex.axis = 0.85,
     labels = c("Marginal (all players)", paste("Age", levels(players$Age)),
                paste("Position", levels(players$Position))))
abline(v = 1, lty = 2)
abline(v = or_marginal["OR"], lty = 3, col = "grey40")
legend("topright", bty = "n", cex = 0.8, pch = 15, col = c("#b2182b", "#1b9e77"),
       legend = c(sprintf("Within age bands (3-way p = %.3f)",
                          anova(ILA_homog, ILA_sat, test = "Chisq")$"Pr(>Chi)"[2]),
                  sprintf("Within positions (3-way p = %.2f)",
                          pchisq(deviance(ILP_homog), df.residual(ILP_homog), lower.tail = FALSE))))

# (b) Partial tables as injury rates: load bands within each age band
par(mar = c(4.5, 4.5, 3.5, 1))
rates <- with(players, tapply(injured, list(Load, Age), mean))
ns    <- with(players, table(Load, Age))
bp <- barplot(rates, beside = TRUE, col = c("#2166ac", "#969696", "#b2182b"),
              border = "white", ylim = c(0, 0.55), ylab = "Proportion injured",
              xlab = "Age band", main = "Partial tables: injury rate by load within age band")
text(bp, rates, paste0("n=", ns), pos = 3, cex = 0.7)
legend("topleft", bty = "n", fill = c("#2166ac", "#969696", "#b2182b"),
       legend = paste("Load", levels(players$Load)))
dev.off()

# ---- FIGURE 3: independence graph of the selected graphical model ------------------
save_png("w8_independence_graph.png", width = 1400, height = 650)
par(mfrow = c(1, 2), mar = c(1, 1, 3.5, 1))

node_xy <- rbind(Injured = c(0.5, 0.5), Load = c(0.15, 0.85), Age = c(0.15, 0.15),
                 Prev = c(0.9, 0.5))
plot(NULL, xlim = c(0, 1.05), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "",
     main = paste("Independence graph:", paste(attr(terms(fit4), "term.labels")[
       lengths(strsplit(attr(terms(fit4), "term.labels"), ":")) > 1], collapse = ", ")))
for (i in seq_len(nrow(edges))) {
  a <- node_xy[edges[i, 1], ]; b <- node_xy[edges[i, 2], ]
  segments(a[1], a[2], b[1], b[2], lwd = 4, col = "grey40")
}
symbols(node_xy[, 1], node_xy[, 2], circles = rep(0.09, 4), inches = FALSE, add = TRUE,
        bg = c("#d95f02", "#2166ac", "#b2182b", "#7570b3"), fg = "white")
text(node_xy[, 1], node_xy[, 2], rownames(node_xy), col = "white", font = 2)
mtext("No Prev-Load or Prev-Age edge: Prev is independent of Load and Age given Injured",
      side = 1, line = -1, cex = 0.8)

# (b) Strength of each retained association: LRT for dropping it
par(mar = c(4.5, 10, 3.5, 1))
d_final <- drop1(fit4, test = "Chisq")[-1, ]
bp3 <- barplot(rev(d_final$LRT), names.arg = rev(rownames(d_final)), horiz = TRUE, las = 1,
        col = "#d95f02", border = "white", xlim = c(0, max(d_final$LRT) * 1.35),
        xlab = "LRT for dropping the term (deviance change)",
        main = sprintf("Selected model: deviance %.1f on %d df (p = %.2f)",
                       deviance(fit4), df.residual(fit4),
                       pchisq(deviance(fit4), df.residual(fit4), lower.tail = FALSE)))
# each term has its own df, so label each bar with its df and p-value
text(rev(d_final$LRT), bp3, pos = 4, cex = 0.85,
     labels = sprintf("df = %d, p = %.1e", rev(d_final$Df), rev(d_final$"Pr(>Chi)")))
dev.off()


# ============================================================================
# 10. Key results in one place (copy into the decisions log)
# ============================================================================
cat("\n================ WEEKS 8-9 KEY RESULTS ================\n")
cat("Two-way chi^2 (Injured with): Position p =", assoc$p[1], "| Load p =", assoc$p[2],
    "| Age p =", assoc$p[3], "| Prev p =", assoc$p[4], "\n")
cat("Q3 - load x position x injured: homogeneous association p =",
    signif(pchisq(deviance(ILP_homog), df.residual(ILP_homog), lower.tail = FALSE), 3),
    "; Injured indep. Position | Load p =",
    signif(pchisq(deviance(ILP_ci), df.residual(ILP_ci), lower.tail = FALSE), 3), "\n")
cat("   MH common OR (high vs not-high load, across positions):",
    round(mh_pos$estimate, 2), "(", round(mh_pos$conf.int, 2), ")\n")
cat("Load x age x injured: 3-way LRT p =",
    signif(anova(ILA_homog, ILA_sat, test = "Chisq")$"Pr(>Chi)"[2], 3), "\n")
cat("   OR high vs not-high load by age band:", round(or_by_age[, "OR"], 2),
    "; marginal", round(or_marginal["OR"], 2), "\n")
cat("Graphical model:", deparse(formula(fit4)), "\n")
cat("   deviance", round(deviance(fit4), 2), "on", df.residual(fit4), "df\n")
cat("Matches: Venue x Result chi^2 p =", signif(ct_VR$p.value, 3),
    "; Fisher p =", signif(fisher.test(tab_VR)$p.value, 3), "\n")
cat("Figures saved in:", normalizePath(out_dir), "\n")
cat("=======================================================\n")

sessionInfo()
