###############################################################################
# MTH6134 Statistical Modelling II - Group project
# Weeks 8 and 9 PRACTICAL: contingency tables and log-linear models
#
# Data Brief task (week 9): "Continue with the categorical analyses from the
# previous session."
#
# PART A works through the four exercises of the Weeks 8-9 practical
#        (bacteria in cakes, Copenhagen housing, student drug use, Whickham /
#        Simpson's paradox), with a few corrections and extra checks.
# PART B applies each exercise's technique to the project data:
#        A1 cakes    -> B1 Injured x training load: which load levels differ?
#        A2 housing  -> B2 Ashford results (L/D/W): multinomial + stepAIC
#        A3 students -> B3 five-way graphical model for the players
#        A4 Whickham -> B4 marginal vs conditional associations (Simpson)
#
# Builds on 06_weeks8_9_contingency_tables.R (same bands and helpers).
# Packages: MASS, nnet (both ship with R).
###############################################################################


# ============================================================================
# 0. Setup
# ============================================================================
library(MASS)   # housing data, stepAIC()
library(nnet)   # multinom()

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

# Odds ratio of a 2x2 table (rows: exposure yes/no, cols: outcome yes/no)
# with a Wald CI; 0.5 added to every cell only if a cell is zero
odds_ratio <- function(tab) {
  if (any(tab == 0)) tab <- tab + 0.5
  or <- (tab[1, 1] * tab[2, 2]) / (tab[1, 2] * tab[2, 1])
  se <- sqrt(sum(1 / tab))
  c(OR = or, lwr = exp(log(or) - 1.96 * se), upr = exp(log(or) + 1.96 * se))
}
gof <- function(f) c(dev = deviance(f), df = df.residual(f),
                     p = pchisq(deviance(f), df.residual(f), lower.tail = FALSE))

# Backward elimination with drop1() (as in the student drug-use exercise):
# drop the term with the largest p-value while p > alpha. 'protect' lists
# terms that must stay (e.g. margins fixed by the sampling design).
backward_loglin <- function(fit, alpha = 0.05, protect = character(0)) {
  log <- NULL
  repeat {
    d <- drop1(fit, test = "Chisq")
    d <- d[!(rownames(d) %in% c("<none>", protect)), , drop = FALSE]
    if (nrow(d) == 0 || max(d$"Pr(>Chi)") < alpha) break
    worst <- rownames(d)[which.max(d$"Pr(>Chi)")]
    log <- rbind(log, data.frame(dropped = worst, LRT = round(d[worst, "LRT"], 2),
                                 df = d[worst, "Df"], p = round(d[worst, "Pr(>Chi)"], 3)))
    fit <- update(fit, as.formula(paste(". ~ . -", worst)))
  }
  list(fit = fit, steps = log)
}

# Edges of the independence graph: variable pairs sharing a model term
graph_edges <- function(fit) {
  tv <- strsplit(attr(terms(fit), "term.labels"), ":")
  unique(do.call(rbind, lapply(tv[lengths(tv) > 1], function(v) t(combn(sort(v), 2)))))
}

# Draw an independence graph from an edge list and node coordinates
draw_graph <- function(edges, xy, cols, main) {
  plot(NULL, xlim = c(-0.1, 1.1), ylim = c(-0.1, 1.1), axes = FALSE, xlab = "", ylab = "", main = main)
  for (i in seq_len(nrow(edges))) {
    a <- xy[edges[i, 1], ]; b <- xy[edges[i, 2], ]
    segments(a[1], a[2], b[1], b[2], lwd = 4, col = "grey40")
  }
  symbols(xy[, 1], xy[, 2], circles = rep(0.1, nrow(xy)), inches = FALSE, add = TRUE,
          bg = cols, fg = "white")
  text(xy[, 1], xy[, 2], rownames(xy), col = "white", font = 2, cex = 0.9)
}


###############################################################################
# PART A - THE PRACTICAL EXERCISES
###############################################################################

# ============================================================================
# A1. Bacteria in cakes (3 x 3 table)
# ============================================================================
cakes <- data.frame(
  Cake     = factor(rep(c("Eclairs", "Napoleons", "Custard"), each = 3),
                    levels = c("Custard", "Eclairs", "Napoleons")),
  Bacteria = factor(rep(c("Low", "Medium", "High"), times = 3), levels = c("Low", "Medium", "High")),
  Count    = c(92, 37, 46, 53, 15, 19, 75, 19, 12))

# Q1: sequence of models and analysis of deviance
m0 <- glm(Count ~ 1,               family = poisson, data = cakes)
m1 <- glm(Count ~ Cake,            family = poisson, data = cakes)
m2 <- glm(Count ~ Cake + Bacteria, family = poisson, data = cakes)
m3 <- glm(Count ~ Cake * Bacteria, family = poisson, data = cakes)   # saturated
anova(m0, m1, m2, m3, test = "Chisq")
summary(m3)

# Q2: fitted log-means and adjusted log-means (minus the intercept)
logmu_tbl <- matrix(predict(m3, newdata = expand.grid(Cake = levels(cakes$Cake),
                                                      Bacteria = levels(cakes$Bacteria))),
                    nrow = 3, dimnames = list(levels(cakes$Cake), levels(cakes$Bacteria)))
adj_logmu <- logmu_tbl - coef(m3)["(Intercept)"]
round(adj_logmu, 4)

# Q3: every interaction term = a difference of differences of log-means
dd <- outer(levels(cakes$Cake)[-1], levels(cakes$Bacteria)[-1], Vectorize(function(r, s) {
  (adj_logmu[r, s] - adj_logmu[r, "Low"]) - (adj_logmu["Custard", s] - adj_logmu["Custard", "Low"])
}))
dimnames(dd) <- list(levels(cakes$Cake)[-1], levels(cakes$Bacteria)[-1])
round(dd, 4)
round(coef(m3)[grep(":", names(coef(m3)))], 4)      # identical

# Q4: odds of High vs Medium bacteria for each cake
odds_H_vs_M <- exp(logmu_tbl[, "High"] - logmu_tbl[, "Medium"])
round(cbind(log_odds = log(odds_H_vs_M), odds = odds_H_vs_M), 4)
odds_H_vs_M["Eclairs"] / odds_H_vs_M["Custard"]     # about 1.97

# Q5: keep only the 'High' interaction terms. R cannot drop single levels of
# an interaction, so build the two dummy variables by hand. NOTE: put them in
# the data frame (not X$... inside the formula as in the handout) so that
# predict() on new data uses the new data, not the old design matrix.
cakes$EclairsHigh   <- as.numeric(cakes$Cake == "Eclairs"   & cakes$Bacteria == "High")
cakes$NapoleonsHigh <- as.numeric(cakes$Cake == "Napoleons" & cakes$Bacteria == "High")
m4 <- glm(Count ~ Cake + Bacteria + EclairsHigh + NapoleonsHigh, family = poisson, data = cakes)
anova(m4, m3, test = "Chisq")      # dropping the 'Medium' interactions is fine
summary(m4)
cbind(cakes[, 1:3], fit_m4 = round(fitted(m4), 2),
      log_obs = round(log(cakes$Count), 3), log_fit_m4 = round(predict(m4), 3))
# Low -> Medium: the same drop on the log scale for every cake (no interaction);
# High: fitted exactly, which is where the interaction lives.


# ============================================================================
# A2. Copenhagen housing satisfaction (multinomial logit)
# ============================================================================
data(housing, package = "MASS")
str(housing)                       # Sat (Low < Medium < High), Infl, Type, Cont, Freq

# Q1: saturated multinomial model (Freq as case weights)
house_mult <- multinom(Sat ~ Infl * Type * Cont, weights = Freq, data = housing, trace = FALSE)

# Q2: stepwise selection by AIC
house_step <- stepAIC(house_mult, trace = FALSE)
house_step$anova                   # the path taken
house_final <- multinom(Sat ~ Infl + Type + Cont, weights = Freq, data = housing, trace = FALSE)
c(deviance = deviance(house_final), AIC = AIC(house_final))

# Q3: coefficients = log-odds of Medium (or High) vs Low
round(coef(house_final), 3)
round(exp(coef(house_final)), 2)   # e.g. Infl High: odds of High vs Low sat. x about 5

# Q4: fitted probabilities for every covariate pattern
hnames <- lapply(housing[, -5], levels)
house_grid <- expand.grid(hnames[-1])
house_pred <- cbind(house_grid, round(predict(house_final, house_grid, type = "probs"), 2))
head(house_pred, 6)

# Q5: equivalence with log-linear and logistic models.
# (i) EXACT: the multinomial model equals a Poisson log-linear model that
#     includes the full Infl*Type*Cont interaction (fixing every covariate
#     margin) plus Sat and its two-way interactions with each covariate.
house_loglin <- glm(Freq ~ Infl * Type * Cont + Sat * (Infl + Type + Cont),
                    family = poisson, data = housing)
mu  <- fitted(house_loglin)
cell <- interaction(housing$Infl, housing$Type, housing$Cont)
p_loglin <- mu / ave(mu, cell, FUN = sum)                     # P(Sat | covariates)
p_mult   <- predict(house_final, housing, type = "probs")[cbind(seq_len(nrow(housing)),
                                                                as.integer(housing$Sat))]
all.equal(unname(p_loglin), unname(p_mult), tolerance = 1e-4) # TRUE (up to nnet's tolerance)

# (ii) The handout's binary model HighSat ~ Infl + Type + Cont compares High
#      with Low AND Medium combined, so its coefficients are close to, but not
#      the same as, the High-vs-Low column of the multinomial model:
housing$HighSat <- as.numeric(housing$Sat == "High")
logit_high <- glm(HighSat ~ Infl + Type + Cont, family = binomial, weights = Freq, data = housing)
logit_HvL  <- glm(HighSat ~ Infl + Type + Cont, family = binomial, weights = Freq,
                  data = housing[housing$Sat != "Medium", ])
round(rbind(multinom_High_vs_Low = coef(house_final)["High", ],
            logistic_High_vs_LowMed = coef(logit_high),
            logistic_High_vs_Low_only = coef(logit_HvL)), 3)
# Same story, same signs and similar sizes, but only the log-linear model in
# (i) reproduces the multinomial fit exactly.

# Week 9 notes: the ordinal (proportional odds) alternative uses 8 parameters, not 14
house_polr <- polr(Sat ~ Infl + Type + Cont, weights = Freq, data = housing)
c(AIC_multinomial = AIC(house_final), AIC_proportional_odds = AIC(house_polr))


# ============================================================================
# A3. Student drug use (five-way table)
# ============================================================================
students <- data.frame(
  alcohol   = c(rep("Yes", 16), rep("No", 16)),
  cigarette = rep(c(rep("Yes", 8), rep("No", 8)), 2),
  sex       = rep(c(rep("F", 2), rep("M", 2)), 8),
  race      = rep(c(rep("White", 4), rep("Other", 4)), 4),
  marijuana = rep(c("Yes", "No"), 16),
  freq      = c(405, 268, 453, 228, 23, 23, 30, 19, 13, 218, 28, 201, 2, 19, 1, 18,
                1, 17, 1, 17, 0, 1, 1, 8, 1, 117, 1, 133, 0, 12, 0, 17))

# Q1: all two-way interactions, goodness of fit
m_full2 <- glm(freq ~ (alcohol + cigarette + sex + race + marijuana)^2,
               family = poisson, data = students)
gof(m_full2)
c(cells = nrow(students), zeros = sum(students$freq == 0), under5 = sum(students$freq < 5))
# 11 of 32 cells have counts below 5: treat the chi^2 approximation with care.

# Q2: backward elimination, KEEPING sex:race as the question asks. Sex and
# race describe how the sample was drawn, so their joint margin is fixed by
# design and must stay in the model (notes, weeks 6 and 8, p.16).
sel_protected <- backward_loglin(m_full2, protect = "sex:race")
sel_protected$steps
formula(sel_protected$fit); gof(sel_protected$fit)
# The handout's own code also drops sex:race (final AC, AS, AR, AM, CM, SM,
# deviance 20.5 on 20 df). Reproduce that version for comparison:
sel_free <- backward_loglin(m_full2)
sel_free$steps
gof(sel_free$fit)
# Q3: either way cigarette use is linked only to alcohol and marijuana, so it
# is independent of sex and race given alcohol and marijuana use.
graph_edges(sel_protected$fit)


# ============================================================================
# A4. Smoking and survival in Whickham: Simpson's paradox
# ============================================================================
whickham <- data.frame(
  Age     = factor(rep(c("18-24", "25-34", "35-44", "45-54", "55-64", "65-74", "75+"), each = 4),
                   levels = c("18-24", "25-34", "35-44", "45-54", "55-64", "65-74", "75+")),
  Smoke   = factor(rep(c("Yes", "Yes", "No", "No"), 7), levels = c("No", "Yes")),
  Outcome = factor(rep(c("Dead", "Alive"), 14), levels = c("Dead", "Alive")),
  Freq    = c(2, 53, 1, 61,   3, 121, 5, 152,   14, 95, 7, 114,   27, 103, 12, 66,
              51, 64, 40, 81, 29, 7, 101, 28,   13, 0, 64, 0))

# Marginal association (collapsed over age)
marg <- aggregate(Freq ~ Smoke + Outcome, data = whickham, FUN = sum)
m_marg <- glm(Freq ~ Smoke * Outcome, family = poisson, data = marg)
exp(coef(m_marg)["SmokeYes:OutcomeAlive"])     # OR(alive), smokers vs non-smokers: 1.46

# Age-specific odds ratios (odds of being ALIVE, smokers vs non-smokers)
or_age <- t(sapply(levels(whickham$Age), function(a) {
  s <- whickham[whickham$Age == a, ]
  tab <- xtabs(Freq ~ Smoke + Outcome, data = s)[c("Yes", "No"), c("Alive", "Dead")]
  if (sum(tab[, "Alive"]) == 0) return(c(OR = NA, lwr = NA, upr = NA))   # 75+: everyone died
  odds_ratio(tab)
}))
round(or_age, 2)

# Conditional association with log-linear models. The 75+ group is left out:
# every woman in it died, so it carries no information on the smoking-survival
# odds ratio and would force a fitted count of 0 (infinite parameter).
w6 <- droplevels(whickham[whickham$Age != "75+", ])
m_homog <- glm(Freq ~ Age * Smoke + Age * Outcome + Smoke * Outcome, family = poisson, data = w6)
m_ci    <- glm(Freq ~ Age * Smoke + Age * Outcome,                   family = poisson, data = w6)
gof(m_homog)                                           # common OR across ages: fits
anova(m_ci, m_homog, test = "Chisq")                   # smoking matters given age
exp(coef(m_homog)["SmokeYes:OutcomeAlive"])            # common conditional OR: about 0.65
exp(confint.default(m_homog)["SmokeYes:OutcomeAlive", ])
# Marginal OR > 1 but conditional OR < 1: smokers were younger, and age is
# the dominant cause of death. Collapsing over age is not allowed because age
# is associated with BOTH smoking and survival (collapsibility condition).
round(prop.table(xtabs(Freq ~ Age + Smoke, data = whickham), 2), 3)   # smokers younger


###############################################################################
# PART B - THE SAME TECHNIQUES ON THE PROJECT DATA
###############################################################################
players <- read.csv(players_file, header = TRUE)
matches <- read.csv(matches_file, header = TRUE)
players$Injured  <- factor(ifelse(players$injured == 1, "Yes", "No"), levels = c("No", "Yes"))
players$Position <- factor(players$position, levels = c("GK", "DEF", "MID", "FWD"))
players$Load5    <- factor(players$training_load, levels = 1:5)
players$Load     <- cut(players$training_load, c(0, 2, 3, 5), labels = c("1-2", "3", "4-5"))
players$Age      <- cut(players$age, c(16, 23, 27, 36), labels = c("17-23", "24-27", "28-36"))
players$Prev     <- cut(players$prev_injuries, c(-1, 0, 1, 4), labels = c("0", "1", "2+"))
matches$Venue    <- factor(matches$home_away, levels = c("Away", "Home"))
matches$Result   <- factor(ifelse(matches$goals_scored > matches$goals_conceded, "W",
                           ifelse(matches$goals_scored == matches$goals_conceded, "D", "L")),
                           levels = c("L", "D", "W"))
matches$Opp      <- cut(matches$opponent_rank, c(0, 8, 16, 24), labels = c("Top 8", "Middle 8", "Bottom 8"))


# ============================================================================
# B1. (cakes) Injured x training load 1-5: which load levels differ?
# ============================================================================
cells_LI <- as.data.frame(with(players, table(Load5, Injured)))
names(cells_LI)[3] <- "Count"
xtabs(Count ~ Injured + Load5, data = cells_LI)

l0 <- glm(Count ~ 1,               family = poisson, data = cells_LI)
l1 <- glm(Count ~ Load5,           family = poisson, data = cells_LI)
l2 <- glm(Count ~ Load5 + Injured, family = poisson, data = cells_LI)
l3 <- glm(Count ~ Load5 * Injured, family = poisson, data = cells_LI)   # saturated
anova(l0, l1, l2, l3, test = "Chisq")

# Adjusted log-means and difference of differences (vs load 1)
lm_tbl <- xtabs(log(Count) ~ Load5 + Injured, data = cells_LI)
log_odds_injury <- lm_tbl[, "Yes"] - lm_tbl[, "No"]
round(cbind(log_odds = log_odds_injury, odds = exp(log_odds_injury),
            diff_of_diff_vs_load1 = log_odds_injury - log_odds_injury["1"]), 3)
round(coef(l3)[grep(":", names(coef(l3)))], 3)        # the same differences of differences

# Cakes Q5 idea: keep interaction terms only for loads 4 and 5 (loads 1-3
# share one injury odds), then collapse them into a single 'high load' term
cells_LI$Load4Inj <- as.numeric(cells_LI$Load5 == "4" & cells_LI$Injured == "Yes")
cells_LI$Load5Inj <- as.numeric(cells_LI$Load5 == "5" & cells_LI$Injured == "Yes")
cells_LI$HighInj  <- cells_LI$Load4Inj + cells_LI$Load5Inj
l4 <- glm(Count ~ Load5 + Injured + Load4Inj + Load5Inj, family = poisson, data = cells_LI)
l5 <- glm(Count ~ Load5 + Injured + HighInj,             family = poisson, data = cells_LI)
anova(l5, l4, l3, test = "Chisq")
rbind(independence = gof(l2), loads_4_and_5 = gof(l4), single_high_term = gof(l5))
exp(cbind(OR = coef(l5)["HighInj"], confint.default(l5)["HighInj", , drop = FALSE]))
cbind(cells_LI[, 1:3], fitted_l5 = round(fitted(l5), 1))
# Loads 1-3 carry the same injury odds; loads 4 and 5 both about double them.
# Marginally this is a THRESHOLD at load 4, not a steady rise per load point.
# (Weeks 4-8 showed the load effect depends on age, so this is an average.)


# ============================================================================
# B2. (housing) Ashford results L/D/W: multinomial on a weighted table
# ============================================================================
res_tab <- as.data.frame(with(matches, table(Venue, Opp, Result)))
res_mult <- multinom(Result ~ Venue * Opp, weights = Freq, data = res_tab, trace = FALSE)
res_step <- stepAIC(res_mult, trace = FALSE)
res_step$anova
formula(res_step)
res_final <- multinom(Result ~ Venue + Opp, weights = Freq, data = res_tab, trace = FALSE)
round(exp(coef(res_final)), 2)          # odds of D (or W) vs L
res_grid <- expand.grid(Venue = levels(matches$Venue), Opp = levels(matches$Opp))
res_pred <- cbind(res_grid, round(predict(res_final, res_grid, type = "probs"), 2))
res_pred
# Log-linear equivalence, as in A2 (i): fix the Venue x Opp margin
res_loglin <- glm(Freq ~ Venue * Opp + Result * (Venue + Opp), family = poisson, data = res_tab)
mu_r <- fitted(res_loglin)
p_ll <- mu_r / ave(mu_r, interaction(res_tab$Venue, res_tab$Opp), FUN = sum)
p_mn <- predict(res_final, res_tab, type = "probs")[cbind(seq_len(nrow(res_tab)), as.integer(res_tab$Result))]
all.equal(unname(p_ll), unname(p_mn), tolerance = 1e-3)
# Only 46 matches: stepAIC's choice is fragile, and the week 9 proportional
# odds model (4 parameters) is a more economical summary of the same pattern.


# ============================================================================
# B3. (students) Five-way graphical model for the players
# ============================================================================
cells5 <- as.data.frame(with(players, table(Injured, Load, Age, Prev, Position)))
c(cells = nrow(cells5), zeros = sum(cells5$Freq == 0), under5 = sum(cells5$Freq < 5))
# 216 cells for 620 players: very sparse, so the deviance GOF test is NOT
# reliable here; use the LRTs between models (more robust) to choose terms.
fit5 <- glm(Freq ~ Injured * Load * Age + (Injured + Load + Age + Prev + Position)^2,
            family = poisson, data = cells5)
sel5 <- backward_loglin(fit5)
sel5$steps
formula(sel5$fit)
drop1(sel5$fit, test = "Chisq")
gof(sel5$fit)
edges5 <- graph_edges(sel5$fit)
edges5
# Expected: Injured-Load-Age triangle, Injured-Prev, Prev-Position.
# Position reaches Injured only through Prev: Position is independent of
# injury given injury history - consistent with Q3 (position does not
# modify or predict injury risk once the other factors are known).
# Caveat: the search started from all two-way terms plus Injured:Load:Age
# only; other three-way terms (e.g. Position:Age:Injured) were not offered,
# because with 216 sparse cells they cannot be estimated reliably. The
# goalkeeper x age pattern is therefore checked separately in B4.
# Prev-Position: goalkeepers have an unusual history distribution (few with
# exactly one previous injury) - a difference in shape, not in mean, which is
# why the week 6 Poisson model for prev_injuries did not detect it.
with(players, round(prop.table(table(Position, Prev), 1), 2))


# ============================================================================
# B4. (Whickham) Marginal vs conditional associations in the players data
# ============================================================================
players$GK       <- factor(ifelse(players$Position == "GK", "GK", "Outfield"), levels = c("GK", "Outfield"))
players$HighLoad <- factor(ifelse(players$training_load >= 4, "High", "Not high"), levels = c("High", "Not high"))

simpson_table <- function(expo) {
  marg <- odds_ratio(table(players[[expo]], players$Injured)[, c("Yes", "No")])
  cond <- t(sapply(levels(players$Age), function(a) {
    s <- players[players$Age == a, ]
    odds_ratio(table(s[[expo]], s$Injured)[, c("Yes", "No")])
  }))
  rbind(Marginal = marg, cond)
}
simpson_GK   <- simpson_table("GK")         # odds of injury, GK vs outfield
simpson_load <- simpson_table("HighLoad")   # odds of injury, load 4-5 vs 1-3
round(simpson_GK, 2); round(simpson_load, 2)

# Log-linear tests (as for Whickham): homogeneous association across age
# bands, and conditional independence given age
for (expo in c("GK", "HighLoad")) {
  tab3 <- as.data.frame(table(X = players[[expo]], Injured = players$Injured, Age = players$Age))
  homog <- glm(Freq ~ X * Age + Injured * Age + X * Injured, family = poisson, data = tab3)
  satur <- glm(Freq ~ X * Injured * Age,                     family = poisson, data = tab3)
  ci    <- glm(Freq ~ X * Age + Injured * Age,               family = poisson, data = tab3)
  cat("\n", expo, ": homogeneity p =",
      signif(anova(homog, satur, test = "Chisq")$"Pr(>Chi)"[2], 3),
      "; conditional independence p =", signif(gof(ci)["p"], 3), "\n")
}
# Neither is a true Simpson's paradox (a REVERSAL in every stratum, as in
# Whickham). Both are EFFECT MODIFICATION: the association changes with age
# (for goalkeepers and for high load: protective or null when young,
# harmful when older), so no single odds ratio - marginal or common - is a
# fair summary. Report the age-specific odds ratios. Note also that age is
# NOT strongly associated with load or position (chi^2 p > 0.4, week 8), which
# is why the marginal ORs here are averages rather than distortions.


# ============================================================================
# Figures
# ============================================================================

# ---- FIGURE 1: the four practical exercises -------------------------------------
save_png("w9p_practical_exercises.png", width = 1400, height = 1100)
par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3.5, 1))

matplot(1:3, t(adj_logmu), type = "b", pch = 19, lty = 1, lwd = 2,
        col = c("#1b9e77", "#d95f02", "#7570b3"), xaxt = "n", xlab = "Bacterial level",
        ylab = "Adjusted log-mean (log mu - intercept)",
        main = "A1 Cakes: non-parallel lines = interaction\n(Custard drops most at High)")
axis(1, at = 1:3, labels = levels(cakes$Bacteria))
legend("topright", bty = "n", lwd = 2, pch = 19, col = c("#1b9e77", "#d95f02", "#7570b3"),
       legend = rownames(adj_logmu))

hp <- house_pred[house_pred$Cont == "Low", ]
hmat <- matrix(hp$High, nrow = 3, dimnames = list(levels(housing$Infl), levels(housing$Type)))
barplot(hmat, beside = TRUE, col = c("#c6dbef", "#6baed6", "#08519c"), border = "white",
        ylim = c(0, 0.8), ylab = "Fitted P(High satisfaction)", xlab = "Type (contact Low)",
        main = "A2 Housing: additive multinomial model\nP(High) rises with influence in every type")
legend("topright", bty = "n", fill = c("#c6dbef", "#6baed6", "#08519c"),
       legend = paste("Influence", levels(housing$Infl)), cex = 0.85)

stud_xy <- rbind(alcohol = c(0.5, 0.45), cigarette = c(0.1, 0.1), marijuana = c(0.1, 0.8),
                 sex = c(0.9, 0.8), race = c(0.9, 0.1))
draw_graph(graph_edges(sel_protected$fit), stud_xy,
           c("#d95f02", "#7570b3", "#1b9e77", "#e7298a", "#666666"),
           "A3 Students: independence graph\n(cigarette indep. of sex, race | alcohol, marijuana)")

w_or <- rbind(Marginal = c(OR = unname(exp(coef(m_marg)["SmokeYes:OutcomeAlive"])), NA, NA),
              or_age[!is.na(or_age[, 1]), ])
w_or[1, 2:3] <- exp(confint.default(m_marg)["SmokeYes:OutcomeAlive", ])
yy <- rev(seq_len(nrow(w_or)))
plot(w_or[, 1], yy, log = "x", pch = 15, cex = 1.4, xlim = c(0.05, 20), yaxt = "n", ylab = "",
     col = c("black", rep("#b2182b", nrow(w_or) - 1)),
     xlab = "Odds ratio of being alive, smokers vs non-smokers (log scale)",
     main = "A4 Whickham: Simpson's paradox\nmarginal OR > 1, age-specific ORs mostly < 1")
segments(w_or[, 2], yy, w_or[, 3], yy, lwd = 2, col = c("black", rep("#b2182b", nrow(w_or) - 1)))
axis(2, at = yy, labels = rownames(w_or), las = 1, cex.axis = 0.85)
abline(v = 1, lty = 2)
abline(v = exp(coef(m_homog)["SmokeYes:OutcomeAlive"]), lty = 3, col = "#b2182b")
dev.off()

# ---- FIGURE 2: project data, cakes and housing techniques -----------------------------
save_png("w9p_project_cakes_housing.png", width = 1400, height = 600)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.5, 1))

n_load <- xtabs(Count ~ Load5 + Injured, data = cells_LI)
se_lo  <- sqrt(1 / n_load[, "Yes"] + 1 / n_load[, "No"])
fit_lo <- with(cells_LI, tapply(log(fitted(l5)), list(Load5, Injured), sum))
fit_lo <- fit_lo[, "Yes"] - fit_lo[, "No"]
plot(1:5, log_odds_injury, pch = 19, cex = 1.4, ylim = range(log_odds_injury + c(-2, 2) * max(se_lo)),
     xlab = "Training load", ylab = "Log-odds of injury",
     main = sprintf("B1 Injury x load: threshold at load 4\nsingle 'high load' term: deviance %.2f on %d df",
                    deviance(l5), df.residual(l5)))
arrows(1:5, log_odds_injury - 1.96 * se_lo, 1:5, log_odds_injury + 1.96 * se_lo,
       angle = 90, code = 3, length = 0.04)
lines(1:5, fit_lo, type = "s", lwd = 3, col = "#d95f02")
legend("bottomright", bty = "n", pch = c(19, NA), lty = c(0, 1), lwd = c(1, 3), col = c("black", "#d95f02"),
       legend = c("Observed (95% CI)", "Reduced model: loads 1-3 equal, 4-5 equal"), cex = 0.85)

obs_r <- prop.table(xtabs(Freq ~ interaction(Venue, Opp, sep = "\n") + Result, data = res_tab), 1)
fit_r <- as.matrix(res_pred[, c("L", "D", "W")])
bp <- barplot(t(fit_r), col = c("#b2182b", "#bdbdbd", "#2166ac"), border = "white",
              names.arg = paste(res_pred$Venue, res_pred$Opp, sep = "\n"), cex.names = 0.8,
              ylab = "Probability", main = "B2 Ashford results: multinomial fit (bars)\nvs observed cumulative proportions (dots)")
points(bp, obs_r[, "L"], pch = 19); points(bp, obs_r[, "L"] + obs_r[, "D"], pch = 1, lwd = 2)
legend("topright", bty = "n", fill = c("#2166ac", "#bdbdbd", "#b2182b"), legend = c("W", "D", "L"),
       cex = 0.85, inset = c(0, 0.02))
dev.off()

# ---- FIGURE 3: project data, graphical model and Simpson check ---------------------
save_png("w9p_project_graph_simpson.png", width = 1400, height = 650)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.5, 1))
xy5 <- rbind(Injured = c(0.5, 0.5), Load = c(0.1, 0.9), Age = c(0.1, 0.1),
             Prev = c(0.85, 0.5), Position = c(0.85, 0.05))
draw_graph(edges5, xy5, c("#d95f02", "#2166ac", "#b2182b", "#7570b3", "#1b9e77"),
           "B3 Players: five-way graphical model\nPosition indep. of Injured | Prev")

par(mar = c(4.5, 9, 3.5, 1))
fp <- rbind(simpson_GK, simpson_load)
lab <- c(paste("GK vs outfield:", rownames(simpson_GK)), paste("High load:", rownames(simpson_load)))
cl  <- rep(c("#1b9e77", "#b2182b"), each = nrow(simpson_GK))
yy  <- rev(seq_len(nrow(fp)))
plot(fp[, "OR"], yy, log = "x", pch = ifelse(grepl("Marginal", lab), 15, 19), cex = 1.4, col = cl,
     xlim = range(fp[, c("lwr", "upr")]), yaxt = "n", ylab = "",
     xlab = "Odds ratio of injury (log scale, 95% CI)",
     main = "B4 Marginal (squares) vs age-specific (dots)\neffect modification, not Simpson reversal")
segments(fp[, "lwr"], yy, fp[, "upr"], yy, lwd = 2, col = cl)
axis(2, at = yy, labels = lab, las = 1, cex.axis = 0.75)
abline(v = 1, lty = 2)
dev.off()


# ============================================================================
# Key results in one place (copy into the decisions log)
# ============================================================================
cat("\n================ WEEKS 8-9 PRACTICAL: KEY RESULTS ================\n")
cat("A1 cakes: m4 (High interactions only) vs saturated p =",
    signif(anova(m4, m3, test = "Chisq")$"Pr(>Chi)"[2], 3), "\n")
cat("A2 housing: stepAIC ->", deparse(formula(house_step)),
    "; log-linear equivalence:", isTRUE(all.equal(unname(p_loglin), unname(p_mult), tolerance = 1e-4)), "\n")
cat("A3 students: with sex:race kept, deviance", round(deviance(sel_protected$fit), 2), "on",
    df.residual(sel_protected$fit), "df; handout version", round(deviance(sel_free$fit), 2), "on",
    df.residual(sel_free$fit), "df\n")
cat("A4 Whickham: marginal OR(alive)", round(exp(coef(m_marg)["SmokeYes:OutcomeAlive"]), 2),
    "vs common conditional OR", round(exp(coef(m_homog)["SmokeYes:OutcomeAlive"]), 2), "\n")
cat("B1 injury x load: single high-load term deviance", round(deviance(l5), 2), "on",
    df.residual(l5), "df (p =", round(gof(l5)["p"], 3), "); OR",
    round(exp(coef(l5)["HighInj"]), 2), "\n")
cat("B2 results: stepAIC ->", deparse(formula(res_step)), "\n")
cat("B3 players graphical model:", deparse(formula(sel5$fit)), "\n")
cat("B4 OR by age band - GK:", round(simpson_GK[-1, "OR"], 2),
    "| high load:", round(simpson_load[-1, "OR"], 2), "\n")
cat("Figures saved in:", normalizePath(out_dir), "\n")
cat("==================================================================\n")

sessionInfo()
