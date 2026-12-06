###############################################################################
# MTH6134 Statistical Modelling II - Group project
# Week 11 PC session + Week 11 PRACTICAL: Generalised linear mixed models
# (lectured in Week 10)
#
# Data Brief task (week 11): "Some of the data are grouped. Think about
# whether accounting for this structure changes your conclusions."
#
# PART A works through the Week 10 lecture examples and the Week 11 practical:
#        A0 Lecture: Rail (random intercept), radon (random slope, model
#           selection, conditional vs marginal fits), Orthodont (diagnostics)
#        A1 Camera traps  - Poisson GLMM, random intercept for Camera (Q1-Q11)
#        A2 Deer parasite - binomial GLMM, Farm nested in Region (Q1-Q5)
# PART B asks the Data Brief question of the project data:
#        B1 Q1 injury model with a random club effect (does it change?)
#        B2 Minutes played (week 2 linear model) as a linear mixed model
#        B3 prev_injuries: club effect vs observation-level random effect
#        B4 Q2 goals: random OPPONENT effect (each opponent played twice)
#
# Files needed: cameratrap.xlsx, DeerEcervi.xlsx, league_players.csv,
#               ashford_matches.csv.  radon.RData is optional (lecture only).
# Packages: lme4 and readxl (required); MEMSS optional (lecture data only).
#
# NOTE on the data: ashford_matches_individual.csv (shots_on_target,
# possession) is for the INDIVIDUAL report only, so the group scripts
# (01-10) deliberately use only league_players.csv and ashford_matches.csv.
###############################################################################


# ============================================================================
# 0. Setup
# ============================================================================
for (pk in c("lme4", "readxl")) {
  if (!requireNamespace(pk, quietly = TRUE))
    stop("Please install.packages('", pk, "') first")
}
library(lme4)
library(readxl)

out_dir <- "outputs"
if (!dir.exists(out_dir)) dir.create(out_dir)
graphics.off()
for (f in c("cameratrap.xlsx", "DeerEcervi.xlsx", "league_players.csv", "ashford_matches.csv")) {
  if (!file.exists(f)) stop("Cannot find ", f, " - check the working directory (getwd())")
}
# (For JPEG instead, swap png() for jpeg(..., quality = 95) and use .jpg names.)
save_png <- function(name, width = 1500, height = 560) {
  png(file.path(out_dir, name), width = width, height = height, res = 120)
}

# --- Helpers ----------------------------------------------------------------
# LRT for ONE variance component. H0: sigma_b^2 = 0 is on the BOUNDARY of the
# parameter space, so the usual chi^2_1 p-value is too big: the null
# distribution is a 50:50 mixture of chi^2_0 and chi^2_1, i.e. halve it.
# Both fits must be maximum likelihood (glmer always is; use REML = FALSE for
# lmer). logLik of glm/lm and (g)lmer use the same constants, so they compare.
lrt_var <- function(big, small) {
  stat <- max(0, as.numeric(2 * (logLik(big) - logLik(small))))
  c(LRT = stat, p_naive = pchisq(stat, 1, lower.tail = FALSE),
    p_boundary = 0.5 * pchisq(stat, 1, lower.tail = FALSE))
}
# Variance components in one line
vc <- function(fit) {
  v <- as.data.frame(VarCorr(fit))
  setNames(round(v$vcov, 4), paste(v$grp, v$var1, sep = ":"))
}
# Pearson dispersion of a GLMM (residual df = n - fixed effects - variances)
disp_glmm <- function(fit) {
  r <- residuals(fit, type = "pearson")
  sum(r^2) / (length(r) - length(fixef(fit)) - nrow(as.data.frame(VarCorr(fit))))
}
# Caterpillar data: BLUPs with conditional SDs (lecture: conditional modes)
blup_table <- function(fit, grp) {
  re <- as.data.frame(ranef(fit, condVar = TRUE))
  re <- re[re$grpvar == grp & re$term == "(Intercept)", ]
  re[order(re$condval), c("grp", "condval", "condsd")]
}
caterpillar <- function(tab, main, xlab = "BLUP (log scale)", cols = "black", lab = TRUE) {
  k <- nrow(tab)
  lo <- tab$condval - 1.96 * tab$condsd; hi <- tab$condval + 1.96 * tab$condsd
  plot(tab$condval, 1:k, xlim = range(lo, hi), pch = 19, col = cols, yaxt = "n",
       ylab = "", xlab = xlab, main = main)
  segments(lo, 1:k, hi, 1:k, col = cols)
  abline(v = 0, lty = 2, col = "grey40")
  if (lab) axis(2, at = 1:k, labels = tab$grp, las = 1, cex.axis = 0.6)
}


###############################################################################
# PART A - LECTURE EXAMPLES AND PRACTICAL
###############################################################################

# ============================================================================
# A0. Lecture examples (Week 10 notes)
# ============================================================================
# Clustered data: observations in the same group share b_i, so they are
# correlated. Corr(y_ij, y_ik) = sigma_b^2 / (sigma_b^2 + sigma^2) (the
# intraclass correlation, ICC). A random effect estimates ONE variance instead
# of one dummy per group, and describes the POPULATION of groups.

if (requireNamespace("MEMSS", quietly = TRUE)) {
  data(Rail, package = "MEMSS")

  # --- Rail: random intercept, y_ij = beta0 + b_i + e_ij -------------------
  fit.rail.lmer <- lmer(travel ~ 1 + (1 | Rail), data = Rail)    # REML
  summary(fit.rail.lmer)
  # Slides: sigma_b^2 = 615.31, sigma^2 = 16.17, beta0 = 66.50 (SE 10.17)
  v_rail <- as.data.frame(VarCorr(fit.rail.lmer))$vcov
  cat("Rail ICC =", round(v_rail[1] / sum(v_rail), 3), "\n")   # about 0.97
  ranef(fit.rail.lmer)       # BLUPs: A -12.39, B -34.53, ..., F 16.03

  # Pooling (notes p.11): BLUPs are the rail means SHRUNK towards beta0 by
  # sigma_b^2 / (sigma_b^2 + sigma^2 / n_i). Here the shrinkage is tiny
  # because sigma_b^2 >> sigma^2 / 3.
  rail_means <- tapply(Rail$travel, Rail$Rail, mean)
  shrink <- v_rail[1] / (v_rail[1] + v_rail[2] / 3)
  print(cbind(no_pooling = rail_means - mean(Rail$travel),
              BLUP = ranef(fit.rail.lmer)$Rail[names(rail_means), 1],
              shrink_factor = shrink))

  # --- Orthodont: random intercept AND slope, diagnostics -------------------
  data(Orthodont, package = "MEMSS")
  fit.orthod <- lmer(distance ~ Sex * I(age - 11) + (I(age - 11) | Subject),
                     data = Orthodont)
  summary(fit.orthod)   # slides: SexMale 2.32, slope 0.48, SexMale:slope 0.30
  PearsonRes <- residuals(fit.orthod, type = "pearson")
  op <- par(mfrow = c(1, 3))
  plot(fitted(fit.orthod), PearsonRes, col = as.integer(Orthodont$Sex),
       xlab = "Fitted values", ylab = "Pearson residuals",
       main = "Orthodont: residuals by sex")
  # More spread for boys (slide 23): within-group variance is not constant.
  qqnorm(PearsonRes, main = "QQ: Pearson residuals"); qqline(PearsonRes)
  qqnorm(ranef(fit.orthod)$Subject[, 1], main = "QQ: random intercepts")
  qqline(ranef(fit.orthod)$Subject[, 1])
  par(op)
} else {
  message("MEMSS not installed: skipping the Rail and Orthodont lecture examples")
}

# --- radon: random slopes and model selection --------------------------------
if (file.exists("radon.RData")) {
  e <- new.env(); load("radon.RData", envir = e)
  print(ls(e))
  # The lecture code fits lmer(y ~ x + ...) with y, x, county loose in the
  # workspace. Put them in a data frame so every fit says data = radon.
  radon <- data.frame(y = e$y, x = e$x, county = factor(e$county))

  fit.radon.lmer  <- lmer(y ~ x + (x | county), data = radon)   # 6 parameters
  fit.radon.lmer2 <- lmer(y ~ x + (1 | county), data = radon)   # 4 parameters
  # anova() refits both models with ML before comparing (refit = TRUE is the
  # default), so the LRT is a proper likelihood ratio.
  # Slides: LRT 2.54 on 2 df, p = 0.28 -> common slope is enough.
  print(anova(fit.radon.lmer, fit.radon.lmer2))

  # Conditional vs marginal fitted values. The lecture code uses re[county],
  # which indexes by the factor's integer codes; matching by NAME is safer.
  fitted_cond <- fitted(fit.radon.lmer2)
  re <- ranef(fit.radon.lmer2)$county
  fitted_marg <- fitted_cond - re[as.character(radon$county), "(Intercept)"]
  # Same thing directly: predictions with random effects switched off
  stopifnot(all.equal(unname(fitted_marg), unname(predict(fit.radon.lmer2, re.form = NA))))
  print(head(cbind(fitted_cond, fitted_marg)))
} else {
  message("radon.RData not found: skipping the radon lecture example")
}


# ============================================================================
# A1. Camera traps (practical section 1): Poisson GLMM
# ============================================================================
datacam <- read_excel("cameratrap.xlsx", sheet = 1)
datacam <- as.data.frame(datacam)
datacam$Camera  <- factor(datacam$Camera)
datacam$Habitat <- factor(datacam$Habitat)
head(datacam)
str(datacam)
table(datacam$Camera)        # 10-22 days per camera, 213 camera-days

# Worth knowing before modelling: Habitat is recorded per OBSERVATION, and
# cameras 7 and 16 appear in two habitats, so Habitat is not purely a
# camera-level variable.
with(datacam, table(Camera, Habitat))

# Q1. Random intercept only: log mu_ij = beta0 + b_i, b_i ~ N(0, sigma^2)
model1 <- glmer(Noseen ~ (1 | Camera), data = datacam, family = poisson())
summary(model1)   # sigma^2 = 0.7788 (SD 0.8825); beta0 = 0.8669 (SE 0.2271)

# Q2. Interpretation
b0 <- fixef(model1)[1]; sdC <- sqrt(as.data.frame(VarCorr(model1))$vcov[1])
cat("Typical camera (b_i = 0):", round(exp(b0), 2), "wallabies per day\n")  # 2.38
cat("One SD of camera effect multiplies the rate by", round(exp(sdC), 2), "\n")  # 2.42
# 95% of cameras have typical rates in exp(beta0 +/- 1.96 sigma):
cat("Middle 95% of camera rates:", round(exp(b0 + c(-1.96, 1.96) * sdC), 2), "\n")
# Extra: "typical camera" (median) is NOT the population mean. With a log
# link, E(Y) averaged over cameras = exp(beta0 + sigma^2 / 2):
cat("Population-average rate:", round(exp(b0 + sdC^2 / 2), 2), "\n")       # about 3.5

# Q3. No SEs for random effects: the b_i are random variables that are
# PREDICTED (BLUPs / conditional modes), not parameters. What is estimated is
# sigma^2. Its uncertainty can be shown with a profile-likelihood CI:
confint(model1, parm = "theta_", method = "profile")   # CI for sigma_Camera

# Q4-Q5. Habitat as a fixed effect
model2 <- glmer(Noseen ~ Habitat + (1 | Camera), data = datacam, family = poisson())
summary(model2)
# Slides: Habitat3 -1.0957 (p = 0.036) -> exp = 0.334, about 67% fewer;
#         Habitats 2 and 4 positive but not significant; sigma^2 = 0.8513.
round(exp(cbind(RR = fixef(model2), confint(model2, method = "Wald")[-1, ])), 3)

# Q6. AIC 1328.8 (model1) vs 1316.2 (model2). A formal test of the 3 habitat
# terms agrees: both models are ML (Laplace), same random part.
AIC(model1, model2)
anova(model1, model2)    # LRT about 18.6 on 3 df, p < 0.001

# Q7. log(mu_ij) = beta0 + beta2 I(H=2) + beta3 I(H=3) + beta4 I(H=4) + b_i,
#     b_i ~ N(0, sigma^2_Camera), Y_ij | b_i ~ Poisson(mu_ij)

# Q8. GLMM vs GLM without camera effect
model3 <- glm(Noseen ~ Habitat, data = datacam, family = poisson())
AIC(model3, model2)            # 1597.1 vs 1316.2
lrt_var(model2, model3)        # huge: the camera effect is essential
# Note how far the GLM's habitat effects move (Habitat2 even changes sign):
# ignoring clustering lets a few busy cameras drive the habitat estimates.
round(cbind(GLM = coef(model3), GLMM = fixef(model2)), 3)

# EXTRA (beyond the handout): is the camera effect enough? The practical says
# the GLMM "captures extra-Poisson variation", but only BETWEEN cameras.
# Day-to-day counts within a camera are still very overdispersed:
disp_glmm(model2)                                       # about 4.5, not 1
cam_mv <- aggregate(Noseen ~ Camera, datacam, function(v) c(mean = mean(v), var = var(v)))
cam_mv <- data.frame(Camera = cam_mv$Camera, cam_mv$Noseen)
cam_mv                                                  # var >> mean in most cameras
# Observation-level random effect (OLRE): one N(0, sigma_obs^2) per row gives
# a Poisson-lognormal model (like a negative binomial).
datacam$obs <- factor(seq_len(nrow(datacam)))
model4 <- glmer(Noseen ~ Habitat + (1 | Camera) + (1 | obs),
                data = datacam, family = poisson())
summary(model4)
AIC(model2, model4)         # about 1316 -> 925: a big improvement
round(cbind(model2 = fixef(model2), model4 = fixef(model4)), 3)
# The habitat contrasts change (Habitat 2 now below Habitat 1), so the
# Habitat conclusions in Q5 are sensitive to how the overdispersion is
# modelled. Worth stating as a caveat.

# Q9. sigma^2 near 0 -> cameras do not differ beyond Poisson noise and the
# plain GLM would do (exactly what happens with clubs in Part B1).

# Q10. BLUPs: positive = busier-than-average cameras (for their habitat)
blups_cam <- blup_table(model2, "Camera")
blups_cam
# Normality check of the random effects (lecture slide 24)
qqnorm(ranef(model2)$Camera[, 1], main = "Camera BLUPs"); qqline(ranef(model2)$Camera[, 1])

# Q11. Conditional (includes b_i, for cameras in the data) vs marginal
# (b_i = 0, for a NEW camera).
nd_cam <- data.frame(Habitat = factor(1:4, levels = levels(datacam$Habitat)))
cbind(nd_cam,
      marginal_typical = predict(model2, newdata = nd_cam, re.form = NA, type = "response"),
      population_mean  = exp(predict(model2, newdata = nd_cam, re.form = NA) +
                               as.data.frame(VarCorr(model2))$vcov[1] / 2))
head(cbind(datacam[, c("Camera", "Habitat", "Noseen")],
           conditional = fitted(model2),
           marginal = predict(model2, re.form = NA, type = "response")))


# ============================================================================
# A2. Parasite infection in deer (practical section 2): nested random effects
# ============================================================================
datadeer <- as.data.frame(read_excel("DeerEcervi.xlsx", sheet = 1))
datadeer$Gender <- factor(datadeer$Gender, levels = 1:2, labels = c("Female", "Male"))
datadeer$Region <- factor(datadeer$Region)
datadeer$Farm   <- factor(datadeer$Farm)
str(datadeer)
# 825 deer, 5 regions, 23 farms. Farm labels REPEAT across regions (Farm 1
# exists in several regions), which is why nesting matters:
with(datadeer, table(Region, Farm))
aggregate(Ecervi ~ Region, datadeer, function(v) round(c(n = length(v), prev = mean(v)), 3))

# Q1. (1 | Region/Farm) = (1 | Region) + (1 | Region:Farm)
ctrl <- glmerControl(optimizer = "bobyqa")   # Length is on a cm scale; this
                                             # optimiser is more reliable here
modeld1 <- glmer(Ecervi ~ Gender + Length + (1 | Region/Farm),
                 data = datadeer, family = binomial(), control = ctrl)
summary(modeld1)
# Slides: Farm:Region 0.2265, Region 1.3399; intercept -7.0599,
#         Male 0.3793 (p = 0.074), Length 0.0508 (SE 0.0058)

# Check the nesting: UniqueFarm codes each farm once, so (1|Region) +
# (1|UniqueFarm) is the same model. (1|Farm) alone would wrongly pool
# different farms that share a label.
modeld1b <- glmer(Ecervi ~ Gender + Length + (1 | Region) + (1 | UniqueFarm),
                  data = datadeer, family = binomial(), control = ctrl)
all.equal(fixef(modeld1), fixef(modeld1b), tolerance = 1e-4)

# Q2/Q4. Interpretation on the odds scale
round(exp(cbind(OR = fixef(modeld1), confint(modeld1, method = "Wald")[-(1:2), ])), 4)
# Length: OR 1.052 per cm (about 1.66 per 10 cm), clear effect.
# Male: OR 1.46, p = 0.074. The handout calls this "marginally significant
# at the 5% level"; strictly it is NOT significant at 5% (weak evidence only).
# Region variance (1.34) >> farm-within-region variance (0.23): most of the
# clustering is between regions.

# Q3. logit(pi_ijk) = beta0 + beta1 I(Male) + beta2 Length_ijk + b_i + b_ij,
#     b_i ~ N(0, s^2_Region), b_ij ~ N(0, s^2_Farm), independent.

# Q5. 200 cm male, b_i = b_ij = 0. The handout rounds the coefficients
# (eta = 3.52, pi = 0.971); unrounded: eta = 3.48, pi = 0.970.
nd_deer <- data.frame(Gender = factor("Male", levels = c("Female", "Male")), Length = 200)
eta200 <- unname(predict(modeld1, newdata = nd_deer, re.form = NA))
c(eta = eta200, pi = plogis(eta200))

# EXTRA: which levels of clustering are needed? (all ML fits, same fixed part)
modeld_glm <- glm(Ecervi ~ Gender + Length, data = datadeer, family = binomial())
modeld_f <- glmer(Ecervi ~ Gender + Length + (1 | Region:Farm), data = datadeer,
                  family = binomial(), control = ctrl)
modeld_r <- glmer(Ecervi ~ Gender + Length + (1 | Region), data = datadeer,
                  family = binomial(), control = ctrl)
AIC(modeld_glm, modeld_f, modeld_r, modeld1)   # 1013.4, 840.2, 822.3, 820.8
lrt_var(modeld1, modeld_f)   # region given farm: about 21.4, needed
lrt_var(modeld1, modeld_r)   # farm given region: about 3.5, boundary p about 0.03
# Caveat (lecture slide 13): only 5 regions, so sigma^2_Region is estimated
# from 5 values and is very uncertain.


###############################################################################
# PART B - PROJECT DATA: DOES THE GROUPING CHANGE OUR CONCLUSIONS?
###############################################################################
# Grouping in the project data:
#   * players are grouped in 24 CLUBS (20-28 players each)
#   * Ashford's 46 matches are grouped in 23 OPPONENTS (each played twice)

players <- read.csv("league_players.csv", header = TRUE)
matches <- read.csv("ashford_matches.csv", header = TRUE)
players$team     <- factor(players$team)
players$position <- factor(players$position, levels = c("GK", "DEF", "MID", "FWD"))
players$age_c    <- players$age - 25            # centred, as in weeks 4-5
players$load_c   <- players$training_load - 3
matches$home     <- as.integer(matches$home_away == "Home")
matches$opponent <- factor(matches$opponent_rank)
stopifnot(nrow(players) == 620, nrow(matches) == 46, nlevels(matches$opponent) == 23)


# ============================================================================
# B1. Q1 injury model with a random club effect
# ============================================================================
# Week 4 final model, now with (1 | team). Clubs are a sample from the
# population of clubs (a natural random effect); the week 4 add1() test of
# team as 23 fixed dummies was the "no pooling" alternative.
inj_glm  <- glm(injured ~ age_c * load_c + prev_injuries, family = binomial, data = players)
inj_glmm <- glmer(injured ~ age_c * load_c + prev_injuries + (1 | team),
                  family = binomial, data = players)
summary(inj_glmm)
isSingular(inj_glmm)   # TRUE: sigma^2_team is estimated as exactly 0
# (R prints "boundary (singular) fit" here and for several fits below. That is
# not an error: it is the answer - the variance is estimated at zero.)
vc(inj_glmm)
lrt_var(inj_glmm, inj_glm)          # LRT 0, p = 0.5
# Fixed effects identical to the GLM -> the Q1 conclusions do NOT change.
round(cbind(GLM = coef(inj_glm), GLMM = fixef(inj_glmm),
            SE_GLM = sqrt(diag(vcov(inj_glm))), SE_GLMM = sqrt(diag(vcov(inj_glmm)))), 4)

# Does the age x load effect differ by club? Random slope for load by team
# (uncorrelated, so it can be tested on its own):
inj_slope <- glmer(injured ~ age_c * load_c + prev_injuries + (0 + load_c | team),
                   family = binomial, data = players)
vc(inj_slope); lrt_var(inj_slope, inj_glm)     # variance 0 again

# Before any covariates, is there a club effect at all?
inj_null_glm  <- glm(injured ~ 1, family = binomial, data = players)
inj_null_glmm <- glmer(injured ~ 1 + (1 | team), family = binomial, data = players)
vc(inj_null_glmm)                       # sigma_team about 0.15 (variance 0.024)
lrt_var(inj_null_glmm, inj_null_glm)    # LRT about 0.10, boundary p about 0.38
# Latent-scale ICC = s^2 / (s^2 + pi^2/3): about 0.007, i.e. negligible.
s2_team <- as.data.frame(VarCorr(inj_null_glmm))$vcov[1]
cat("Latent ICC (null model):", round(s2_team / (s2_team + pi^2 / 3), 4), "\n")
# This matches the week 6 funnel plot (phi about 0.91): clubs do not differ
# in injury risk more than chance, and what little they do is explained by
# the age / load / injury-history mix of their squads.

# Partial pooling of club injury rates (notes p.11): no pooling = raw club
# rates; complete pooling = league rate; GLMM = shrunk in between.
club <- aggregate(injured ~ team, players, function(v) c(n = length(v), rate = mean(v)))
club <- data.frame(team = club$team, club$injured)
club$blup  <- ranef(inj_null_glmm)$team[as.character(club$team), 1]
club$shrunk <- plogis(fixef(inj_null_glmm)[1] + club$blup)
club[order(-club$rate), ][1:5, ]       # Grantwick 44% raw -> about 21% shrunk
club[club$team == "Ashford United", ]  # Ashford 16% raw -> about 18%
blups_club <- blup_table(inj_null_glmm, "team")
blups_club   # every 95% interval contains 0


# ============================================================================
# B2. Minutes played (week 2 linear model) as a linear mixed model
# ============================================================================
min_lm   <- lm(minutes_played ~ position + training_load, data = players)
min_lmer <- lmer(minutes_played ~ position + training_load + (1 | team), data = players)  # REML
summary(min_lmer)
v_min <- as.data.frame(VarCorr(min_lmer))$vcov
cat("ICC minutes (club):", round(v_min[1] / sum(v_min), 3), "\n")     # about 0.02
# Test the variance with ML fits (REML criteria are not comparable with lm):
min_lmer_ml <- update(min_lmer, REML = FALSE)
lrt_var(min_lmer_ml, min_lm)      # LRT about 1.8, boundary p about 0.09
round(cbind(LM = coef(min_lm), LMM = fixef(min_lmer)), 1)   # essentially the same

# Diagnostics as in the Orthodont example (lecture slides 22-24)
min_pres <- residuals(min_lmer, type = "pearson")
plot(fitted(min_lmer), min_pres, xlab = "Fitted", ylab = "Pearson residual",
     main = "Minutes LMM: residuals vs fitted")
qqnorm(min_pres); qqline(min_pres)
qqnorm(ranef(min_lmer)$team[, 1], main = "Club BLUPs (minutes)"); qqline(ranef(min_lmer)$team[, 1])
# Residuals are close to normal, with a slightly short upper tail (minutes
# are capped at 3960 = 44 full games), as in the week 2 linear model.


# ============================================================================
# B3. prev_injuries: club variation or player-level overdispersion?
# ============================================================================
# Week 6: prev_injuries is overdispersed (phi about 1.3). Is that because
# clubs differ, or because players differ?
pi_glm  <- glm(prev_injuries ~ age + position + training_load + bmi, family = poisson, data = players)
pi_team <- glmer(prev_injuries ~ age + position + training_load + bmi + (1 | team),
                 family = poisson, data = players)
players$obs <- factor(seq_len(nrow(players)))
pi_olre <- glmer(prev_injuries ~ age + position + training_load + bmi + (1 | obs),
                 family = poisson, data = players)
vc(pi_team); lrt_var(pi_team, pi_glm)    # club variance 0
vc(pi_olre); lrt_var(pi_olre, pi_glm)    # player SD about 0.61, LRT about 26.5
# The extra variation is between PLAYERS, not clubs: the same conclusion as
# the negative binomial in week 6, reached a different way.


# ============================================================================
# B4. Q2 goals: random OPPONENT effect
# ============================================================================
# Each of the 23 opponents was played once at home and once away, so the two
# matches against the same opponent may be correlated (a strong opponent
# keeps Ashford's goals down in BOTH games).
gs_glm1  <- glm(goals_scored ~ home, family = poisson, data = matches)
gs_glmm1 <- glmer(goals_scored ~ home + (1 | opponent), family = poisson, data = matches)
gs_glm2  <- glm(goals_scored ~ home + opponent_rank, family = poisson, data = matches)
gs_glmm2 <- glmer(goals_scored ~ home + opponent_rank + (1 | opponent),
                  family = poisson, data = matches)
vc(gs_glmm1); lrt_var(gs_glmm1, gs_glm1)   # SD about 0.49, LRT about 4.7, p about 0.015
vc(gs_glmm2); lrt_var(gs_glmm2, gs_glm2)   # SD about 0.34, LRT about 1.2, p about 0.14
# Once opponent_rank is in the model, the leftover opponent variation is not
# significant: rank captures most of what makes opponents differ.

# Home effect is IDENTICAL in every model (RR = 2.00): the design is
# balanced (every opponent once home, once away), so the home contrast is
# estimated within opponents, like the week 9 conditional binomial 40/20.
round(exp(c(GLM = coef(gs_glm2)["home"], GLMM = fixef(gs_glmm2)["home"])), 3)
round(exp(confint(gs_glmm2, parm = "home", method = "Wald")), 2)
# Rank effect: SE slightly larger in the GLMM (honest about opponent-level
# variation), estimate barely changes.
round(cbind(GLM = coef(gs_glm2), GLMM = fixef(gs_glmm2),
            SE_GLM = sqrt(diag(vcov(gs_glm2))), SE_GLMM = sqrt(diag(vcov(gs_glmm2)))), 4)

# Sensitivity: without the 8-0 win (rank 24, home) the opponent variance is 0.
gs_glmm2_no8 <- update(gs_glmm2, data = subset(matches, goals_scored < 8))
vc(gs_glmm2_no8)
# Goals conceded: opponent variance 0 (already underdispersed in week 6).
gc_glmm <- glmer(goals_conceded ~ home + opponent_rank + (1 | opponent),
                 family = poisson, data = matches)
vc(gc_glmm)

opp_blup1 <- ranef(gs_glmm1)$opponent[levels(matches$opponent), 1]
opp_blup2 <- ranef(gs_glmm2)$opponent[levels(matches$opponent), 1]
opp_rank  <- as.integer(levels(matches$opponent))


###############################################################################
# FIGURES
###############################################################################

# --- Figure 1: practical (camera traps and deer) -----------------------------
hab_cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a")
save_png("w11p_camera_deer.png")
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
# (a) camera BLUPs with 95% prediction intervals, coloured by main habitat
main_hab <- tapply(as.integer(datacam$Habitat), datacam$Camera,
                   function(h) as.integer(names(which.max(table(h)))))
caterpillar(blups_cam, "Camera BLUPs (model 2)",
            cols = hab_cols[main_hab[as.character(blups_cam$grp)]], lab = FALSE)
axis(2, at = seq_len(nrow(blups_cam)), labels = paste("Cam", blups_cam$grp), las = 1, cex.axis = 0.7)
legend("bottomright", paste("Habitat", 1:4), col = hab_cols, pch = 19, cex = 0.8, bty = "n")
# (b) within-camera mean vs variance: Poisson would sit on the line
plot(cam_mv$mean, cam_mv$var, log = "xy", pch = 19, col = hab_cols[main_hab[as.character(cam_mv$Camera)]],
     xlab = "Mean count per day (camera)", ylab = "Variance (camera)",
     main = sprintf("Overdispersion within cameras\n(GLMM Pearson dispersion %.1f)", disp_glmm(model2)))
abline(0, 1, lty = 2)
legend("topleft", c("Poisson: var = mean"), lty = 2, bty = "n", cex = 0.8)
# (c) deer: marginal curves (b = 0) by sex, plus region-specific curves
Lg <- seq(min(datadeer$Length), max(datadeer$Length), length.out = 200)
fe <- fixef(modeld1)
plot(NA, xlim = range(Lg), ylim = c(0, 1), xlab = "Body length (cm)",
     ylab = "P(infected)", main = "Deer: E. cervi infection")
re_reg <- ranef(modeld1)$Region[, 1]
for (r in re_reg) lines(Lg, plogis(fe[1] + fe[3] * Lg + r), col = "grey75")
lines(Lg, plogis(fe[1] + fe[3] * Lg), lwd = 2, col = "#1f78b4")
lines(Lg, plogis(fe[1] + fe[2] + fe[3] * Lg), lwd = 2, col = "#e31a1c")
points(200, plogis(eta200), pch = 19)
legend("topleft", c("Female (marginal, b = 0)", "Male (marginal, b = 0)", "Female, each region"),
       col = c("#1f78b4", "#e31a1c", "grey75"), lwd = c(2, 2, 1), bty = "n", cex = 0.8)
dev.off()

# --- Figure 2: clubs - partial pooling and GLM vs GLMM -----------------------
save_png("w11_club_pooling.png")
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
# (a) shrinkage: raw club rate -> GLMM estimate
ord <- order(club$rate)
plot(rep(0, 24), club$rate[ord], xlim = c(-0.2, 1.2), ylim = range(club$rate, club$shrunk),
     xaxt = "n", pch = 19, xlab = "", ylab = "Injury rate", main = "Club injury rates: partial pooling")
points(rep(1, 24), club$shrunk[ord], pch = 19, col = "#d95f02")
segments(0, club$rate[ord], 1, club$shrunk[ord], col = "grey60")
abline(h = mean(players$injured), lty = 2)
axis(1, at = c(0, 1), labels = c("No pooling\n(raw rate)", "GLMM\n(partial pooling)"), padj = 0.5)
ash <- club$team == "Ashford United"
points(c(0, 1), c(club$rate[ash], club$shrunk[ash]), pch = 1, cex = 2, col = "#1f78b4", lwd = 2)
text(0.5, max(club$rate) - 0.01, "Grantwick 44% -> 21%", cex = 0.8)
legend("bottomright", c("League rate (complete pooling)", "Ashford United"), lty = c(2, NA),
       pch = c(NA, 1), col = c("black", "#1f78b4"), bty = "n", cex = 0.8)
# (b) caterpillar of club BLUPs (null model)
caterpillar(blups_club, sprintf("Club effects (null GLMM)\nsigma = %.2f, LRT p = %.2f",
            sqrt(s2_team), lrt_var(inj_null_glmm, inj_null_glm)["p_boundary"]),
            cols = ifelse(blups_club$grp == "Ashford United", "#1f78b4", "black"))
# (c) Q1 odds ratios: GLM vs GLMM (identical because sigma^2 = 0)
terms_q1 <- c("age_c", "load_c", "prev_injuries", "age_c:load_c")
labs_q1  <- c("Age (per yr)", "Load (per pt)", "Prev injury", "Age x Load")
ci_glm  <- exp(cbind(coef(inj_glm), confint.default(inj_glm))[terms_q1, ])
ci_glmm <- exp(cbind(fixef(inj_glmm)[terms_q1], confint(inj_glmm, method = "Wald")[terms_q1, ]))
yy <- 4:1
plot(ci_glm[, 1], yy + 0.12, xlim = range(ci_glm, ci_glmm), ylim = c(0.5, 4.5), log = "x",
     pch = 19, yaxt = "n", ylab = "", xlab = "Odds ratio (95% CI)",
     main = "Q1 model: GLM vs GLMM (team)")
segments(ci_glm[, 2], yy + 0.12, ci_glm[, 3], yy + 0.12)
points(ci_glmm[, 1], yy - 0.12, pch = 17, col = "#d95f02")
segments(ci_glmm[, 2], yy - 0.12, ci_glmm[, 3], yy - 0.12, col = "#d95f02")
abline(v = 1, lty = 2)
axis(2, at = yy, labels = labs_q1, las = 1, cex.axis = 0.8)
legend("bottomright", c("GLM", "GLMM (1 | team)"), pch = c(19, 17), col = c("black", "#d95f02"),
       bty = "n", cex = 0.8)
dev.off()

# --- Figure 3: matches - opponent effect, and LMM diagnostics ----------------
save_png("w11_opponents_diagnostics.png")
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
# (a) goals by opponent rank, home and away joined per opponent
hm <- matches[matches$home == 1, ]; aw <- matches[matches$home == 0, ]
hm <- hm[order(hm$opponent_rank), ]; aw <- aw[order(aw$opponent_rank), ]
plot(hm$opponent_rank, hm$goals_scored, pch = 19, col = "#d95f02", ylim = c(0, 8),
     xlab = "Opponent final rank", ylab = "Goals scored", main = "Ashford goals: same opponent twice")
points(aw$opponent_rank, aw$goals_scored, pch = 17, col = "#1f78b4")
segments(hm$opponent_rank, hm$goals_scored, aw$opponent_rank, aw$goals_scored, col = "grey70")
rg <- 1:24
lines(rg, exp(fixef(gs_glmm2)[1] + fixef(gs_glmm2)[2] + fixef(gs_glmm2)[3] * rg), col = "#d95f02", lwd = 2)
lines(rg, exp(fixef(gs_glmm2)[1] + fixef(gs_glmm2)[3] * rg), col = "#1f78b4", lwd = 2)
legend("topleft", c("Home", "Away", "GLMM marginal fit"), pch = c(19, 17, NA), lty = c(NA, NA, 1),
       col = c("#d95f02", "#1f78b4", "grey30"), bty = "n", cex = 0.8)
# (b) opponent BLUPs with and without rank in the model
plot(opp_rank, opp_blup1, pch = 19, ylim = range(opp_blup1, opp_blup2),
     xlab = "Opponent final rank", ylab = "Opponent BLUP (log scale)",
     main = "Opponent effects: rank absorbs them")
points(opp_rank, opp_blup2, pch = 17, col = "#d95f02")
abline(h = 0, lty = 2)
text(24, opp_blup1[opp_rank == 24], "8-0", pos = 2, cex = 0.8)
legend("topleft", c(sprintf("home only (SD %.2f)", sqrt(vc(gs_glmm1))),
                    sprintf("home + rank (SD %.2f)", sqrt(vc(gs_glmm2)))),
       pch = c(19, 17), col = c("black", "#d95f02"), bty = "n", cex = 0.8)
# (c) LMM diagnostics: QQ plot of Pearson residuals (minutes model)
qqnorm(min_pres / sd(min_pres), main = sprintf("Minutes LMM: QQ of residuals\n(club ICC = %.3f)", v_min[1] / sum(v_min)),
       pch = 19, cex = 0.5, col = "grey40")
qqline(min_pres / sd(min_pres), col = "#d95f02", lwd = 2)
dev.off()


###############################################################################
# Key results in one place
###############################################################################
cat("\n================ KEY RESULTS (week 11: mixed models) ================\n")
cat("PRACTICAL\n")
cat("  Camera: sigma^2 =", vc(model1), "(model1);", vc(model2), "(model2); AIC GLM / GLMM / +OLRE =",
    round(AIC(model3), 1), "/", round(AIC(model2), 1), "/", round(AIC(model4), 1), "\n")
cat("  Camera GLMM still overdispersed within cameras: Pearson dispersion", round(disp_glmm(model2), 2), "\n")
cat("  Deer: Region var", vc(modeld1)[2], "Farm var", vc(modeld1)[1],
    "; OR length", round(exp(fixef(modeld1)["Length"]), 3),
    "; P(infected | male, 200 cm) =", round(plogis(eta200), 3), "\n")
cat("PROJECT: does the grouping change the conclusions?\n")
cat("  Q1 injury: club variance", vc(inj_glmm), "(singular) -> GLMM = GLM, conclusions unchanged\n")
cat("  Club effect before covariates: SD", round(sqrt(s2_team), 3), ", boundary p",
    round(lrt_var(inj_null_glmm, inj_null_glm)["p_boundary"], 2), "\n")
cat("  Minutes: club ICC", round(v_min[1] / sum(v_min), 3), ", boundary p",
    round(lrt_var(min_lmer_ml, min_lm)["p_boundary"], 2), "\n")
cat("  prev_injuries: club variance", vc(pi_team), "; player-level (OLRE) SD", round(sqrt(vc(pi_olre)), 2), "\n")
cat("  Q2 goals: opponent SD", round(sqrt(vc(gs_glmm2)), 2), "after rank, boundary p",
    round(lrt_var(gs_glmm2, gs_glm2)["p_boundary"], 2),
    "; home RR", round(exp(fixef(gs_glmm2)["home"]), 2), "(unchanged)\n")
cat("Figures saved in", normalizePath(out_dir), "\n")

sessionInfo()
