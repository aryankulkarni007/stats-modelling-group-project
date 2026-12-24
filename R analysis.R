#week 2
players <- read.csv('league_players.csv')
matches <- read.csv('ashford_matches.csv')

head(players)
str(players)
summary(players)
summary(matches)

players$position <- factor(players$position)
players$team <- factor(players$team)
matches$home_away <- factor(matches$home_away)

hist(players$age, main='Age of players', xlab='Age (years)')
boxplot(minutes_played ~ position, data = players, ylab = 'Minutes played')
barplot(table(players$position), main = 'Players by position')
plot(players$age, players$minutes_played, xlab = 'Age', ylab = 'Minutes')
pairs(players[, c('age', 'minutes_played', 'bmi', 'prev_injuries')])
cor(players[, c('age', 'minutes_played', 'bmi', 'prev_injuries')])

png('age_hist.png', width = 600, height = 450)
hist(players$age, main = 'Age of players', xlab = 'Age (years)')
dev.off()

fit_lm <- lm(minutes_played ~ position + age + bmi, data = players)
summary(fit_lm)

par(mfrow = c(2, 2))   # 2x2 grid of plots
plot(fit_lm)
par(mfrow = c(1, 1))   # back to one plot


#week 4
fit_bin <- glm(injured ~ prev_injuries + training_load + position + age,
               family = binomial, data = players)
summary(fit_bin)

#interpreting
exp(coef(fit_bin))
exp(confint(fit_bin))   # 95% confidence intervals for the odds ratios

#predicted probabilities
new_player <- data.frame(prev_injuries = 2, training_load = 4,
                         position = 'MID', age = 25)
predict(fit_bin, newdata = new_player, type = 'response')


fit_bin2 <- glm(injured ~ prev_injuries + factor(training_load) + position + age,
                family = binomial, data = players)
AIC(fit_bin, fit_bin2)   


#week 5
par(mfrow = c(2, 2))
plot(fit_bin)
par(mfrow = c(1, 1))

library(arm)
binnedplot(fitted(fit_bin), residuals(fit_bin, type = 'response'))

cd <- cooks.distance(fit_bin)
plot(cd, type = 'h', ylab = 'Cook distance')
abline(h = 4 / nrow(players), lty = 2)
which(cd > 4 / nrow(players))     

fit_small <- update(fit_bin, . ~ . - age) 
anova(fit_small, fit_bin, test = 'Chisq')   

#week 6
fit_pois <- glm(goals_scored ~ home_away + opponent_rank,
                family = poisson, data = matches)
summary(fit_pois)
exp(coef(fit_pois))
exp(confint(fit_pois))

deviance(fit_pois) / df.residual(fit_pois)


fit_pois2 <- glm(prev_injuries ~ age + position + bmi,
                 family = poisson, data = players)
summary(fit_pois2)

#week 8
tab <- table(position = players$position, injured = players$injured)
tab
prop.table(tab, 1)     # row proportions: injury rate within each position

chisq.test(tab)
chisq.test(tab)$expected

mosaicplot(tab, shade = TRUE, main = 'Position and injury')

players$age_group <- cut(players$age, breaks = c(16, 21, 25, 30, 40))
players$high_load <- factor(ifelse(players$training_load >= 4, 'High', 'Low'))
table(players$age_group, players$injured)
table(players$high_load, players$injured)

#week 9
tab3 <- table(position = players$position, injured = players$injured,
              load_level = players$high_load)
tab3

mantelhaen.test(table(players$high_load, players$injured, players$position))


df_tab <- as.data.frame(tab3)    # columns: position, injured, load_level, Freq

mod_ind  <- glm(Freq ~ position + injured + load_level,
                family = poisson, data = df_tab)       # all independent
mod_two  <- glm(Freq ~ (position + injured + load_level)^2,
                family = poisson, data = df_tab)       # all pairwise associations
anova(mod_ind, mod_two, test = 'Chisq')
AIC(mod_ind, mod_two)


#week 10
library(MASS)
fit_quasi <- glm(goals_scored ~ home_away + opponent_rank,
                 family = quasipoisson, data = matches)
fit_nb    <- glm.nb(goals_scored ~ home_away + opponent_rank, data = matches)
summary(fit_quasi)
summary(fit_nb)
AIC(fit_pois, fit_nb)


matches_no8 <- subset(matches, goals_scored < 8)
fit_pois_no8 <- glm(goals_scored ~ home_away + opponent_rank,
                    family = poisson, data = matches_no8)
summary(fit_pois_no8)
deviance(fit_pois_no8) / df.residual(fit_pois_no8)


players$load_ord <- factor(players$training_load, ordered = TRUE)
fit_ord <- polr(load_ord ~ position + age + prev_injuries, data = players, Hess = TRUE)
summary(fit_ord)


#week 11
library(lme4)
fit_glmm <- glmer(injured ~ prev_injuries + training_load + position + age + (1 | team),
                  family = binomial, data = players)
summary(fit_glmm)


exp(fixef(fit_glmm))       # odds ratios
VarCorr(fit_glmm)          # team-to-team variance
ranef(fit_glmm)            # each club's deviation from the average
library(lattice)
dotplot(ranef(fit_glmm, condVar = TRUE))   # clubs with intervals

fit_glm_same <- glm(injured ~ prev_injuries + training_load + position + age,
                    family = binomial, data = players)
AIC(fit_glm_same, fit_glmm)
cbind(glm = coef(fit_glm_same), glmm = fixef(fit_glmm))
