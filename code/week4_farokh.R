# MTH6134 Group Project
# Week 4 - Binomial Regression
# Question 1: Player injury risk
# Farokh
# 3 December 2026

# 1. Load and explore the data

players <- read.csv("league_players.csv")

dim(players)
str(players)
summary(players)
colSums(is.na(players))

table(players$injured)
prop.table(table(players$injured))

# Injury rates by previous injuries

aggregate(injured ~ prev_injuries,
          data = players, FUN = mean)

# Injury rates by training load

aggregate(injured ~ training_load,
          data = players, FUN = mean)

# 2. Prepare explanatory variables

players$age_c <- players$age - 25
players$load_c <- players$training_load - 3

players$load_factor <- factor(players$training_load)

# 3. Fit logistic regression models

# Intercept-only model

model_null <- glm(
  injured ~ 1,
  family = binomial,
  data = players
)

# Additive model

model_add <- glm(
  injured ~ age_c + load_c + prev_injuries,
  family = binomial,
  data = players
)

# Interaction model

model_int <- glm(
  injured ~ age_c * load_c + prev_injuries,
  family = binomial,
  data = players
)

# Additional model: categorical training load

model_cat <- glm(
  injured ~ age_c * load_factor + prev_injuries,
  family = binomial,
  data = players
)

# 4. Compare the models

AIC(model_null, model_add, model_int, model_cat)

anova(model_null, model_add, test = "Chisq")

anova(model_add, model_int, test = "Chisq")

anova(model_int, model_cat, test = "Chisq")

# 5. Examine model results

summary(model_int)

summary(model_cat)

# 6. Odds ratios and 95% confidence intervals

exp(coef(model_int))

exp(confint.default(model_int))

# 7. Exploratory plot

injury_rates <- aggregate(
  injured ~ prev_injuries,
  data = players,
  FUN = mean
)

barplot(
  injury_rates$injured * 100,
  names.arg = injury_rates$prev_injuries,
  xlab = "Number of previous injuries",
  ylab = "Injury rate (%)",
  main = "Injury rate by previous injuries",
  col = "steelblue",
  ylim = c(0, 60)
)

# 8. Save the exploratory graph

png("outputs/week4_injury_rates_farokh.png",
    width = 1000, height = 700, res = 120)

barplot(
  injury_rates$injured * 100,
  names.arg = injury_rates$prev_injuries,
  xlab = "Number of previous injuries",
  ylab = "Injury rate (%)",
  main = "Injury rate by previous injuries",
  col = "steelblue",
  ylim = c(0, 60)
)

dev.off()

# 9. Save model comparison results

capture.output(
  AIC(model_null, model_add, model_int, model_cat),
  anova(model_add, model_int, test = "Chisq"),
  anova(model_int, model_cat, test = "Chisq"),
  summary(model_int),
  exp(confint.default(model_int)),
  file = "outputs/week4_results_farokh.txt"
)

