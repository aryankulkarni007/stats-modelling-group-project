# TIANA: WEEK 10 - STATISTICAL MODELLING 2

# Load dataset
players <- read.csv("league_players.csv")

# Load required package
# Run install.packages("lme4") once if needed
library(lme4)

# Examine team structure
table(players$team)

# Count number of teams
length(unique(players$team))

# Fit ordinary logistic regression
model_glm <- glm(
  injured ~ training_load * age + prev_injuries,
  family = binomial(link = "logit"),
  data = players
)

# Fit hierarchical logistic regression
# Random intercept for each team
model_mixed <- glmer(
  injured ~ training_load * age +
    prev_injuries + (1 | team),
  family = binomial(link = "logit"),
  data = players
)

# View hierarchical model results
summary(model_mixed)

# Examine estimated team-level
# random intercepts
ranef(model_mixed)$team

# Compare model AIC values
AIC(model_glm, model_mixed)


install.packages("lme4")

# Examine team structure
table(players$team)

# Count number of teams
length(unique(players$team))

# Load the lme4 package
library(lme4)

# Fit ordinary logistic regression
model_glm <- glm(
  injured ~ training_load * age + prev_injuries,
  family = binomial(link = "logit"),
  data = players
)

# Fit mixed-effects logistic regression
# Allow baseline injury risk to vary by team
model_mixed <- glmer(
  injured ~ training_load * age +
    prev_injuries + (1 | team),
  family = binomial(link = "logit"),
  data = players
)

# Display mixed model results
summary(model_mixed)

# Display team random effects
ranef(model_mixed)$team

# Compare AIC values
AIC(model_glm, model_mixed)

