# Shared setup for the weekly documents.
#
# Every code/weekN/master.tex starts with source("../common.R") and is run with
# code/weekN/ as R's working directory. "figures/" and "output/" then mean the
# same thing to R and to LaTeX, and the data sits two levels up.

library(tidyverse)

# Printed output is included verbatim in the PDF, and 72 characters is the
# widest line the page takes at the listing size.
options(width = 72, show.signif.stars = FALSE, useFancyQuotes = FALSE)

dir.create("figures", showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)

# ---- data ----

# Factor levels are fixed here, once, so every model in every week uses the
# same reference category. DEF is the largest position group and Away is the
# natural baseline for a home advantage.
players <- read_csv("../../league_players.csv", show_col_types = FALSE) |>
  mutate(
    team = factor(team),
    position = factor(position, levels = c("DEF", "MID", "FWD", "GK"))
  )

# Three columns are derived from the match data. Ashford meet each opponent
# twice, and the opponent's final rank identifies it, so opponent is a
# grouping factor. goal_diff and result summarise each match from Ashford's
# side.
matches <- read_csv("../../ashford_matches.csv", show_col_types = FALSE) |>
  mutate(
    home_away = factor(home_away, levels = c("Away", "Home")),
    opponent = factor(opponent_rank),
    goal_diff = goals_scored - goals_conceded,
    result = cut(
      goal_diff,
      breaks = c(-Inf, -1, 0, Inf),
      labels = c("Loss", "Draw", "Win"),
      ordered_result = TRUE
    )
  )

# ---- printed output ----

# Print x, and save what was printed to output/<name>.txt for the document.
out <- function(x, name) {
  lines <- capture.output(x)
  filled <- which(nzchar(lines))
  lines <- lines[min(filled):max(filled)]
  writeLines(lines, sprintf("output/%s.txt", name))
  cat(lines, sep = "\n")
}

# ---- figures ----

# One palette for every figure. The four categorical colours stay apart under
# the common colour-vision deficiencies; ordered levels use one hue from light
# to dark.
blue <- "#2a78d6"
orange <- "#eb6834"
pal_position <- c(DEF = "#2a78d6", MID = "#eb6834", FWD = "#1baf7a", GK = "#eda100")
pal_load <- c("#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#0d366b")
grey <- "#52514e"

theme_set(
  theme_minimal(base_size = 10) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#e1e0d9", linewidth = 0.3),
      axis.title = element_text(colour = grey),
      axis.text = element_text(colour = grey),
      strip.text = element_text(hjust = 0, face = "bold"),
      legend.position = "top",
      legend.justification = "left",
      legend.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(4, "pt")
    )
)
update_geom_defaults("point", list(colour = blue, size = 1.2))
update_geom_defaults("line", list(colour = blue, linewidth = 0.7))
update_geom_defaults("smooth", list(colour = orange, linewidth = 0.7))
update_geom_defaults("bar", list(fill = blue))
update_geom_defaults("col", list(fill = blue))
update_geom_defaults("boxplot", list(colour = grey, fill = "white"))

# Save a ggplot at the text width of the documents (6.2 inches).
save_fig <- function(plot, name, height = 3.2, width = 6.2) {
  ggsave(sprintf("figures/%s.pdf", name), plot, width = width, height = height)
}

# Open figures/<name>.pdf for base graphics with matching settings. Draw the
# panels, then close the file with dev.off().
base_fig <- function(name, mfrow = c(1, 1), height = 2.6, width = 6.2) {
  pdf(sprintf("figures/%s.pdf", name), width = width, height = height,
      pointsize = 10)
  par(mfrow = mfrow)
  par(
    mar = c(3.6, 3.8, 1.4, 0.6), mgp = c(2.4, 0.6, 0), tcl = -0.3,
    bty = "l", pch = 16, cex = 0.85, cex.main = 1, font.main = 1,
    col.axis = grey, col.lab = grey
  )
}
# Semi-transparent points, so overlapping observations show as darker areas.
pt <- adjustcolor(blue, alpha.f = 0.45)

# ---- residuals ----

# Randomised quantile residuals (Dunn and Smyth, 1996) for a binomial,
# Poisson or negative binomial fit. Week 5 explains the construction. The
# seed is fixed so that a figure is the same on every run.
qresid <- function(fit, seed = 1) {
  mu <- fitted(fit)
  family <- family(fit)$family
  if (family == "binomial") {
    size <- fit$prior.weights
    y <- round(fit$y * size)
    lower <- pbinom(y - 1, size, mu)
    upper <- pbinom(y, size, mu)
  } else if (family == "poisson") {
    lower <- ppois(fit$y - 1, mu)
    upper <- ppois(fit$y, mu)
  } else if (startsWith(family, "Negative Binomial")) {
    lower <- pnbinom(fit$y - 1, mu = mu, size = fit$theta)
    upper <- pnbinom(fit$y, mu = mu, size = fit$theta)
  } else {
    stop("qresid() handles binomial, Poisson and negative binomial fits")
  }
  set.seed(seed)
  qnorm(runif(length(mu), lower, upper))
}
