#!/usr/bin/env Rscript
# Run the R code of one or more weekly documents.
#
#   Rscript code/run.R week4            one week
#   Rscript code/run.R week4 week5      several
#   Rscript code/run.R                  every week, in order
#
# The R code of a week lives in the minted blocks of its master.tex. This
# script copies those blocks, in document order, to weekN/build/analysis.R and
# runs that file with weekN/ as the working directory. Every figure and every
# piece of printed output in the PDF therefore comes from exactly the code
# printed beside it. Build the PDF afterwards with latexmk inside weekN/.
#
# Packages needed across all weeks: tidyverse, MASS, nnet, survival, lme4.

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
code_dir <- dirname(normalizePath(script))

weeks <- commandArgs(trailingOnly = TRUE)
if (length(weeks) == 0) {
  weeks <- list.files(code_dir, pattern = "^week[0-9]+$")
  weeks <- weeks[order(as.integer(sub("week", "", weeks)))]
}

# The R blocks of a master.tex as one script, each block headed by the line
# it starts on so that an error can be traced back to the document.
tangle <- function(tex_file) {
  tex <- readLines(tex_file)
  starts <- grep("^\\s*\\\\begin\\{minted\\}(\\[[^]]*\\])?\\{r\\}\\s*$", tex)
  ends <- grep("^\\s*\\\\end\\{minted\\}", tex)
  blocks <- lapply(starts, function(start) {
    end <- min(ends[ends > start])
    c(sprintf("# ---- master.tex line %d ----", start), tex[(start + 1):(end - 1)], "")
  })
  unlist(blocks)
}

for (week in weeks) {
  week_dir <- file.path(code_dir, week)
  dir.create(file.path(week_dir, "build"), showWarnings = FALSE)
  writeLines(tangle(file.path(week_dir, "master.tex")), file.path(week_dir, "build", "analysis.R"))

  message("== ", week, " ==")
  old <- setwd(week_dir)
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "build/analysis.R"))
  setwd(old)
  if (status != 0) stop(week, ": R exited with status ", status, call. = FALSE)
}
