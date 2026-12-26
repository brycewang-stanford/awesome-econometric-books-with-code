# Chapter 5. The Completely Randomized Experiment
# https://brycewang-stanford.github.io/statspai-book/chapters/05-randomized-experiments.html
# Run from the book's folder.
setwd("data/ch05")

# --- The estimate and its interval ---
library(haven)

df <- read_dta("thornton.dta")
ru <- subset(df, district == "Rumphi")
t.test(ru$got[ru$any == 1], ru$got[ru$any == 0])

# --- The randomization test ---
gap <- function(arm, got) mean(got[arm == 1]) - mean(got[arm == 0])
set.seed(2026)
draws <- replicate(10000, gap(sample(ru$any), ru$got))
c(observed = gap(ru$any, ru$got), largest_draw = max(abs(draws)),
  as_large = sum(abs(draws) >= abs(gap(ru$any, ru$got))))

# village 142 has 12 people: list the assignments instead of drawing them
v <- subset(ru, villnum == 142)
all_arms <- combn(nrow(v), sum(v$any), function(i) gap(seq_len(nrow(v)) %in% i, v$got))
c(assignments = length(all_arms), p = mean(abs(all_arms) >= abs(gap(v$any, v$got)) - 1e-9))

# --- Putting the three districts together ---
library(estimatr)

difference_in_means(got ~ any, blocks = district, data = df)
