# ---- Jensen and Miller (2008): “Giffen Behavior and Subsistence Consumption”
# Load required libraries
library(fixest)     # For fixed effects regression
library(haven)      # For loading Stata .dta files
library(dplyr)      # For data manipulation

# Load data
url <- "https://github.com/scunning1975/mixtape/raw/master/Giffen.dta"
data <- read_dta(url)

# Filter data to Hunan province and the minimum person_id (mimicking Stata's "if province=="Hunan" & person_id==min_p")
data_hunan <- data %>%
  filter(province == "Hunan", person_id == min_p)

# Column 1: Full sample
model_full <- feols(pct_ch_hh_rice ~ pct_ch_sub_rice_arc + pct_ch_hh_pay + pct_ch_hh_nonwage + pct_ch_hh_people | county_time, 
                    data = data_hunan, cluster = ~hhid)

# Column 2: Calorie share <= 0.8
model_cal_share_leq_08 <- feols(pct_ch_hh_rice ~ pct_ch_sub_rice_arc + pct_ch_hh_pay + pct_ch_hh_nonwage + pct_ch_hh_people | county_time, 
                                data = filter(data_hunan, hh_staple_calorie_share_1 <= 0.8), cluster = ~hhid)

# Column 3: Calorie share > 0.8
model_cal_share_gt_08 <- feols(pct_ch_hh_rice ~ pct_ch_sub_rice_arc + pct_ch_hh_pay + pct_ch_hh_nonwage + pct_ch_hh_people | county_time, 
                               data = filter(data_hunan, hh_staple_calorie_share_1 > 0.8), cluster = ~hhid)

# Column 4: Calorie share between 0.6 and 0.8
model_cal_share_06_08 <- feols(pct_ch_hh_rice ~ pct_ch_sub_rice_arc + pct_ch_hh_pay + pct_ch_hh_nonwage + pct_ch_hh_people | county_time, 
                               data = filter(data_hunan, hh_staple_calorie_share_1 >= 0.6 & hh_staple_calorie_share_1 <= 0.8), 
                               cluster = ~hhid)

# Displaying results
etable(model_full, model_cal_share_leq_08, model_cal_share_gt_08, model_cal_share_06_08,
       dict = c(pct_ch_hh_rice = "Percent Change in Rice Consumption",
                pct_ch_sub_rice_arc = "Percent Change in Subsidy on Rice",
                pct_ch_hh_pay = "Percent Change in Household Pay",
                pct_ch_hh_nonwage = "Percent Change in Non-Wage Income",
                pct_ch_hh_people = "Percent Change in Household Size"),
       headers = c("Full Sample", "Calorie Share <= 0.8", "Calorie Share > 0.8", "Calorie Share 0.6-0.8"))

# ---- Step 6: Calculate the Exact \(p\)-Value
# Load necessary libraries
library(tidyverse)
library(haven)

# Load the dataset directly from GitHub
ri_data_url <- "https://github.com/scunning1975/mixtape/raw/master/ri.dta"
ri_data <- read_dta(url(ri_data_url))
ri_data <- ri_data %>% mutate(id = row_number()) # Add unique ID column if not already present

# Generate combinations of IDs (k = 4)
combinations <- as.data.frame(t(combn(ri_data$id, 4)))
colnames(combinations) <- paste0("treated", 1:4)
combinations <- combinations %>% mutate(permutation = row_number())

# Cross join ri_data with combinations
cross_joined <- expand.grid(
  id = ri_data$id,
  permutation = combinations$permutation
) %>%
  left_join(combinations, by = "permutation")

# Create the treatment indicator
cross_joined <- cross_joined %>%
  mutate(
    d = ifelse(
      id == treated1 | id == treated2 | id == treated3 | id == treated4,
      1,
      0
    )
  )

# Ensure the treatment indicator (d) is correctly created in the cross_joined data frame
if ("d" %in% colnames(ri_data)) {
  ri_data <- ri_data %>% rename(d_ri = d)
}

# Merge cross_joined with original data and calculate grouped means
grouped <- cross_joined %>%
  left_join(ri_data, by = "id") %>%
  group_by(permutation, d) %>%
  summarize(mean_y = mean(y, na.rm = TRUE), .groups = "drop")

# Calculate average treatment effect (ATE) for each permutation
ate_data <- grouped %>%
  pivot_wider(names_from = d, values_from = mean_y, names_prefix = "d_") %>%
  mutate(ate = d_1 - d_0) %>%
  arrange(ate) %>%
  mutate(rank = row_number())

# Calculate p-value for observed permutation (permutation == 1)
observed_rank <- ate_data %>%
  filter(permutation == 1) %>%
  pull(rank)

p_value <- observed_rank / nrow(ate_data)

# Print the observed rank and p-value
print(paste("Observed rank:", observed_rank))
print(paste("Observed p-value:", p_value))


# Ensure ATE data is sorted correctly
ate_data <- grouped %>%
  pivot_wider(names_from = d, values_from = mean_y, names_prefix = "d_") %>%
  mutate(ate = d_1 - d_0) %>%
  arrange(ate) %>% # Break ties by permutation ID
  mutate(rank = row_number())

# Validate observed permutation rank
observed_rank <- ate_data %>%
  filter(permutation == 1) %>%
  pull(rank)

# Compute p-value based on observed rank
p_value <- observed_rank / nrow(ate_data)

# Print results
print(paste("Observed rank:", observed_rank))
print(paste("Observed p-value:", p_value))

# ---- Revisiting Step 2 with Different Test Statistics
# Load necessary packages
library(ggplot2)

# Input the data
data <- data.frame(
  d = c(rep(0, 20), rep(1, 20)),
  y = c(0.22, -0.87, -2.39, -1.79, 0.37, -1.54, 1.28, -0.31, -0.74, 1.72,
        0.38, -0.17, -0.62, -1.10, 0.30, 0.15, 2.30, 0.19, -0.50, -0.09,
        -5.13, -2.19, -2.43, -3.83, 0.50, -3.25, 4.32, 1.63, 5.18, -0.43,
        7.11, 4.87, -3.10, -5.81, 3.76, 6.31, 2.58, 0.07, 5.76, 3.50)
)

# Calculate the eCDFs for each group
data <- data[order(data$d, data$y), ]
data <- data %>% 
  group_by(d) %>%
  mutate(eCDF = rank(y) / n())

# Plot the eCDFs
ggplot(data, aes(x = y, y = eCDF, color = factor(d))) +
  geom_step(size = 1) +
  scale_color_manual(values = c("blue", "red"), labels = c("Control", "Treatment")) +
  labs(title = "Kolmogorov-Smirnov Test: eCDF",
       x = "y", y = "eCDF", color = "") +
  theme_minimal()

# Conduct the Kolmogorov-Smirnov test
ks_test <- ks.test(data$y[data$d == 0], data$y[data$d == 1], exact = TRUE)
print(ks_test)

# ---- Revisiting Step 5: Approximate \(p\)-Values
library(tidyverse)
library(haven)

# Load the HIV dataset directly
hiv <- read_dta("https://raw.github.com/scunning1975/mixtape/master/thornton_hiv.dta")

# Function to calculate ATE with fixed 2,222 treated units
permuteHIV <- function(df, random = TRUE) {
  tb <- df
  
  if (random == TRUE) {
    # Randomly select exactly 2,222 respondents for treatment
    treatment_indices <- sample(nrow(tb), 2222)
    tb <- tb %>%
      mutate(any = if_else(row_number() %in% treatment_indices, 1, 0))
  }
  
  # Calculate mean outcome for treatment and control groups
  te1 <- tb %>%
    filter(any == 1) %>%
    pull(got) %>%
    mean(na.rm = TRUE)
  
  te0 <- tb %>%
    filter(any == 0) %>%
    pull(got) %>%
    mean(na.rm = TRUE)
  
  # Calculate ATE
  ate <- te1 - te0
  return(ate)
}

# Calculate observed ATE without randomization
observed_ate <- permuteHIV(hiv, random = FALSE)

# Set the number of permutations
iterations <- 1000

# Generate randomization distribution of ATEs
permutation <- tibble(
  iteration = 1:iterations,
  ate = c(observed_ate, map_dbl(2:iterations, ~permuteHIV(hiv, random = TRUE)))
)

# Calculate the p-value by comparing observed ATE with random ATEs
p_value <- mean(permutation$ate >= observed_ate)

# Display results
cat("Observed ATE:", observed_ate, "\n")
cat("P-value:", p_value, "\n")
