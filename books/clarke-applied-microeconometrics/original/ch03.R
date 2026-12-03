# ---- Code Call-out 3.1 - Propensity Score Matching and Job Training Programs
library(haven)
library(dplyr)

# ---- Code Call-out 3.1 - Propensity Score Matching and Job Training Programs
library(ggplot2)

# Cargar los datos
df <- read_dta("data/Dehejia_Wahba_2002.dta")

# Crear las variables necesarias
df <- df %>%
  mutate(
    age2 = age^2,
    age3 = age^3,
    education2 = education^2,
    educationXre74 = education * re74,
    unemp74 = ifelse(re74 == 0, 0, 1),
    unemp75 = ifelse(re75 == 0, 0, 1)
  )

# Subconjuntos de datos observacionales y experimentales
obs <- df %>% filter(data_id == 'CPS1' | treat == 1)
exp <- df %>% filter(data_id == 'Dehejia-Wahba Sample')

# ---- Code Call-out 3.1 - Propensity Score Matching and Job Training Programs
xvars <- c('age', 'age2', 'age3', 'education', 'education2', 'married',
           'nodegree', 'black', 'hispanic', 're74', 're75', 'unemp74',
           'unemp75', 'educationXre74')

logit_model <- glm(treat ~ . -1, data = obs[, c('treat', xvars)], family = binomial)
summary(logit_model)

# ---- Code Call-out 3.1 - Propensity Score Matching and Job Training Programs
obs$pscore <- predict(logit_model, type = "response")
summary(obs$pscore)

# ---- Code Call-out 3.1 - Propensity Score Matching and Job Training Programs
# Examine propensity score by treatment
ggplot(obs, aes(x = pscore, fill = as.factor(treat))) +
  geom_density(alpha = 0.5) +
  labs(title = "Propensity Score Distribution by Treatment Status",
       x = "Propensity Score", y = "Density") +
  theme_minimal()

# ---- Code Call-out 3.1 - Propensity Score Matching and Job Training Programs
ggplot(obs %>% filter(pscore > 0.1), aes(x = pscore, fill = as.factor(treat))) +
  geom_density(alpha = 0.5) + 
  labs(title = "Propensity Score Distribution by Treatment Status",
       x = "Propensity Score", y = "Density") +
  theme_minimal()

# ---- Nearest Neighbour Matching without Replacement
nearest_neighbour <- function(df, treat_col, pscore_col) {
  treated <- df[df[[treat_col]] == 1, ]
  control <- df[df[[treat_col]] == 0, ]

  matched_pairs <- list()

  for (i in 1:nrow(treated)) {
    treat_row <- treated[i, ]
    control <- control %>% mutate(distance = abs(!!sym(pscore_col) - treat_row[[pscore_col]]))
    closest_control_idx <- which.min(control$distance)
    closest_control_row <- control[closest_control_idx, ]

    matched_pairs[[i]] <- list(treat_row, closest_control_row)

    control <- control[-closest_control_idx, ]
  }

  matched_treated <- do.call(rbind, lapply(matched_pairs, function(x) x[[1]]))
  matched_control <- do.call(rbind, lapply(matched_pairs, function(x) x[[2]]))

  # Asegurarse de que ambos dataframes tengan las mismas columnas
  common_cols <- intersect(names(matched_treated), names(matched_control))
  matched_treated <- matched_treated[, common_cols, drop = FALSE]
  matched_control <- matched_control[, common_cols, drop = FALSE]

  matched_units_df <- rbind(matched_treated, matched_control)
  return(matched_units_df)
}

matched_df <- nearest_neighbour(obs %>% arrange(desc(treat), pscore), 'treat', 'pscore')
Ytreat <- mean(matched_df %>% filter(treat == 1) %>% pull(re78))
Ycontrol <- mean(matched_df %>% filter(treat == 0) %>% pull(re78))
cat(sprintf("Control mean %.2f. Treatment mean %.2f, ATT %.2f.\n", Ycontrol, Ytreat, Ytreat - Ycontrol))

# ---- Nearest Neighbour Matching without Replacement
# Resumir datos para diferentes métodos de matching
sumvars <- c('age', 'education', 'married', 'nodegree', 'black', 'hispanic', 're74', 're75', 'unemp74', 'unemp75')

# ---- Nearest Neighbour Matching without Replacement
summarise_data <- function(df, treat, y, avg_cols) {
  # Calculate the difference of means for a specified column and the average 
  #   values for a list of columns.
  #   
  #   Parameters:
  #   df (data frame): The input data frame.
  #   treat (str): The name of the column over which to calculate the difference of means.
  #   y (str): The name of the outcome for which to calculate the difference of means.
  #   avg_cols (list): A list of column names for which to calculate the average values.
  #   
  #   Returns:
  #   result: A list with the difference of means, number of controls and the average values.
    
  ATT <- mean(df[[y]][df[[treat]] == 1]) - mean(df[[y]][df[[treat]] == 0])
  avg_values <- sapply(avg_cols, function(col) mean(df[[col]]))
  N_Y0 <- sum(df[[treat]] == 0)
  
  result <- list(difference_of_means = ATT, average_values = avg_values, number_controls = N_Y0)
  return(result)
}

# ---- Nearest Neighbour Matching without Replacement
# Low-to-High
matched_df <- nearest_neighbour(obs %>% arrange(desc(treat), pscore), 'treat', 'pscore')
resultsLH <- summarise_data(matched_df, 'treat', 're78', sumvars)

# High-to-Low
matched_df <- nearest_neighbour(obs %>% arrange(desc(treat), desc(pscore)), 'treat', 'pscore')
resultsHL <- summarise_data(matched_df, 'treat', 're78', sumvars)

# Random
set.seed(121316)  # Reproducibility
matched_df <- nearest_neighbour(obs %>% sample_frac(1), 'treat', 'pscore')
#matched_df <- nearest_neighbour(obs %>% sample_frac(1) %>% arrange(pscore), 'treat', 'pscore')
resultsR <- summarise_data(matched_df, 'treat', 're78', sumvars)

# ---- Nearest Neighbour Matching with Replacement
nearest_neighbour_replacement <- function(df, treat_col, pscore_col) {
  treated <- df %>% filter(!!sym(treat_col) == 1)
  control <- df %>% filter(!!sym(treat_col) == 0)
  matched_pairs <- list()
  
  for (i in 1:nrow(treated)) {
    treat_row <- treated[i, ]
    control$distance <- abs(control[[pscore_col]] - treat_row[[pscore_col]])
    closest_control_idx <- which.min(control$distance)
    matched_pairs[[i]] <- list(treat_row, control[closest_control_idx, ])
  }
  
  matched_treated <- bind_rows(lapply(matched_pairs, `[[`, 1))
  matched_control <- bind_rows(lapply(matched_pairs, `[[`, 2))
  matched_units_df <- bind_rows(matched_treated, matched_control)
  return(matched_units_df)
}

matched_df <- nearest_neighbour_replacement(obs, 'treat', 'pscore')
resultsNNR <- summarise_data(matched_df, 'treat', 're78', sumvars)
cat(sprintf("ATT: %.2f, Number of Controls: %d\n", resultsNNR$difference_of_means, resultsNNR$number_controls))

# ---- Nearest Neighbour Matching with Replacement
print(resultsNNR$average_values)

# ---- Caliper Matching
caliper_match <- function(df, treat_col, pscore_col, caliper) {
  treated <- df %>% filter(!!sym(treat_col) == 1)
  control <- df %>% filter(!!sym(treat_col) == 0)
  matched_pairs <- list()
  
  for (i in 1:nrow(treated)) {
    treat_row <- treated[i, ]
    control$distance <- abs(control[[pscore_col]] - treat_row[[pscore_col]])
    control_in_caliper <- control %>% filter(distance <= caliper)
    
    if (nrow(control_in_caliper) > 0) {
      avg_control_row <- control_in_caliper %>% 
        select_if(is.numeric) %>%
        colMeans(na.rm = TRUE)
      avg_control_row <- as.data.frame(t(avg_control_row))
      avg_control_row$NY0 <- nrow(control_in_caliper)
      matched_pairs[[i]] <- list(treat_row, avg_control_row)
    } else {
      closest_match <- control[which.min(control$distance), ]
      closest_match$NY0 <- 1
      matched_pairs[[i]] <- list(treat_row, closest_match)
    }
  }
  
  matched_treated <- bind_rows(lapply(matched_pairs, `[[`, 1))
  matched_control <- bind_rows(lapply(matched_pairs, `[[`, 2))
  matched_units_df <- bind_rows(matched_treated, matched_control)
  return(matched_units_df)
}

# Aplicar caliper matching
calipers <- c(0.00001, 0.00005, 0.0001)
resultsCaliper <- list()

for (caliper in calipers) {
  matched_df_caliper <- caliper_match(obs, 'treat', 'pscore', caliper)
  cat(sprintf("Caliper: %.5f, Total Control Units: %d\n", caliper, sum(matched_df_caliper$NY0)))
  resultsC1 <- summarise_data(matched_df_caliper, 'treat', 're78', sumvars)
  resultsCaliper[[length(resultsCaliper) + 1]] <- resultsC1
  print(resultsC1)
}

# ---- Bringing things together
resultsNC <- summarise_data(obs, 'treat', 're78', sumvars)
resultsExp <- summarise_data(exp, 'treat', 're78', sumvars)

# ---- Bringing things together
row_labels <- c("NSW" , "CPS", "Low-to-High", "High-to-Low", "Random", 
                "Caliper 0.00001", "Caliper 0.00005", "Caliper 0.0001", "NN Replacement")
col_labels <- c("Age", "School", "Black", "Hispanic", "No Degree", "Married", "RE74", "RE75", "ATT")

results_df <- data.frame(matrix(ncol = length(col_labels), nrow = length(row_labels)))
rownames(results_df) <- row_labels
colnames(results_df) <- col_labels

results_mapping <- list(
  "NSW" = resultsExp,
  "CPS" = resultsNC,
  "Low-to-High" = resultsLH,
  "High-to-Low" = resultsHL,
  "Random" = resultsR,
  "Caliper 0.00001" = resultsCaliper[[1]],
  "Caliper 0.00005" = resultsCaliper[[2]],
  "Caliper 0.0001" = resultsCaliper[[3]],
  "NN Replacement" = resultsNNR
)

for (label in names(results_mapping)) {
  result <- results_mapping[[label]]
  results_df[label, ] <- c(result$average_values['age'], result$average_values['education'], 
                           result$average_values['black'], result$average_values['hispanic'], 
                           result$average_values['nodegree'], result$average_values['married'], 
                           result$average_values['re74'], result$average_values['re75'], 
                           result$difference_of_means)
}

results_df

# ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
library(haven)
library(dplyr)
library(tidyr)
library(ggplot2)

# ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
# Load the data
birth_weight <- read.csv("data/Almond_et_al_2005.csv")

# Recode variables
birth_weight <- birth_weight %>%
  mutate(mmarried = ifelse(mmarried == "Married", 1, 0),
         fbaby = ifelse(fbaby == "Yes", 1, 0),
         mbsmoke = ifelse(mbsmoke == "Smoker", 1, 0))

# Define covariates
covariates <- c('mmarried', 'mage', 'fage', 'mrace', 'frace',
                'medu', 'fbaby', 'monthslb', 'fhisp', 'foreign',
                'order', 'prenatal', 'deadkids', 'lbweight')

# Covariate Labels
covariate_labels <- c('Married', "Mother's Age", "Father's Age", "Mother's Race", 
                      "Father's Race", "Mother's Education", 'First Baby',
                      'Months Since Last Birth', 'Father Hispanic', 
                      'Mother Foreign Born', 'Birth Order', 'Prenatal Care', 
                      'Previous Dead Kids', 'Low Birth Weight')
names(covariate_labels) <- covariates

pscore_label <- 'Propensity Score'
treatment_label <- 'Mother Smoked'
outcome_label <- 'Birth Weight'

# ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
# Estimate Propensity Scores using logistic regression
logit_model <- glm(mbsmoke ~ ., data = birth_weight[, c('mbsmoke', covariates)], family = binomial)
birth_weight$pscore <- predict(logit_model, type = "response")

# ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
# Visualize
sorted_values = sort(birth_weight$pscore)

# Calculate the cumulative density (0 for lowest up to 1 for highest)
cdf <- seq(1, length(sorted_values)) / length(sorted_values)

# Plot the cumulative density function
plot(sorted_values, cdf, pch = 16, col = "blue", xlab = expression(hat("Smokes")), ylab = "Cumulative Density", main = "Cumulative Density Function")
grid()

# ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
nearest_neighbour <- function(df, treat_col, pscore_col) {
  treated <- df[df[[treat_col]] == 1, ]
  control <- df[df[[treat_col]] == 0, ]

  matched_pairs <- list()

  for (i in 1:nrow(treated)) {
    treat_row <- treated[i, ]
    control <- control %>% mutate(distance = abs(!!sym(pscore_col) - treat_row[[pscore_col]]))
    closest_control_idx <- which.min(control$distance)
    closest_control_row <- control[closest_control_idx, ]

    matched_pairs[[i]] <- list(treat_row, closest_control_row)

    control <- control[-closest_control_idx, ]
  }

  matched_treated <- do.call(rbind, lapply(matched_pairs, function(x) x[[1]]))
  matched_control <- do.call(rbind, lapply(matched_pairs, function(x) x[[2]]))

  # Ensure both frames have the samen number of columns
  common_cols <- intersect(names(matched_treated), names(matched_control))
  matched_treated <- matched_treated[, common_cols, drop = FALSE]
  matched_control <- matched_control[, common_cols, drop = FALSE]

  matched_units_df <- rbind(matched_treated, matched_control)
  return(matched_units_df)
}

# ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
# Apply the nearest_neighbour function to the data
matched_data <- nearest_neighbour(birth_weight, 'mbsmoke', 'pscore')

# Count the original frequencies of 'mbsmoke'
N_orig <- table(birth_weight$mbsmoke)
print(N_orig)  # Print the original frequencies

# ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
# Count the frequencies in the matched data
N_match <- table(matched_data$mbsmoke)
print(N_match)  # Print the frequencies after matching

# ---- Trimming to Ensure Common Support
# Visualization of Propensity Score overlap without altering the original variable
ggplot(birth_weight, aes(x = pscore, fill = factor(mbsmoke, levels = c(0, 1), labels = c("No", "Yes")))) +
  geom_histogram(bins = 50, alpha = 0.5, position = "identity", aes(y = after_stat(density))) +
  scale_fill_manual(values = c("No" = "blue", "Yes" = "red"), name = "Smoker") +
  labs(x = expression(hat("Propensity Score")), y = "Density", title = "Propensity Score Overlap") +
  theme_minimal()

# ---- Trimming to Ensure Common Support
# Separate treated and control groups based on the defined labels
treated <- birth_weight[birth_weight$mbsmoke == 1, ]
control <- birth_weight[birth_weight$mbsmoke == 0, ]

# Check for overlap and calculate the min and max of the propensity score for both groups
overlap_check <- aggregate(pscore ~ mbsmoke, data = birth_weight, FUN = function(x) c(min = min(x), max = max(x)))

# Convert the matrix in the result to separate columns for min and max
overlap_check <- data.frame(
  mbsmoke = overlap_check$mbsmoke,
  min_pscore = overlap_check$pscore[, "min"],
  max_pscore = overlap_check$pscore[, "max"]
)

# Update the output to be more descriptive
overlap_check$mbsmoke <- ifelse(overlap_check$mbsmoke == 1, "Treatment: Yes", "Treatment: No")

# Print the overlap check results
print("Overlap Check for Propensity Scores:")

# ---- Trimming to Ensure Common Support
print(overlap_check)

# ---- Minima and Maxima Comparison
minima_maxima_trimming <- function(df, treat_col, pscore_col) {
  treated <- df %>% filter(!!sym(treat_col) == 1)
  control <- df %>% filter(!!sym(treat_col) == 0)
  
  common_support_min <- max(min(treated[[pscore_col]]), min(control[[pscore_col]]))
  common_support_max <- min(max(treated[[pscore_col]]), max(control[[pscore_col]]))
  
  trimmed_df <- df %>% filter(!!sym(pscore_col) >= common_support_min & !!sym(pscore_col) <= common_support_max)
  return(trimmed_df)
}

# ---- Minima and Maxima Comparison
# Apply trimming (assuming the minima_maxima_trimming function is defined)
trimmed_birth_weight <- minima_maxima_trimming(birth_weight, 'mbsmoke', 'pscore')

# Visualization of Propensity Score overlap after trimming
ggplot(trimmed_birth_weight, aes(x = pscore, fill = factor(mbsmoke, levels = c(0, 1), labels = c("No", "Yes")))) +
  geom_histogram(bins = 50, alpha = 0.5, position = "identity", aes(y = after_stat(density))) +
  scale_fill_manual(values = c("No" = "blue", "Yes" = "red"), name = "Smoker") +
  labs(x = expression(hat("Propensity Score")), y = "Density", title = "Propensity Score Overlap after Trimming") +
  theme_minimal()

# ---- Trimming based on the support region
ggplot() +
  geom_density(aes(x = treated$pscore, color = "Treated"), linewidth = 1) +
  geom_density(aes(x = control$pscore, color = "Control"), linewidth = 1) +
  labs(x = "Propensity Score", y = "Density", color = "Group") +
  theme_minimal()

# ---- Trimming based on the support region
# Assign values to variables
df            <- birth_weight
treatment_col <- "mbsmoke"
pscore_col    <- "pscore"

# Separate into treated group (D = 1) and control group (D = 0)
treated <- subset(df, df[[treatment_col]] == 1)
control <- subset(df, df[[treatment_col]] == 0)

# Estimate the density functions for each group
# Non-parametric density estimators (KDE) for each group
kde_treated <- density(treated[[pscore_col]])
kde_control <- density(control[[pscore_col]])

# Create a function to interpolate the densities for each propensity score
density_treated_func <- approxfun(kde_treated$x, kde_treated$y)
density_control_func <- approxfun(kde_control$x, kde_control$y)

# Apply the estimated densities to all pscore values in the df
df$density1 <- density_treated_func(df[[pscore_col]])
df$density0 <- density_control_func(df[[pscore_col]])

# ---- Trimming based on the support region
# Define the threshold
cq <- 0.05

# Count the observations that satisfy density1 > 0.05 and density0 > 0.05
nkeep <- sum(df$density1 > cq & df$density0 > cq)

# Calculate the proportion of observations that are kept
pkeep <- nkeep / nrow(df)

# Print the result
cat(sprintf("Setting density at %f results in %.2f%% of data kept\n", cq, pkeep * 100))

# ---- Trimming based on the support region
# Define the threshold
cq <- 0.25

# Count the observations that satisfy density1 > cq and density0 > cq
nkeep <- sum(df$density1 > cq & df$density0 > cq)

# Calculate the proportion of observations that are kept
pkeep <- nkeep / nrow(df)

# Print the result
cat(sprintf("Setting density at %.2f results in %.2f%% of data kept\n", cq, pkeep * 100))

# ---- Trimming based on the support region
# Define the initial variables
pkeep <- 1
cq    <- 0
delta <- 0.0001

# Implement the while loop
while (pkeep > 0.98) {
  cq <- cq + delta
  nkeep <- sum(df$density1 > cq & df$density0 > cq)
  pkeep <- nkeep / nrow(df)
}

# Print the result
cat(sprintf("The trim value is %.4f, resulting in a final dataset of %d (%.2f%% of data).\n", cq, nkeep, pkeep * 100))

# ---- Trimming based on the support region
# Filter the dataset with the values that meet the final threshold
trimmed_data <- subset(df, density1 > cq & density0 > cq)

# ---- Trimming based on the support region
# Visualize the overlap after trimming
ggplot(trimmed_data, aes(x = pscore, fill = factor(mbsmoke))) +
  geom_histogram(bins = 30, position = "identity", alpha = 0.5, aes(y = after_stat(density))) +
  scale_fill_manual(values = c("#00BFC4", "#F8766D"), name = "Mother Smoked", labels = c("No", "Yes")) +
  labs(x = "Propensity Score", y = "Density", title = "Propensity Score Overlap after Ensuring Common Support") +
  theme_minimal() +
  theme(legend.title = element_text(size = 12),
        legend.text = element_text(size = 10),
        plot.title = element_text(hjust = 0.5, size = 14))

# ---- t-Tests of Balance
balance_table_ttest <- function(data, columns, group, alpha = 0.05) {
  # Create an empty list to store the results
  balance_results <- list()
  
  # Iterate over the columns (covariates) to perform t-tests
  for (col in columns) {
    group1 <- data[data[[group]] == 1, col]  # Subset for group 1 (treated)
    group0 <- data[data[[group]] == 0, col]  # Subset for group 0 (control)
    
    # Perform the t-test
    t_test <- t.test(group1, group0, var.equal = FALSE)  # Test without assuming equal variances
    p_val <- t_test$p.value
    t_stat <- t_test$statistic
    
    # Check if the null hypothesis is rejected at the given significance level
    reject_null <- p_val < alpha
    
    # Store the results in the list
    balance_results[[col]] <- list(
      't-statistic' = t_stat,
      'p-value' = p_val,
      'Reject Null (p < alpha)' = reject_null
    )
  }
  
  # Convert the list of results to a data frame
  balance_df <- do.call(rbind, lapply(balance_results, as.data.frame))
  rownames(balance_df) <- columns  # Label the rows with the covariate names
  
  return(balance_df)
}

# ---- t-Tests of Balance
# Evaluate before matching
balance_before <- balance_table_ttest(birth_weight, covariates, "mbsmoke")
print("Balance before matching:")

# ---- t-Tests of Balance
print(balance_before)

# ---- t-Tests of Balance
# Evaluate after matching
balance_after <- balance_table_ttest(matched_data, covariates, "mbsmoke")
print("Balance after matching:")

# ---- t-Tests of Balance
print(balance_after)

# ---- Standardized mean differences
standardized_mean_differences <- function(df, treatment, covariates) {
  smd <- sapply(covariates, function(covariate) {
    mean_treated <- mean(df[[covariate]][df[[treatment]] == 1])
    mean_control <- mean(df[[covariate]][df[[treatment]] == 0])
    pooled_sd <- sqrt((var(df[[covariate]][df[[treatment]] == 1]) + var(df[[covariate]][df[[treatment]] == 0])) / 2)
    return((mean_treated - mean_control) / pooled_sd)
  })
  
  return(smd)
}

# ---- Standardized mean differences
# Calculate standardized mean differences before and after matching
smd_unadjusted <- standardized_mean_differences(birth_weight, "mbsmoke", covariates)
smd_adjusted <- standardized_mean_differences(matched_data, "mbsmoke", covariates)

# Create a DataFrame for the results
smd_df <- data.frame(Covariate = covariate_labels, 
                     Unadjusted = smd_unadjusted, 
                     Adjusted = smd_adjusted)
smd_df

# ---- Standardized mean differences
smd_melted <- pivot_longer(smd_df, cols = c("Unadjusted", "Adjusted"), 
                           names_to = "Sample", values_to = "Mean_Differences")

ggplot(smd_melted, aes(x = Mean_Differences, y = Covariate, color = Sample)) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0, color = "grey", linetype = "dashed") +
  scale_color_manual(values = c("Adjusted" = "orange", "Unadjusted" = "blue")) +
  labs(x = "Standardized Mean Differences", y = "Covariate") +
  theme_minimal()

# ---- Compare Covariate Balance Before and After Trimming
# Apply labels from earlier to covariates to create a labeled list
covariates_full <- unname(sapply(covariates, function(cov) covariate_labels[[cov]]))

# Apply labels for propensity score, treatment, and outcome variables
pscore_label <- 'Propensity Score'
treatment_label <- 'Mother Smoked'
outcome_label <- 'Birth Weight'

# Print the labels and covariates for verification
print(covariates_full)

# ---- Compare Covariate Balance Before and After Trimming
print(pscore_label)

# ---- Compare Covariate Balance Before and After Trimming
print(treatment_label)

# ---- Compare Covariate Balance Before and After Trimming
print(outcome_label)

# ---- Compare Covariate Balance Before and After Trimming
# Generate the matching based on the trimmed data
matched_trimmed_data <- nearest_neighbour(trimmed_data, "mbsmoke", "pscore")

# Calculate standardized mean differences before and after trimming and matching
smd_unadjusted_trimmed <- standardized_mean_differences(trimmed_data, "mbsmoke", covariates)
smd_adjusted_trimmed <- standardized_mean_differences(matched_trimmed_data, "mbsmoke", covariates)

# Create a data frame with the results
smd_df_trimmed <- data.frame(
  Covariate = covariates_full,  # full names of the variables
  Unadjusted = sapply(covariates, function(cov) smd_unadjusted_trimmed[[cov]]),
  Adjusted = sapply(covariates, function(cov) smd_adjusted_trimmed[[cov]])
)

# Display the DataFrame with the results
print(smd_df_trimmed)

# ---- Compare Covariate Balance Before and After Trimming
# Reshape to facilitate plotting
smd_melted_trimmed <- pivot_longer(smd_df_trimmed, cols = c("Unadjusted", "Adjusted"),
                                   names_to = "Sample", values_to = "Mean_Differences")


# Visualize 
ggplot(smd_melted_trimmed, aes(x = Mean_Differences, y = Covariate, color = Sample)) +
  geom_point(size = 3) +
  geom_vline(xintercept = 0, color = "grey", linetype = "dashed") +
  scale_color_manual(values = c("Adjusted" = "orange", "Unadjusted" = "blue")) +
  labs(x = "Standardized Mean Differences", y = "Covariate",
       title = "Covariate Balance after Trimming and Matching") +
  theme_minimal()

# ---- Code Call-out 3.3 - Inverse Propensity Score Weighting, Regression and Matching
library(dplyr)

# Load the data
df <- read.csv("data/Millimet_Tchernis_2009.csv")

# Rescale GDP to thousands of dollars
df$rgdpch <- df$rgdpch / 1000

# Create necessary variables
df <- df %>%
  mutate(rgdpchXareap  = rgdpch * areap,
         rgdpchXpolity = rgdpch * polity,
         areapXpolity  = areap * polity)

# Define covariates and treatment variable
covariates <- c("rgdpch", "polity", "areap", 
                "rgdpchXareap", "rgdpchXpolity", "areapXpolity")
treatment <- "gattwto"
outcome <- "co2perc"

# ---- Matching-based estimation
# Define the covariate and treatment matrices
X <- df[, covariates]
y <- df[[treatment]]

# Fit the logit model
logit_model <- glm(as.formula(paste(treatment, "~", paste(covariates, collapse = " + "))),
                   data = df, family = binomial(link = "logit"))

# Calculate the propensity score and add it to the dataframe
df$pscore <- predict(logit_model, type = "response")

# Trim the propensity score values within range (optional, as in Python)
# df$pscore <- pmin(pmax(df$pscore, 1e-5), 1 - 1e-5)

# Filter observations with propensity scores between 0.05 and 0.95
df <- df %>%
  filter(pscore >= 0.05 & pscore <= 0.95)

# ---- Matching-based estimation
# Perform matching with replacement
matched_df_ATT <- nearest_neighbour_replacement(df, treatment, "pscore")

# Calculate the Average Treatment Effect on the Treated (ATT)
ATT_match <- mean(matched_df_ATT[matched_df_ATT[[treatment]] == 1, outcome]) - 
             mean(matched_df_ATT[matched_df_ATT[[treatment]] == 0, outcome])

# Display the ATT result
ATT_match

# ---- Matching-based estimation
# Create the `untreat` variable as the complement of the treatment variable
df$untreat <- 1 - df[[treatment]]

# Perform matching with replacement using `untreat` to calculate the ATU
matched_df_ATU <- nearest_neighbour_replacement(df, "untreat", "pscore")

# Check the columns of both dataframes
colnames(matched_df_ATT)

# ---- Matching-based estimation
colnames(matched_df_ATU)

# ---- Matching-based estimation
# Ensure both dataframes have the same columns
matched_df_ATU <- matched_df_ATU[, colnames(matched_df_ATT), drop = FALSE]

# Combine the matched dataframes using rbind
matched_df_ATE <- rbind(matched_df_ATT, matched_df_ATU)

# Calculate the Average Treatment Effect (ATE)
ATE_match <- mean(matched_df_ATE[matched_df_ATE[[treatment]] == 1, outcome]) - 
             mean(matched_df_ATE[matched_df_ATE[[treatment]] == 0, outcome])

# Display the ATE result
ATE_match

# ---- Regression-based estimation
# Rescale all variables to have a mean of zero
for (column in covariates) {
    df[[column]] <- df[[column]] - mean(df[[column]], na.rm = TRUE)
}

# Create interaction terms between covariates and the treatment variable
interaction_terms <- paste0(covariates, "_T")
df[interaction_terms] <- df[covariates] * df[[treatment]]

head(df)

# ---- Regression-based estimation
# Prepare the data for regression
X <- df[c(covariates, interaction_terms, treatment)]
X <- cbind(1, X)  # Add constant (intercept)
colnames(X)[1] <- "const"  # Name the constant as 'const'
y <- df[[outcome]]

# Perform linear regression
reg_model <- lm(y ~ ., data = as.data.frame(X))
summary(reg_model)

# ---- Regression-based estimation
# Extract the coefficient for the treatment variable (ATT)
coef_treatment <- coef(reg_model)[treatment]
coef_treatment

# ---- Regression-based estimation
# Prepare the data for regression
df_control <- df[df[[treatment]] == 0, ]
X_control <- df_control[covariates]
X_control <- cbind(1, X_control)  # Add constant (intercept)
colnames(X_control)[1] <- "const"  # Name the constant as 'const'
y_control <- df_control[[outcome]]

# Perform linear regression
model <- lm(y_control ~ ., data = as.data.frame(X_control))
summary(model)

# ---- Regression-based estimation
# Predict for the entire dataset
X_full <- df[covariates]
X_full <- cbind(1, X_full)  # Add constant
colnames(X_full)[1] <- "const"  # Name the constant as 'const'
df$Y0hat <- predict(model, newdata = as.data.frame(X_full))

# ---- Regression-based estimation
# Filter the data for the treated group
df_treat <- df[df[[treatment]] == 1, ]
X_treat <- df_treat[covariates]
X_treat <- cbind(1, X_treat)  # Add constant (intercept)
colnames(X_treat)[1] <- "const"  # Name the constant as 'const'
y_treat <- df_treat[[outcome]]

# Perform linear regression for the treated group
model <- lm(y_treat ~ ., data = as.data.frame(X_treat))
summary(model)

# ---- Regression-based estimation
# Generate predictions for the entire dataset
df$Y1hat <- predict(model, newdata = as.data.frame(X_full))

# ---- Regression-based estimation
# Calculate the difference between predictions
df$tau_i <- df$Y1hat - df$Y0hat

# Calculate the mean of tau_i
mean_tau_i <- mean(df$tau_i, na.rm = TRUE)
print(mean_tau_i)

# ---- Regression-based estimation
# Calculate tau_ii
df$tau_ii <- df[[treatment]] * (df[[outcome]] - df$Y0hat) + (1 - df[[treatment]]) * (df$Y1hat - df[[outcome]])

# Calculate the mean of tau_ii
mean_tau_ii <- mean(df$tau_ii, na.rm = TRUE)
print(mean_tau_ii)

# ---- Regression-based estimation
# Calculate the ATT only for the treatment group
att_reg <- mean(df$tau_i[df[[treatment]] == 1], na.rm = TRUE)
cat("ATT from Regression:", att_reg, "\n")

# ---- Inverse Propensity Score Weighting
# Create the weights column based on the propensity score
df$weights <- ifelse(df[[treatment]] == 1, 1 / df$pscore, 1 / (1 - df$pscore))

# Create the scatter plot using ggplot2
library(ggplot2)

ggplot(df, aes(x = pscore, y = co2perc, size = weights, color = factor(gattwto))) +
  geom_point(alpha = 0.3) +
  scale_color_manual(values = c("red", "blue"), labels = c("Treatment", "Control")) +
  labs(x = "Propensity Score", y = "Outcome (co2perc)", color = "Treatment Group") +
  ggtitle("Outcomes and Propensity Scores") +
  theme_minimal()

# ---- Inverse Propensity Score Weighting
# Create weighted columns for the outcome and weight
y <- df[[outcome]]
df$Y_w <- ifelse(df[[treatment]] == 1, y / df$pscore, y / (1 - df$pscore))
df$W_w <- ifelse(df[[treatment]] == 1, 1 / df$pscore, 1 / (1 - df$pscore))

# Calculate NT, NC, DT, and DC
NT <- sum(df$Y_w[df[[treatment]] == 1], na.rm = TRUE)
NC <- sum(df$Y_w[df[[treatment]] == 0], na.rm = TRUE)
DT <- sum(df$W_w[df[[treatment]] == 1], na.rm = TRUE)
DC <- sum(df$W_w[df[[treatment]] == 0], na.rm = TRUE)

# Calculate the ATE
ATE <- (NT / DT) - (NC / DC)
cat("The ATE is:", ATE, "\n")

# ---- Inverse Propensity Score Weighting
# Define the outcome variable
y <- df[[outcome]]

# Define the design matrix with the constant and treatment variable
X <- df[[treatment]]
X <- cbind(1, X)  # Add constant
colnames(X) <- c("const", treatment)

# Perform weighted regression
library(stats)
reg_model <- lm(y ~ X, weights = df$weights)
summary(reg_model)

# ---- Inverse Propensity Score Weighting
# Filter data for the treatment and control groups
Y1_df <- df[df[[treatment]] == 1, ]
Y0_df <- df[df[[treatment]] == 0, ]

# Calculate the weighted means for each group
Y1_mean <- weighted.mean(Y1_df[[outcome]], Y1_df$weights, na.rm = TRUE)
Y0_mean <- weighted.mean(Y0_df[[outcome]], Y0_df$weights, na.rm = TRUE)

# Calculate the ATE and display the results
ATE <- Y1_mean - Y0_mean
cat(sprintf("Control group average is %.4f. Treatment group average is %.4f. ATE is %.4f.", Y0_mean, Y1_mean, ATE), "\n")

# ---- Inverse Propensity Score Weighting
# Create weight columns for ATT and weighted outcome
df$weightsATT <- ifelse(df[[treatment]] == 1, 1, df$pscore / (1 - df$pscore))
df$Y_w <- ifelse(df[[treatment]] == 1, y, y * df$pscore / (1 - df$pscore))

# Calculate NT, NC, DT, and DC
NT <- sum(df$Y_w[df[[treatment]] == 1], na.rm = TRUE)
NC <- sum(df$Y_w[df[[treatment]] == 0], na.rm = TRUE)
DT <- sum(df$weightsATT[df[[treatment]] == 1], na.rm = TRUE)
DC <- sum(df$weightsATT[df[[treatment]] == 0], na.rm = TRUE)

# Calculate the ATT and display the result
ATT <- (NT / DT) - (NC / DC)
cat(sprintf("The ATT is: %.5f", ATT), "\n")

# ---- Inverse Propensity Score Weighting
# Perform weighted regression using ATT weights
reg_model <- lm(y ~ X, weights = df$weightsATT)
summary(reg_model)
