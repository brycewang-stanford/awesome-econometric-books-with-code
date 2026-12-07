# ---- 1.1 The Bayes’ rule
# Define known probabilities
prob_disease <- 0.002        # P(Disease)
sensitivity <- 0.98          # P(Positive test | Disease) - True Positive Rate
false_positive_rate <- 0.02  # P(Positive test | No disease) - False Positive Rate

# Compute posterior using Bayes' theorem
posterior_prob <- (prob_disease * sensitivity) /
  (prob_disease * sensitivity + (1 - prob_disease) * false_positive_rate)

# Print the result
message(sprintf("Probability of disease given a positive test is %.2f", posterior_prob))

# ---- 1.1 The Bayes’ rule
# Define known probabilities
prior_resurrection <- 2 / (117 * 1e9)  # P(Resurrection)
true_positive_rate <- 0.9999999         # P(Witness | Resurrection)

# Assume a 50% false positive rate as implied in earlier context
false_positive_rate <- 0.5              # P(Witness | No Resurrection)

# Compute posterior probability using Bayes' rule
posterior_resurrection <- (prior_resurrection * true_positive_rate) /
  (prior_resurrection * true_positive_rate +
   (1 - prior_resurrection) * false_positive_rate)

# Print result
message(sprintf("Probability of resurrection given a witness is %.2e", posterior_resurrection))

# ---- 1.1 The Bayes’ rule
# Set simulation seed for reproducibility
set.seed(10101)

# Number of simulations
num_simulations <- 100000

# Monty Hall game function
simulate_game <- function(switch_door = FALSE) {
  doors <- 1:3
  car_location <- sample(doors, 1)
  first_guess <- sample(doors, 1)

  # Host reveals a goat
  if (car_location != first_guess) {
    host_opens <- doors[!doors %in% c(car_location, first_guess)]
  } else {
    host_opens <- sample(doors[doors != first_guess], 1)
  }

  # Determine second guess if player switches
  second_guess <- doors[!doors %in% c(first_guess, host_opens)]

  win_if_no_switch <- (first_guess == car_location)
  win_if_switch <- (second_guess == car_location)

  if (switch_door) {
    return(win_if_switch)
  } else {
    return(win_if_no_switch)
  }
}

# Simulate without switching
prob_no_switch <- mean(replicate(num_simulations, simulate_game(switch_door = FALSE)))
message(sprintf("Winning probability without switching: %.3f", prob_no_switch))

# ---- 1.1 The Bayes’ rule
# Simulate with switching
prob_with_switch <- mean(replicate(num_simulations, simulate_game(switch_door = TRUE)))
message(sprintf("Winning probability with switching: %.3f", prob_with_switch))
