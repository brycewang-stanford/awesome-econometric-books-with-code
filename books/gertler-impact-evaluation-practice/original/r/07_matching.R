# ---- Chapter 7 Matching
df_w <- df %>%
  pivot_wider(names_from = round, # variable that determines new columns
              # variables that should be made "wide"
              values_from = c(health_expenditures, 
                              poverty_index, age_hh, age_sp,
                              educ_hh, educ_sp, female_hh,
                              indigenous, hhsize, dirtfloor,
                              bathroom, land, hospital_distance,
                              hospital)) %>%
  # remove the household that has missing values
  # as missing values are not allowed when using matchit
  filter(!is.na(health_expenditures_0))

# ---- Chapter 7 Matching
# We'll conduct propensity score estimation and matching at the same
# time, as the matchit function does this for us
psm_r <- matchit(enrolled ~ age_hh_0 + educ_hh_0,
                 data = df_w %>% dplyr::select(-hospital_0, -hospital_1), 
                 distance = "probit")
psm_ur <- matchit(enrolled ~ age_hh_0 + educ_hh_0 + age_sp_0 + educ_sp_0 +
                    female_hh_0 + indigenous_0 + hhsize_0 + dirtfloor_0 +
                    bathroom_0 + land_0 + hospital_distance_0,
                 data = df_w %>% dplyr::select(-hospital_0, -hospital_1), 
                 distance = "probit")

# ---- Chapter 7 Matching
htmlreg(list(psm_r$model, psm_ur$model),
        doctype = FALSE,
        custom.coef.map = list('age_hh_0' = "Age (HH) at Baseline",
                               'educ_hh_0' = "Education (HH) at Baseline",
                               'age_sp_0' = "Age (Spouse) at Baseline",
                               'educ_sp_0' = "Education (Spouse) at Baseline",
                               'female_hh_0' = "Female Head of Household (HH) at Baseline",
                               'indigenous_0' = "Indigenous Language Spoken at Baseline",
                               'hhsize_0' = "Number of Household Members at Baseline",
                               'dirtfloor_0' = "Dirt floor at Baseline",
                               'bathroom_0' = "Private Bathroom at Baseline",
                               'land_0' = "Hectares of Land at Baseline",
                               'hospital_distance_0' = "Distance From Hospital at Baseline"),
        caption = "Estimating the Propensity Score Based on Baseline Observed Characteristics",
        custom.model.names = c("Limited Set", "Full Set"))

# ---- Chapter 7 Matching
df_w <- df_w %>%
  mutate(ps_ur = psm_ur$model$fitted.values)

df_w %>%
  mutate(enrolled_lab = ifelse(enrolled == 1, "Enrolled", "Not Enrolled")) %>%
  ggplot(aes(x = ps_ur,
             group = enrolled_lab, colour = enrolled_lab, fill = enrolled_lab)) +
  geom_density(alpha = I(0.2)) +
  xlab("Propensity Score") +
  scale_fill_viridis_d("Status:", end = 0.7) +
  scale_colour_viridis_d("Status:", end = 0.7) +
  theme(legend.position = "bottom")

# ---- Chapter 7 Matching
kable(summary(psm_ur)$sum.all,
      caption = "Balance Before Matching") %>%
  kable_styling()

# ---- Chapter 7 Matching
kable(summary(psm_ur)$sum.matched,
      caption = "Balance After Matching") %>%
  kable_styling()

# ---- Chapter 7 Matching
match_df_r <- match.data(psm_r)
match_df_ur <- match.data(psm_ur)

# ---- Chapter 7 Matching
out_lm_r <- lm_robust(health_expenditures_1 ~ enrolled,
                      data = match_df_r, clusters = locality_identifier,
                      weights = weights)
out_lm_ur <- lm_robust(health_expenditures_1 ~ enrolled,
                      data = match_df_ur, clusters = locality_identifier,
                      weights = weights)

# ---- Chapter 7 Matching
htmlreg(list(out_lm_r, out_lm_ur),
        doctype = FALSE,
        caption = "Evaluating HISP: Matching on Baseline Characteristics and Regression Analysis",
        custom.model.names = c("Limited Set", "Full Set"))

# ---- Chapter 7 Matching
# limited set of covariates
df_long_match_r <- df %>%
  left_join(match_df_r %>% dplyr::select(household_identifier, weights)) %>%
  filter(!is.na(weights))

# ---- Chapter 7 Matching
# full set of covaraites
df_long_match_ur <- df %>%
  left_join(match_df_ur %>% dplyr::select(household_identifier, weights)) %>%
  filter(!is.na(weights))

# ---- Chapter 7 Matching
did_reg_r <- lm_robust(health_expenditures ~ enrolled * round,
                        data = df_long_match_r, weights = weights,
                        clusters = locality_identifier)

did_reg_ur <- lm_robust(health_expenditures ~ enrolled * round,
                        data = df_long_match_ur, weights = weights,
                        clusters = locality_identifier)

# ---- Chapter 7 Matching
htmlreg(list(did_reg_r, did_reg_ur), doctype = FALSE,
        custom.coef.map = list('enrolled' = "Enrollment",
                               'round' = "Round",
                               'enrolled:round' = "Enrollment X Round"),
        caption = "Evaluating HISP: Difference-in-Differences Regression Combined With Matching",
        custom.model.names = c("Limited Set", "Full Set"),
caption.above = TRUE)
