# ---- Chapter 3 Randomised Assignment
df_elig %>%
  filter(round == 0) %>%
  dplyr::select(treatment_locality, locality_identifier,
                age_hh, age_sp, educ_hh, educ_sp, female_hh, indigenous, 
                hhsize, dirtfloor, bathroom, land, hospital_distance) %>%
  tidyr::pivot_longer(-c("treatment_locality","locality_identifier")) %>%
  group_by(name) %>%
  do(tidy(lm_robust(value ~ treatment_locality, data = .))) %>%
  filter(term == "treatment_locality") %>%
  dplyr::select(name, estimate, std.error, p.value) %>%
  kable()

# ---- Chapter 3 Randomised Assignment
out_round0 <- lm_robust(health_expenditures ~ treatment_locality,
                        data = df_elig %>% filter(round == 0),
                        clusters = locality_identifier)
out_round1 <- lm_robust(health_expenditures ~ treatment_locality,
                        data = df_elig %>% filter(round == 1),
                        clusters = locality_identifier)
htmlreg(list(out_round0, out_round1), doctype = FALSE,
        custom.coef.map = list(`treatment_locality` = "Treatment Village",
                               `(Intercept)` = "Intercept"),
        custom.model.names = c("Baseline", "Follow Up"),
        caption = "Health Expenditures by Treatment Locality")

# ---- Chapter 3 Randomised Assignment
out_round1_nocov <- lm_robust(health_expenditures ~ treatment_locality,
                        data = df_elig %>% filter(round == 1),
                        clusters = locality_identifier)
out_round1_wcov <- lm_robust(health_expenditures ~ treatment_locality +
                               age_hh + age_sp + educ_hh + educ_sp + 
                               female_hh + indigenous + hhsize + dirtfloor + 
                               bathroom + land + hospital_distance,
                        data = df_elig %>% filter(round == 1),
                        clusters = locality_identifier)
htmlreg(list(out_round1_nocov, out_round1_wcov), doctype = FALSE,
        custom.coef.map = list(`treatment_locality` = "Treatment Village",
                               `(Intercept)` = "Intercept"),
        custom.model.names = c("No Covariate Adjust.", "With Covariate Adjust."),
        caption = "Evaluating HISP: Randomized Assignment with Regression Analysis")
