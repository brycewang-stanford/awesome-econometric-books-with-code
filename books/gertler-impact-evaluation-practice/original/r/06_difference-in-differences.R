# ---- Chapter 6 Difference-in-Differences
out_did <- lm_robust(health_expenditures ~ round * enrolled, 
                     data = df %>% filter(treatment_locality == 1),
                     clusters = locality_identifier)

out_did_wcov <- lm_robust(health_expenditures ~ round * enrolled +
                            age_hh + age_sp + educ_hh + educ_sp + 
                           female_hh + indigenous + hhsize + dirtfloor + 
                           bathroom + land + hospital_distance, 
                     data = df %>% filter(treatment_locality == 1),
                     clusters = locality_identifier)

# ---- Chapter 6 Difference-in-Differences
htmlreg(list(out_did, out_did_wcov), doctype = FALSE,
        custom.coef.map = list('enrolled' = "Enrollment",
                               'round' = "Round",
                               'round:enrolled' = "Enrollment X Round"),
        caption = "Evaluating HISP: Difference-in-Differences with Regression",
        caption.above = TRUE,
        custom.model.names = c("No Covariate Adjustment", "With Covariate Adjustment"))
