# ---- 2.1 Before-After Designs
m_ba1 <- lm_robust(health_expenditures ~ round, 
                   clusters = locality_identifier,
                data = df %>% filter(treatment_locality==1 & enrolled ==1))

m_ba2 <- lm_robust(health_expenditures ~ round + age_hh + age_sp + educ_hh + 
                  educ_sp + female_hh + indigenous + hhsize + dirtfloor + 
                  bathroom + land + hospital_distance, 
                clusters = locality_identifier,
                data = df %>% filter(treatment_locality==1 & enrolled ==1))

# ---- 2.1 Before-After Designs
htmlreg(list(m_ba1, m_ba2), doctype = FALSE,
        custom.model.names = c("No Controls", "With Controls"),
        custom.coef.map = list('round' = "Post-Enrollment",
                               '(Intercept)' = "Intercept"),
        caption = "Change in Health Expenditures for Households Enrolled in Program",
        caption.above = TRUE)

# ---- 2.2 Enrolled vs. Non-Enrolled
m_ene1 <- lm_robust(health_expenditures ~ enrolled, 
                    clusters = locality_identifier,
                data = df %>% filter(treatment_locality==1 & round ==1))

m_ene2 <- lm_robust(health_expenditures ~ enrolled + age_hh + age_sp + educ_hh + 
                  educ_sp + female_hh + indigenous + hhsize + dirtfloor + 
                  bathroom + land + hospital_distance, 
                clusters = locality_identifier,
                data = df %>% filter(treatment_locality==1 & round ==1))

# ---- 2.2 Enrolled vs. Non-Enrolled
htmlreg(list(m_ene1, m_ene2), doctype = FALSE,
        custom.model.names = c("No Controls", "With Controls"),
        custom.coef.map = list('enrolled' = "Enrollment",
                               '(Intercept)' = "Intercept"),
        caption = "Difference in Health Expenditures Between Households Enrolled and Not Enrolled in Program",
        caption.above = TRUE)
