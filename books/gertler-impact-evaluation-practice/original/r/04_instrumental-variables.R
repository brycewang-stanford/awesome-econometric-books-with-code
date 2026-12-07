# ---- Chapter 4 Instrumental Variables
m_enroll <- lm_robust(enrolled_rp ~ promotion_locality,
                      clusters = locality_identifier,
                      data = df %>% filter(round == 1))

htmlreg(m_enroll, doctype = FALSE,
        custom.coef.map = list(`promotion_locality` = "Promotion Locality",
                               `(Intercept)` = "Intercept"),
        caption = "Randomized Promotion Comparison of Enrollment Rate in HISP",
        custom.model.names = "Enrollment Rate")

# ---- Chapter 4 Instrumental Variables
m_base_health <- lm_robust(health_expenditures ~ promotion_locality,
                           clusters = locality_identifier,
                           data = df %>% filter(round == 0)
                           )
htmlreg(m_base_health, doctype = FALSE,
        custom.coef.map = list(`promotion_locality` = "Promotion Locality",
                               `(Intercept)` = "Intercept"),
        caption = "Randomized Promotion Comparison of Mean Household Expenditures at Baseline",
        custom.model.names = "Household Expenditures at Baseline")

# ---- Chapter 4 Instrumental Variables
m_post_health <- lm_robust(health_expenditures ~ promotion_locality,
                           clusters = locality_identifier,
                           data = df %>% filter(round == 1)
                           )
htmlreg(m_post_health, doctype = FALSE,
        custom.coef.map = list(`promotion_locality` = "Promotion Locality",
                               `(Intercept)` = "Intercept"),
        caption = "Randomized Promotion Comparison of Mean Household Expenditures at Follow-Up",
        custom.model.names = "Household Expenditures at Follow-Up")

# ---- Chapter 4 Instrumental Variables
m_cace <- iv_robust(health_expenditures ~ enrolled_rp |
                      promotion_locality,
                    clusters = locality_identifier,
                    data = df %>% filter(round == 1))
m_cace_wcov <- iv_robust(health_expenditures ~ enrolled_rp + 
                           age_hh + age_sp + educ_hh + educ_sp + 
                           female_hh + indigenous + hhsize + dirtfloor + 
                           bathroom + land + hospital_distance | 
                           promotion_locality + 
                           age_hh + age_sp + educ_hh + educ_sp + 
                           female_hh + indigenous + hhsize + dirtfloor + 
                           bathroom + land + hospital_distance ,
                           clusters = locality_identifier,
                           data = df %>% filter(round == 1))
htmlreg(list(m_cace, m_cace_wcov), doctype = FALSE,
        custom.coef.map = list(`enrolled_rp` = "Enrollment",
                               `(Intercept)` = "Intercept"),
        custom.model.names = c("No Covariate Adjustment", "With Covariate Adjustment"),
        caption = "Evaluating HISP: Randomized Promotion as an Instrumental Variable")
