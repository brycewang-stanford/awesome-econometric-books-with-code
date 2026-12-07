# ---- Chapter 5 Regression Discontinuity Designs
# Create data subset with only treatment localities
df_treat <- df %>%
  filter(treatment_locality == 1)

# ---- Chapter 5 Regression Discontinuity Designs
ggplot(df_treat, aes(x = poverty_index)) +
  geom_vline(xintercept = 58) +
  geom_density() +
  labs(x = "Poverty Index")

# ---- Chapter 5 Regression Discontinuity Designs
test_density <- rdplotdensity(rdd = rddensity(df_treat$poverty_index, c = 58), 
                              X = df_treat$poverty_index, 
                              type = "both")

# ---- Chapter 5 Regression Discontinuity Designs
ggplot(df_treat, aes(y = enrolled, x = poverty_index)) +
  geom_vline(xintercept = 58) +
  geom_point() +
  labs(x = "Poverty Index", y = "Enrolled")

# ---- Chapter 5 Regression Discontinuity Designs
df_treat %>%
  filter(round == 1) %>%
  mutate(enrolled_lab = ifelse(enrolled == 1, "Enrolled", "Not Enrolled")) %>%
  ggplot(aes(x = poverty_index, y = health_expenditures,
             group = enrolled_lab, colour = enrolled_lab, fill = enrolled_lab)) +
  geom_point(alpha = 0.03) +
  geom_smooth(method = "lm") +
  labs(x = "Poverty Index", y = "Health Expenditures") +
  scale_colour_viridis_d("Enrollment:", end = 0.7) +
  scale_fill_viridis_d("Enrollment:", end = 0.7) +
  theme(legend.position="bottom")

# ---- Chapter 5 Regression Discontinuity Designs
df_treat <- df_treat %>%
  mutate(poverty_index_c0 = poverty_index - 58)

out_rdd <- lm_robust(health_expenditures ~ poverty_index_c0 * enrolled + 
                           age_hh + age_sp + educ_hh + educ_sp + 
                           female_hh + indigenous + hhsize + dirtfloor + 
                           bathroom + land + hospital_distance,
                     data = df_treat %>% filter(round == 1))

# ---- Chapter 5 Regression Discontinuity Designs
htmlreg(out_rdd, doctype = FALSE,
        custom.coef.map = list('enrolled' = "Enrollment"),
        caption = "Evaluating HISP: Regression Discontinuity Design with Regression Analysis",
        caption.above = TRUE)

# ---- Chapter 5 Regression Discontinuity Designs
out_rdd_cubic <- lm_robust(health_expenditures ~ enrolled * poverty_index_c0 +
                        enrolled * I(poverty_index_c0^2) + 
                        enrolled * I(poverty_index_c0^3) +
                        age_hh + age_sp + educ_hh + educ_sp + 
                        female_hh + indigenous + hhsize + dirtfloor +
                        bathroom + land + hospital_distance,
                     data = df_treat %>% filter(round == 1))

# ---- Chapter 5 Regression Discontinuity Designs
out_rdd5 <- lm_robust(health_expenditures ~ enrolled * poverty_index_c0 + 
                           age_hh + age_sp + educ_hh + educ_sp + 
                           female_hh + indigenous + hhsize + dirtfloor + 
                           bathroom + land + hospital_distance,
                     data = df_treat %>% filter(round == 1 &
                                                abs(poverty_index_c0) <=5))

# ---- Chapter 5 Regression Discontinuity Designs
htmlreg(list(out_rdd, out_rdd_cubic, out_rdd5), 
        doctype = FALSE,
        custom.model.names = c("Linear", "Cubic", "5 Point Window"),
        custom.coef.map = list('enrolled' = "Enrollment"),
        caption = "Evaluating HISP: Regression Discontinuity Design with Regression Analysis",
        caption.above = TRUE)
