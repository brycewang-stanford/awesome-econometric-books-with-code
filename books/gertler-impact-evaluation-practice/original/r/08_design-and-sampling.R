# ---- Chapter 8 Design and Sampling
# mean and standard deviation of outcome
sumstats <- df_elig %>%
  filter(round == 1 & treatment_locality == 1) %>%
  summarise(mean_health = mean(health_expenditures),
            sd_health = sd(health_expenditures),
            mean_hospital = mean(hospital),
            sd_hospital = sd(hospital))

# ---- Chapter 8 Design and Sampling
power_calc_health <- tibble(d_health_expenditures = rep(-1:-3,2),
                            power = rep(c(0.8, 0.9), each = 3)) %>%
  mutate(n_required = map2(d_health_expenditures, power,
                           ~ {pwr.t.test(d = .x / sumstats$sd_health,
                                         sig.level = 0.05, power = .y)$n}) %>%
           unlist() %>%
           ceiling())

# ---- Chapter 8 Design and Sampling
power_calc_health %>%
  filter(power == 0.9) %>%
  mutate(mde = gsub("-", "$", d_health_expenditures)) %>%
  select(mde, power, n_required) %>%
  kable(align = "c", 
        col.names = c("Minimum Detectable Effect", "Power", 
                      "Sample Required per Group"),
        caption = "Evaluating HISP+: Sample Size Required to Detect Various Minimum Detectable Effects, Power = 0.9") %>%
  kable_styling(full_width = TRUE)

# ---- Chapter 8 Design and Sampling
power_calc_health %>%
  filter(power == 0.8) %>%
  mutate(mde = gsub("-", "$", d_health_expenditures)) %>%
  select(mde, power, n_required) %>%
  kable(align = "c", 
        col.names = c("Minimum Detectable Effect", "Power", 
                      "Sample Required per Group"),
        caption = "Evaluating HISP+: Sample Size Required to Detect Various Minimum Detectable Effects, Power = 0.8") %>%
  kable_styling(full_width = TRUE)

# ---- Chapter 8 Design and Sampling
power_calc_hospital <- tibble(d_hospital = rep(c(-.01,-.02, -.03),2),
                              power = rep(c(0.8, 0.9), each = 3)) %>% 
  mutate(n_required = map2(d_hospital, power,
                           ~ {pwr.t.test(d = .x / sumstats$sd_hospital,
                                         sig.level = 0.05, power = .y)$n}) %>%
           unlist() %>%
           ceiling ())

# ---- Chapter 8 Design and Sampling
power_calc_hospital %>%
  filter(power == 0.8) %>%
  mutate(mde = gsub("-", "", d_hospital * 100)) %>%
  select(mde, power, n_required) %>%
  kable(align = "c", 
        col.names = c("Minimum Detectable Effect (%)", "Power", 
                      "Sample Required per Group"),
        caption = "Evaluating HISP+: Sample Size Required to Detect Various Minimum Desired Effects (Increase in Hospitalization Rate)") %>%
  kable_styling(full_width = TRUE)

# ---- 8.1 Power Calculations with Clusters
# intraclass correlation, for cluster calculations
df_elig_t1r1 <- df_elig %>%
  filter(round == 1 & treatment_locality == 1) %>%
  select(health_expenditures, locality_identifier)

icc_est <- clus.rho(df_elig_t1r1$health_expenditures, 
                df_elig_t1r1$locality_identifier, 
                type = 3)$icc
icc_est

# ---- 8.1 Power Calculations with Clusters
# calculating all at once
power_clstr_calc_health <- tibble(d_health_expenditures = -1:-3) %>%
  mutate(n_required = map(d_health_expenditures,
                           ~ {crtpwr.2mean(d = .x, m = 50,
                                           alpha = 0.05, power = 0.8,
                                           cv = 0, icc = icc_est,
                                           varw = sumstats$sd_health^2)}) %>%
           unlist() %>%
           ceiling())

# ---- 8.1 Power Calculations with Clusters
power_clstr_calc_health %>%
  mutate(mde = gsub("-", "$", d_health_expenditures),
         total_clusters = 50 * 2,
         total_sample = total_clusters * n_required) %>%
  select(mde, total_clusters, n_required, total_sample) %>%
  kable(col.names = c("Minimum Detectable Effect", "Number of Clusters", 
                      "Units per Cluster", "Total Observations"),
        align = "c") %>%
  kable_styling(full_width = TRUE)

# ---- 8.1 Power Calculations with Clusters
# calculating all at once
power_clstr_n_calc_health <- tibble(n_clusters = c(15, 29, 40.5, 45, 60)) %>%
  mutate(n_required = map(n_clusters,
                           ~ {crtpwr.2mean(m = .x, d = 2,
                                           alpha = 0.05, power = 0.8,
                                           cv = 0, icc = icc_est,
                                           varw = sumstats$sd_health^2)}) %>%
           unlist() %>%
           ceiling())

# ---- 8.1 Power Calculations with Clusters
power_clstr_n_calc_health %>%
  mutate(mde = "$2",
         # multiply clusters by 2, as power calculator works with number of
         # clusters per group (not total number of clusters)
         total_clusters = 2 * n_clusters, 
         total_sample = total_clusters * n_required) %>%
  select(mde, total_clusters, n_required, total_sample) %>%
  kable(col.names = c("Minimum Detectable Effect", "Number of Clusters", 
                      "Units per Cluster", "Total Observations"),
        align = "c") %>%
  kable_styling(full_width = TRUE)
