# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
data <- read.csv2("data/Porter_Serra_2020.csv")

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
data$ACumGPA <- as.numeric(data$ACumGPA)
data$gradePrinciples <- as.numeric(data$gradePrinciples)
library(lfe)
LPM <- felm(data = data, subset = (female == 1),
          formula = econmajor ~ yr_2016 + treatment_class + treat2016 +
            female_prof + instate + freshman + american + ACumGPA +
            gradePrinciples + small_class | 0 | 0 | class_fe2)
summary(LPM)

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
beta3_hat    <- LPM$coefficients["treat2016",]
se_beta3_hat <- as.numeric(LPM$cse["treat2016"])
t_beta3_hat  <- as.numeric(LPM$ctval["treat2016"])
eps_hat      <- LPM$residuals

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
LPM_r <- felm(data = data, subset = (female == 1),
              formula = econmajor ~ yr_2016 + treatment_class +
                female_prof + instate + freshman + american + ACumGPA +
                gradePrinciples + small_class | 0 | 0 | class_fe2)
eps_tilde <- LPM_r$residuals

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
B = 999
WildClusterBootstrap <- data.frame(beta3 = rep(NA, B),
                                   se_beta3 = rep(NA, B),
                                   t_stat = rep(NA, B))
library(dplyr)
bsample <- data |> filter(female == 1) |>
       select(econmajor, yr_2016, treatment_class, treat2016, 
                  female_prof, instate, freshman, american, ACumGPA, 
              gradePrinciples, small_class, class_fe2)
bsample$eps_tilde = as.numeric(eps_tilde)

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
clusters <- data.frame(class_fe2 = unique(data$class_fe2),
                       ag = sample(c(-1,1), size = 12, replace = T))
print(clusters)

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
bsample <- bsample |> left_join(clusters, by = "class_fe2")

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
bsample <- bsample |> mutate(berrors = eps_tilde * ag)

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
bsample <- bsample |> 
  mutate(beconmajor = LPM_r$beta["(Intercept)",] +
           LPM_r$beta["yr_2016",] * yr_2016 +
           LPM_r$beta["treatment_class",] * treatment_class +
           LPM_r$beta["female_prof",] * female_prof +
           LPM_r$beta["instate",] * instate +
           LPM_r$beta["freshman",] * freshman +
           LPM_r$beta["american",] * american +
           LPM_r$beta["ACumGPA",] * ACumGPA +
           LPM_r$beta["gradePrinciples",] * gradePrinciples +
           LPM_r$beta["small_class",] * small_class +
           berrors)

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
LPM_b <- felm(data = bsample,
              formula = beconmajor ~ yr_2016 + treatment_class +
                treat2016 + female_prof + instate + freshman +
              american + ACumGPA + gradePrinciples + 
              small_class | 0 | 0 | class_fe2)
summary(LPM_b)

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
WildClusterBootstrap$beta3[1]    <- LPM_b$beta["treat2016",]
WildClusterBootstrap$se_beta3[1] <- LPM_b$cse["treat2016"]
WildClusterBootstrap$t_stat[1]   <- LPM_b$ctval["treat2016"]

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
for (b in 2:B) {
  # Erase from common data frame the data of previous replication
  bsample <- bsample |> select(-c(ag, berrors, beconmajor))
  # Add new replication data
  clusters <- data.frame(class_fe2 = unique(data$class_fe2),
                       ag = sample(c(-1,1), size = 12, replace = T))
  bsample <- bsample |> left_join(clusters, by = "class_fe2") |>
    mutate(berrors = eps_tilde * ag) |> 
  mutate(beconmajor = LPM_r$beta["(Intercept)",] +
           LPM_r$beta["yr_2016",] * yr_2016 +
           LPM_r$beta["treatment_class",] * treatment_class +
           LPM_r$beta["female_prof",] * female_prof +
           LPM_r$beta["instate",] * instate +
           LPM_r$beta["freshman",] * freshman +
           LPM_r$beta["american",] * american +
           LPM_r$beta["ACumGPA",] * ACumGPA +
           LPM_r$beta["gradePrinciples",] * gradePrinciples +
           LPM_r$beta["small_class",] * small_class +
           berrors)
  # Estimate artificial model
  LPM_b <- felm(data = bsample,
                formula = beconmajor ~ yr_2016 + treatment_class +
                treat2016 + female_prof + instate + freshman +
                american + ACumGPA + gradePrinciples + 
                small_class | 0 | 0 | class_fe2)
  # Store values
  WildClusterBootstrap$beta3[b]    <- LPM_b$beta["treat2016",]
  WildClusterBootstrap$se_beta3[b] <- LPM_b$cse["treat2016"]
  WildClusterBootstrap$t_stat[b]   <- LPM_b$ctval["treat2016"]
}

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
hist(WildClusterBootstrap$t_stat, breaks=20, xlab='Bootstrap t-statistics',
     main=NULL)

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
pval <- mean(abs(WildClusterBootstrap$t_stat) > 
               abs(t_beta3_hat))
paste0("The p-value is: ", round(pval, 3))

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
library(fwildclusterboot)
boot <- boottest(object = LPM,
                 B = 999,
                 param = "treat2016",
                 clustid = "class_fe2")
paste0("The p-value with the user-written function is: ",
       round(boot$p_val, 3))

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
paste0("The confidence interval is: [", 
       round(boot$conf_int[1], 3),
       ",", round(boot$conf_int[2], 3), "].")

# ---- Code Call-out 4.1: Wild cluster bootstrap implementation
library(ClusterBootstrap)
set.seed(121316)
boot2 <- clusbootglm(model = econmajor ~ yr_2016 + treatment_class +
                     treat2016 + female_prof + instate + freshman +
                     american + ACumGPA + gradePrinciples +
                     small_class, data = data[data$female == 1,],
                     clusterid = class_fe2,
                     B = 1000)
boot2$percentile.interval

# ---- Code call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decompositions
Data <- data.frame(unit = ceiling(1:30/10), year = rep(2000:2009, 3))
head(Data)

# ---- Code call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decompositions
Data$treat <- ifelse(Data$unit == 2, 2006, ifelse(Data$unit == 3, 2003, 0))
Data$time  <- ifelse(Data$treat == 0, 0, Data$year - Data$treat)
Data$post  <- ifelse(Data$time >= 0 & Data$treat != 0, 1, 0)

# ---- Code call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decompositions
Data$y1 <- 2 + (Data$year - 2000) * 0.2 + 1 * Data$unit + 1 * Data$post * Data$unit + 
  0 * Data$post * Data$unit * (Data$time)

# ---- Code call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decompositions
Data$y2 <- 2 + (Data$year - 2000) * 0.2 + 1 * Data$unit + 1 * Data$post * Data$unit +
  0.45 * Data$post * Data$unit * (Data$time)

# ---- Code call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decompositions
library(ggplot2)
library(ggpubr)
p1 <- ggplot(data = Data, aes(x = year, y = y1, color = as.factor(unit))) +
  geom_line(linetype = 1, linewidth = 0.5) +
  geom_point(aes(shape = as.factor(unit)), size = 2) +
  scale_shape_manual(values = c(1, 16, 12)) +
  scale_color_manual(values = c("black", "black", "black")) +
  labs(x = "Time", y = "Outcome Variable") +
  scale_x_continuous(breaks = seq(from = 2000, to = 2009, by = 2)) +
  scale_y_continuous(breaks = seq(from = 0, to = 12, by = 2),
                     labels = seq(from = 0, to = 12, by = 2),
                     limits = c(0,12)) +
  geom_vline(xintercept = 2002, color = "red", linetype = 2) +
  geom_vline(xintercept = 2005, color = "red", linetype = 2) +
  theme(legend.position = "none")
t1 <- ggplot() + geom_text(aes(x = 0, y = 0, label = "(a) Simple Decomposition")) +
  theme_void()
p2 <- ggplot(data = Data, aes(x = year, y = y2, color = as.factor(unit))) +
  geom_line(linetype = 1, linewidth = 0.5) +
  geom_point(aes(shape = as.factor(unit)), size = 2) +
  scale_shape_manual(values = c(1, 16, 12)) +
  scale_color_manual(values = c("black", "black", "black")) +
  labs(x = "Time", y = "Outcome Variable") +
  scale_x_continuous(breaks = seq(from = 2000, to = 2009, by = 2)) +
  scale_y_continuous(breaks = seq(from = 0, to = 20, by = 5),
                     labels = seq(from = 0, to = 20, by = 5),
                     limits = c(0,20)) +
  geom_vline(xintercept = 2002, color = "red", linetype = 2) +
  geom_vline(xintercept = 2005, color = "red", linetype = 2) +
  theme(legend.position = "none")
t2 <- ggplot() + geom_text(aes(x = 0, y = 0, label = "(b) Decomposition with trends")) +
  theme_void()
ggarrange(plotlist = list(p1, p2, t1, t2), ncol = 2, nrow = 2, heights = c(0.9, 0.1))

# ---- The Two-way Fixed Effect Estimator
case1 <- lm(data = Data,
            formula = y1 ~ factor(unit) + factor(year) + post)
paste0("The parameter estimates by two-way fixed effects regression for the ",
       "case 1 is: ", case1$coefficients["post"])

# ---- The Two-way Fixed Effect Estimator
case2 <- lm(data = Data,
            formula = y2 ~ factor(unit) + factor(year) + post)
paste0("The parameter estimates by two-way fixed effects regression for the ",
       "case 2 is: ", case2$coefficients["post"])

# ---- (a) Simple Decomposition
library(dplyr)
p1 <- ggplot(data = Data, aes(x = year, y = y1, color = as.factor(unit))) +
  geom_line(linetype = 1, linewidth = 0.5, aes(alpha = as.factor(unit))) +
  geom_point(aes(shape = as.factor(unit), alpha = as.factor(unit)), size = 2) +
  scale_alpha_manual(values = c(1,0.1,1)) +
  scale_shape_manual(values = c(1, 16, 12)) +
  scale_color_manual(values = c("black", "black", "black")) +
  labs(x = "Time", y = "Outcome Variable") +
  scale_x_continuous(breaks = seq(from = 2000, to = 2009, by = 2)) +
  scale_y_continuous(breaks = seq(from = 0, to = 12, by = 2),
                     labels = seq(from = 0, to = 12, by = 2),
                     limits = c(0,12)) +
  geom_vline(xintercept = 2002, color = "red", linetype = 2) +
  geom_vline(xintercept = 2005, color = "red", linetype = 2) +
  theme(legend.position = "none")
p2 <- ggplot(data = Data, aes(x = year, y = y1, color = as.factor(unit))) +
  geom_line(linetype = 1, linewidth = 0.5, aes(alpha = as.factor(unit))) +
  geom_point(aes(shape = as.factor(unit), alpha = as.factor(unit)), size = 2) +
  scale_alpha_manual(values = c(1,1,0.1)) +
  scale_shape_manual(values = c(1, 16, 12)) +
  scale_color_manual(values = c("black", "black", "black")) +
  labs(x = "Time", y = "Outcome Variable") +
  scale_x_continuous(breaks = seq(from = 2000, to = 2009, by = 2)) +
  scale_y_continuous(breaks = seq(from = 0, to = 12, by = 2),
                     labels = seq(from = 0, to = 12, by = 2),
                     limits = c(0,12)) +
  geom_vline(xintercept = 2002, color = "red", linetype = 2) +
  geom_vline(xintercept = 2005, color = "red", linetype = 2) +
  theme(legend.position = "none")
p3 <- Data %>% filter(year < 2006) %>%
  ggplot(aes(x = year, y = y1, color = as.factor(unit))) +
  geom_line(linetype = 1, linewidth = 0.5, aes(alpha = as.factor(unit))) +
  geom_point(aes(shape = as.factor(unit), alpha = as.factor(unit)), size = 2) +
  scale_alpha_manual(values = c(0.1,1,1)) +
  scale_shape_manual(values = c(1, 16, 12)) +
  scale_color_manual(values = c("black", "black", "black")) +
  labs(x = "Time", y = "Outcome Variable") +
  scale_x_continuous(breaks = seq(from = 2000, to = 2009, by = 2),
                     limits = c(2000,2009)) +
  scale_y_continuous(breaks = seq(from = 0, to = 12, by = 2),
                     labels = seq(from = 0, to = 12, by = 2),
                     limits = c(0,12)) +
  geom_vline(xintercept = 2002, color = "red", linetype = 2) +
  geom_vline(xintercept = 2005, color = "red", linetype = 2) +
  theme(legend.position = "none")
p4 <- Data %>% filter(year >= 2003) %>%
  ggplot(aes(x = year, y = y1, color = as.factor(unit))) +
  geom_line(linetype = 1, linewidth = 0.5, aes(alpha = as.factor(unit))) +
  geom_point(aes(shape = as.factor(unit), alpha = as.factor(unit)), size = 2) +
  scale_alpha_manual(values = c(0.1,1,1)) +
  scale_shape_manual(values = c(1, 16, 12)) +
  scale_color_manual(values = c("black", "black", "black")) +
  labs(x = "Time", y = "Outcome Variable") +
  scale_x_continuous(breaks = seq(from = 2000, to = 2009, by = 2),
                     limits = c(2000,2009)) +
  scale_y_continuous(breaks = seq(from = 0, to = 12, by = 2),
                     labels = seq(from = 0, to = 12, by = 2),
                     limits = c(0,12)) +
  geom_vline(xintercept = 2002, color = "red", linetype = 2) +
  geom_vline(xintercept = 2005, color = "red", linetype = 2) +
  theme(legend.position = "none")
t1 <- ggplot() + 
  geom_text(aes(x = 0, y = 0, label = "A. Early Group v/s Untreated Group"), size = 3) +
  theme_void()
t2 <- ggplot() + 
  geom_text(aes(x = 0, y = 0, label = "B. Later Group v/s Untreated Group"), size = 3) +
  theme_void()
t3 <- ggplot() + 
  geom_text(aes(x = 0, y = 0, label = "C. Early Group v/s Later Group Before 2006"), 
            size = 3) +
  theme_void()
t4 <- ggplot() + 
  geom_text(aes(x = 0, y = 0, label = "D. Early Group v/s Later Group After 2003"), 
            size = 3) +
  theme_void()
ggarrange(plotlist = list(t1, t2, p1, p2, t3, t4, p3, p4), ncol = 2, nrow = 4, 
          heights = c(0.1, 0.4, 0.1, 0.4))

# ---- A. Early Group v/s Untreated Group
(mean(Data$y1[Data$unit == 3 & Data$post == 1]) -
   mean(Data$y1[Data$unit == 3 & Data$post == 0])) -
  (mean(Data$y1[Data$unit == 1 & Data$year >= 2003]) -
     mean(Data$y1[Data$unit == 1 & Data$year < 2003]))

# ---- A. Early Group v/s Untreated Group
summary(lm(y1 ~ factor(year >= 2003) + factor(unit) + factor(year >= 2003):factor(unit), 
           data = Data, subset = (unit != 2)))

# ---- A. Early Group v/s Untreated Group
summary(lm(y1 ~ post + factor(year) + factor(unit), data = Data, subset = (unit != 2)))

# ---- A. Early Group v/s Untreated Group
bku <- lm(y1 ~ post + factor(year) + factor(unit), data = Data,
          subset = (unit != 2))$coefficient["post"]

# ---- B. Later Group v/s Untreated Group
blu <- lm(y1 ~ post + factor(year) + factor(unit), data = Data, 
   subset = (unit != 3))$coefficient["post"]
blu

# ---- B. Later Group v/s Untreated Group
(mean(Data$y1[Data$unit == 2 & Data$post == 1]) -
   mean(Data$y1[Data$unit == 2 & Data$post == 0])) -
  (mean(Data$y1[Data$unit == 1 & Data$year >= 2006]) -
     mean(Data$y1[Data$unit == 1 & Data$year < 2006]))

# ---- B. Later Group v/s Untreated Group
summary(lm(y1 ~ factor(year >= 2006) + factor(unit) + factor(year >= 2006):factor(unit), 
           data = Data, subset = (unit != 3)))

# ---- C. Early Group v/s Later Group Before 2006
bklk <- lm(y1 ~ post + factor(year) + factor(unit), data = Data,
   subset = (unit != 1 & year < 2006))$coefficient["post"]
bklk

# ---- C. Early Group v/s Later Group Before 2006
(mean(Data$y1[Data$unit == 3 & (Data$year >= 2003 & Data$year < 2006)]) -
   mean(Data$y1[Data$unit == 3 & Data$year < 2003])) -
  (mean(Data$y1[Data$unit == 2 & (Data$year >= 2003 & Data$year < 2006)]) -
     mean(Data$y1[Data$unit == 2 & Data$year < 2003]))

# ---- C. Early Group v/s Later Group Before 2006
summary(lm(y1 ~ factor(year >= 2003) + factor(unit) + factor(year >= 2003):factor(unit), 
           data = Data, subset = (unit != 1 & year < 2006)))

# ---- D. Early Group v/s Later Group After 2003
bkll <- lm(y1 ~ post + factor(year) + factor(unit), data = Data,
   subset = (unit != 1 & year > 2002))$coefficient["post"]
bkll

# ---- D. Early Group v/s Later Group After 2003
(mean(Data$y1[Data$unit == 2 & Data$year > 2005]) -
   mean(Data$y1[Data$unit == 2 & (Data$year >= 2003 & Data$year < 2006)])) -
  (mean(Data$y1[Data$unit == 3 & Data$year > 2005]) -
     mean(Data$y1[Data$unit == 3 & (Data$year >= 2003 & Data$year < 2006)]))

# ---- D. Early Group v/s Later Group After 2003
summary(lm(y1 ~ factor(year >= 2006) + factor(unit) + factor(year >= 2006):factor(unit==2), 
           data = Data, subset = (unit != 1 & year > 2002)))

# ---- Weights
nk = 1/3
nl = 1/3
nu = 1/3

# ---- Weights
Dk = mean(Data$post[Data$unit==3])
Dl = mean(Data$post[Data$unit==2])

# ---- Weights
VkU = 0.5*0.5*(Dk)*(1-Dk)
VlU = 0.5*0.5*(Dl)*(1-Dl) 
Vklk = 0.5*0.5*((Dk-Dl)/(1-Dl))*((1-Dk)/(1-Dl))
Vkll = 0.5*0.5*(Dl/Dk)*((Dk-Dl)/(Dk))
VD   = sum(lm(post ~ factor(unit) + factor(year), 
              data = Data)$residuals^2)/30

# ---- Weights
wkU = ((nk + nu)^2*VkU)/VD
wkU

# ---- Weights
wlU = ((nl + nu)^2*VlU)/VD
wlU

# ---- Weights
wklk = (((nk + nl)*(1-Dl))^2*Vklk)/VD
wklk

# ---- Weights
wkll = (((nk + nl)*Dk)^2*Vkll)/VD
wkll

# ---- Weights
tau = wkU * bku + wlU * blu + wklk * bklk + wkll * bkll
tau

# ---- (b) Decomposition with trends
p1 <- ggplot(data = Data, aes(x = year, y = y2, color = as.factor(unit))) +
  geom_line(linetype = 1, linewidth = 0.5, aes(alpha = as.factor(unit))) +
  geom_point(aes(shape = as.factor(unit), alpha = as.factor(unit)), size = 2) +
  scale_alpha_manual(values = c(1,0.1,1)) +
  scale_shape_manual(values = c(1, 16, 12)) +
  scale_color_manual(values = c("black", "black", "black")) +
  labs(x = "Time", y = "Outcome Variable") +
  scale_x_continuous(breaks = seq(from = 2000, to = 2009, by = 2)) +
  scale_y_continuous(breaks = seq(from = 0, to = 20, by = 5),
                     labels = seq(from = 0, to = 20, by = 5),
                     limits = c(0,20)) +
  geom_vline(xintercept = 2002, color = "red", linetype = 2) +
  geom_vline(xintercept = 2005, color = "red", linetype = 2) +
  theme(legend.position = "none")
p2 <- ggplot(data = Data, aes(x = year, y = y2, color = as.factor(unit))) +
  geom_line(linetype = 1, linewidth = 0.5, aes(alpha = as.factor(unit))) +
  geom_point(aes(shape = as.factor(unit), alpha = as.factor(unit)), size = 2) +
  scale_alpha_manual(values = c(1,1,0.1)) +
  scale_shape_manual(values = c(1, 16, 12)) +
  scale_color_manual(values = c("black", "black", "black")) +
  labs(x = "Time", y = "Outcome Variable") +
  scale_x_continuous(breaks = seq(from = 2000, to = 2009, by = 2)) +
  scale_y_continuous(breaks = seq(from = 0, to = 20, by = 5),
                     labels = seq(from = 0, to = 20, by = 5),
                     limits = c(0,20)) +
  geom_vline(xintercept = 2002, color = "red", linetype = 2) +
  geom_vline(xintercept = 2005, color = "red", linetype = 2) +
  theme(legend.position = "none")
p3 <- Data %>% filter(year < 2006) %>%
  ggplot(aes(x = year, y = y2, color = as.factor(unit))) +
  geom_line(linetype = 1, linewidth = 0.5, aes(alpha = as.factor(unit))) +
  geom_point(aes(shape = as.factor(unit), alpha = as.factor(unit)), size = 2) +
  scale_alpha_manual(values = c(0.1,1,1)) +
  scale_shape_manual(values = c(1, 16, 12)) +
  scale_color_manual(values = c("black", "black", "black")) +
  labs(x = "Time", y = "Outcome Variable") +
  scale_x_continuous(breaks = seq(from = 2000, to = 2009, by = 2),
                     limits = c(2000,2009)) +
  scale_y_continuous(breaks = seq(from = 0, to = 20, by = 5),
                     labels = seq(from = 0, to = 20, by = 5),
                     limits = c(0,20)) +
  geom_vline(xintercept = 2002, color = "red", linetype = 2) +
  geom_vline(xintercept = 2005, color = "red", linetype = 2) +
  theme(legend.position = "none")
p4 <- Data %>% filter(year >= 2003) %>%
  ggplot(aes(x = year, y = y2, color = as.factor(unit))) +
  geom_line(linetype = 1, linewidth = 0.5, aes(alpha = as.factor(unit))) +
  geom_point(aes(shape = as.factor(unit), alpha = as.factor(unit)), size = 2) +
  scale_alpha_manual(values = c(0.1,1,1)) +
  scale_shape_manual(values = c(1, 16, 12)) +
  scale_color_manual(values = c("black", "black", "black")) +
  labs(x = "Time", y = "Outcome Variable") +
  scale_x_continuous(breaks = seq(from = 2000, to = 2009, by = 2),
                     limits = c(2000,2009)) +
  scale_y_continuous(breaks = seq(from = 0, to = 20, by = 5),
                     labels = seq(from = 0, to = 20, by = 5),
                     limits = c(0,20)) +
  geom_vline(xintercept = 2002, color = "red", linetype = 2) +
  geom_vline(xintercept = 2005, color = "red", linetype = 2) +
  theme(legend.position = "none")
t1 <- ggplot() + 
  geom_text(aes(x = 0, y = 0, label = "A. Early Group v/s Untreated Group"), size = 3) +
  theme_void()
t2 <- ggplot() + 
  geom_text(aes(x = 0, y = 0, label = "B. Later Group v/s Untreated Group"), size = 3) +
  theme_void()
t3 <- ggplot() + 
  geom_text(aes(x = 0, y = 0, label = "C. Early Group v/s Later Group Before 2006"), 
            size = 3) +
  theme_void()
t4 <- ggplot() + 
  geom_text(aes(x = 0, y = 0, label = "D. Early Group v/s Later Group After 2003"), 
            size = 3) +
  theme_void()
ggarrange(plotlist = list(t1, t2, p1, p2, t3, t4, p3, p4), ncol = 2, nrow = 4, 
          heights = c(0.1, 0.4, 0.1, 0.4))

# ---- (b) Decomposition with trends
# 2X2 DD Regressions
A <- lm(y2 ~ post + factor(year) + factor(unit), data = Data, subset=(unit!=2))
B <- lm(y2 ~ post + factor(year) + factor(unit), data = Data, subset=(unit!=3))
C <- lm(y2 ~ post + factor(year) + factor(unit), data = Data, subset=(unit!=1 & year<2006))
D <- lm(y2 ~ post + factor(year) + factor(unit), data = Data, subset=(unit!=1 & year>2002))
# 2x2 Betas
bkUk <- A$coefficient["post"]
bkUl <- B$coefficient["post"]
bklk <- C$coefficient["post"]
bkll <- D$coefficient["post"]
bkll

# ---- (b) Decomposition with trends
# Share of time treated
Dk = mean(Data$post[Data$unit==3])
Dl = mean(Data$post[Data$unit==2])
# How much treatment varies
VkUk = 0.5*0.5*(Dk)*(1-Dk)
VkUl = 0.5*0.5*(Dl)*(1-Dl) 
Vklk = 0.5*0.5*((Dk-Dl)/(1-Dl))*((1-Dk)/(1-Dl))
Vkll = 0.5*0.5*(Dl/Dk)*((Dk-Dl)/(Dk))
VD <- sum(lm(post ~ factor(unit) + factor(year), data = Data)$residuals^2/30)
# Share of sample
nk   = 1/3
nl   = 1/3
nu   = 1/3
# Weights
wkUk = ((nk + nu)^2*VkUk)/VD
wkUl = ((nl + nu)^2*VkUl)/VD
wklk = (((nk + nl)*(1-Dl))^2*Vklk)/VD
wkll = (((nk + nl)*Dk)^2*Vkll)/VD
# Tau
tau = bkUk*wkUk + bkUl*wkUl + bklk*wklk + bkll*wkll
tau

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
Data$y1_c <- 2 + (Data$year - 2000) * 0.2 + 1 * Data$unit + 0 * Data$post * Data$unit + 
  0 * Data$post * Data$unit * (Data$time)

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
p1 <- ggplot(data = subset(Data, unit==2), aes(x = year)) +
      geom_line(aes(y = y1), color = "blue", linewidth = 1.5) +
      geom_line(aes(y = y1_c), color = "red", linetype = "dashed", linewidth = 1.5) +
      labs(x = "Year", y = "Y") + 
  scale_x_continuous(breaks = seq(from = 2000, to = 2009, by = 2)) +
  annotate(geom = "text", x = 2008, y = 5, label = "Y(0)") +
  annotate(geom = "text", x = 2008, y = 7, label = "Y(1)")
t1 <- ggplot() + geom_text(aes(x = 0, y = 0, label = "(a) Unit 2 Outcome and Counterfactual")) +
  theme_void()
p2 <- ggplot(data = subset(Data, unit==3), aes(x = year)) +
      geom_line(aes(y = y1), color = "blue", linewidth = 1.5) +
      geom_line(aes(y = y1_c), color = "red", linetype = "dashed", linewidth = 1.5) +
      labs(x = "Year", y = "Y") +
  scale_x_continuous(breaks = seq(from = 2000, to = 2009, by = 2)) +
  annotate(geom = "text", x = 2008, y = 9, label = "Y(1)") +
  annotate(geom = "text", x = 2008, y = 6, label = "Y(0)")
t2 <- ggplot() + geom_text(aes(x = 0, y = 0, label = "(b) Unit 3 Outcome and Counterfactual")) +
  theme_void()
ggarrange(plotlist = list(p1, p2, t1, t2), ncol = 2, nrow = 2, heights = c(0.9, 0.1))

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
Data$Delta_st[Data$post == 1] = Data$y1[Data$post == 1] - Data$y1_c[Data$post == 1]
print(Data[Data$post==1, c("y1", "y1_c", "unit", "year", "Delta_st")])

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
auxreg <- lm(post ~ factor(unit) + factor(year), data = Data)
Data$eps_st = auxreg$residuals
Data$eps_st[Data$post != 1] = NA
Data$w_st = Data$eps_st / sum(Data$eps_st, na.rm = T)
print(round(Data[Data$post==1, c("y1", "y1_c", "unit", "year", "Delta_st","w_st")],digits=15))

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
print(paste0("de Chaisemartin and Xavier D'Haultfoeuille's decomposition ",
             "returns an estimates of: ", 
             sum(Data$Delta_st*Data$w_st, na.rm = T)))

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
Data$y2_c <- 2 + (Data$year - 2000) * 0.2 + 1 * Data$unit + 0 * Data$post * Data$unit + 
  0 * Data$post * Data$unit * (Data$time)
Data$Delta_st2[Data$post == 1] = Data$y2[Data$post == 1] - Data$y2_c[Data$post == 1]
print(round(Data[Data$post==1, c("y2", "y2_c", "unit", "year", "Delta_st2","w_st")],digits=15))

# ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
print(paste0("de Chaisemartin and Xavier D'Haultfoeuille's decomposition ",
             "returns an estimates of: ", 
             sum(Data$Delta_st2*Data$w_st, na.rm = T)))

# ---- Code call-out 4.3: Event study and Interaction-weighted Estimators
data <- read.csv(file = "data/Stevenson_Wolfers_2006.csv")
nrow(data)

# ---- Code call-out 4.3: Event study and Interaction-weighted Estimators
head(data)

# ---- Code call-out 4.3: Event study and Interaction-weighted Estimators
data$timeToTreat <- data$year - data$X_nfd
head(data[, c('year', 'X_nfd', 'timeToTreat')], 10)

# ---- Panel Event Study Model
unique(data$timeToTreat)

# ---- Panel Event Study Model
for (i in sort(unique(data$timeToTreat))) {
  if(is.na(i)){
    next
  } else if(i < 0){
    data[, paste0('Lead', abs(i))] <- ifelse((!is.na(data$timeToTreat)) & 
                                          (data$timeToTreat == i), 1, 0)
  } else{
    data[, paste0('Lag', i)] <- ifelse((!is.na(data$timeToTreat)) & 
                                          (data$timeToTreat == i), 1, 0)
  }
}

# ---- Panel Event Study Model
library(lfe)
EventStudy <- felm(data = data,
                   formula = asmrs ~ Lead21 + Lead20 + Lead19 + Lead18 + Lead17 + 
                   Lead16 + Lead15 + Lead14 + Lead13 + Lead12 + Lead11 + Lead10 + 
                   Lead9 + Lead8 + Lead7 + Lead6 + Lead5 + Lead4 + Lead3 + Lead2 +
                   Lag0 + Lag1 + Lag2 + Lag3 + Lag4 + Lag5 + Lag6 + Lag7 +
                   Lag8 + Lag9 + Lag10 + Lag11 + Lag12 + Lag13 + Lag14 + Lag15 +
                   Lag16 + Lag17 + Lag18 + Lag19 + Lag20 + Lag21 + Lag22 + Lag23 +
                   Lag24 + Lag25 + Lag26 + Lag27 + pcinc + asmrh + cases | 
                     year + stfips | 0 |stfips, cmethod = "reghdfe")
summary(EventStudy)

# ---- Panel Event Study Model
params <- summary(EventStudy)$coefficients
# Create df
plot_df <- data.frame(Time = -21:27, Estimate = NA, SE = NA)
# Assign values
plot_df[plot_df$Time < -1, c('Estimate', 'SE')] <- params[1:20, c('Estimate',
                                                                  'Cluster s.e.')]
plot_df[plot_df$Time > -1, c('Estimate', 'SE')] <- params[21:48, c('Estimate',
                                                                  'Cluster s.e.')]
plot_df[plot_df$Time == -1, c('Estimate', 'SE')] <- 0 
# Graph
library(ggplot2)
ggplot(data = plot_df) + geom_point(aes(x = Time, y = Estimate)) +
  geom_errorbar(aes(ymin = Estimate - 1.96 * SE, ymax = Estimate + 1.96 * SE, 
                    x = Time)) + 
  geom_hline(yintercept = 0, color = 'red') + geom_vline(xintercept = -1) +
  scale_x_continuous(limits = c(-21, 27), breaks = seq(-20, 25, 5)) +
  scale_y_continuous(limits = c(-40, 40), breaks = seq(-40, 40, 20)) +
  labs(x = 'Time To Treatment', y = 'Suicide per 1m Woman')

# ---- Interaction-weighted Estimator
for (i in sort(unique(data$X_nfd))) {
  data[, paste0('E_', i)] <- ifelse((!is.na(data$X_nfd))&(data$X_nfd == i), 1, 0)
}

# ---- Interaction-weighted Estimator
library(dplyr)

# Create matrices for timeToTreat and Cohort dummies
dummies_timeToTreat <- select(data, contains(c("Lead", "Lag")), -Lead1) %>% as.matrix()
dummies_Cohort <- select(data, contains("E_")) %>% as.matrix()

# Initialize dummies_CATT with the first cohort's interaction
dummies_CATT <- dummies_timeToTreat * dummies_Cohort[, 1]

# Loop through the rest of the cohorts and cbind the interaction results
for(i in 2:ncol(dummies_Cohort)) {
  dummies_CATT <- cbind(dummies_CATT, dummies_timeToTreat * dummies_Cohort[, i])
}

# Update column names of dummies_CATT
unique_groups <- sort(unique(data$X_nfd))
group_size <- ncol(dummies_timeToTreat)

for(aux in seq_along(unique_groups)) {
  g <- unique_groups[aux]
  col_indices <- (group_size * (aux - 1) + 1):(group_size * aux)
  colnames(dummies_CATT)[col_indices] <- paste0("E", g, "_", colnames(dummies_timeToTreat))
}

# ---- Interaction-weighted Estimator
dummies_CATT <- dummies_CATT[,colMeans(dummies_CATT) != 0]
ncol(dummies_CATT)

# ---- Interaction-weighted Estimator
CATT_el = felm(data = data, formula = asmrs ~ dummies_CATT + pcinc + asmrh + 
                 cases | year + stfips | 0 |
                 stfips, cmethod = "reghdfe")

# ---- Interaction-weighted Estimator
CATT_el$coefficients[1:10,]

# ---- Interaction-weighted Estimator
# Matrix to store delta_{e,l}
deltas <- matrix(data = NA, nrow = ncol(dummies_timeToTreat) + 1,
                 ncol = ncol(dummies_Cohort))
# Row and column names
rownames(deltas) <- c(paste0("Lead", 21:1), paste0("Lag", 0:27))
colnames(deltas) <- paste0("E", sort(unique(data$X_nfd)))

# Function to fetch coefficient safely
fetch_coefficient <- function(e, l) {
  if (l == -1) {
    return(0)
  } else if (l < -1) {
    Catt_searched <- paste0("dummies_CATTE", e, "_Lead", abs(l))
  } else {
    Catt_searched <- paste0("dummies_CATTE", e, "_Lag", l)
  }
  value <- tryCatch(
    CATT_el$coefficients[Catt_searched, 1],
    error = function(e) NA
  )
  return(value)
}

# Get unique cohorts and relative times
cohorts <- sort(unique(data$X_nfd))
relative_times <- -21:27

# Fill the deltas matrix
for (column in seq_along(cohorts)) {
   e <- cohorts[column]
   deltas[, column] <- sapply(relative_times, fetch_coefficient, e = e)
}

# Display the coefficients in a nice tabular output
library(kableExtra)
kbl(deltas, booktabs = T, digits = 2, linesep = "") %>% 
  kable_styling(font_size = 10, bootstrap_options = c("striped", "hover"), full_width = T)

# ---- Interaction-weighted Estimator
# Matrix to store results
w1 <- matrix(data = NA, ncol = ncol(dummies_Cohort), 
             nrow = ncol(dummies_timeToTreat)+1)
# Row and column names
rownames(w1) <- c(paste0("Lead", 21:1), paste0("Lag", 0:27))
colnames(w1) <- paste0("E", sort(unique(data$X_nfd)))
# Auxiliary column indicator
column <- 0
# For each cohort
for (e in sort(unique(data$X_nfd))) {
  # Add 1 to column indicator
  column = column + 1
  # Regress the cohort in indicated column on relative period dummies
  aux_model <- lm(dummies_Cohort[,column] ~ dummies_timeToTreat - 1)
  # Assign the estimated coefficients that are the weights
  w1[,column] <- c(aux_model$coefficients[1:20], 0, aux_model$coefficients[21:48])
  # Note those with 0 value really are relative periods for which the cohort doesn't
  # exist, so can be assignad as missing in order to follow Sun and Abraham Table 3
  w1[w1[,column] == 0,column] <- NA
}
# Now row 21 is the base period l = -1, replace it for 0s
w1[21,] <- 0
head(w1)

# ---- Interaction-weighted Estimator
ws <- w1
kbl(ws, booktabs = T, digits = 2, linesep = "") %>% 
  kable_styling(font_size = 10, bootstrap_options = c("striped", "hover"), full_width = T)

# ---- Interaction-weighted Estimator
delta_l = rowSums(deltas * ws, na.rm = T)
coefs <- cbind(delta_l, c(EventStudy$coefficients[1:20], 0,
                          EventStudy$coefficients[21:48]))
colnames(coefs) <- c("IW", "Event Study")
kbl(list(coefs[1:21,], coefs[22:49,]), booktabs = T, digits = 2, linesep = "") %>% 
  kable_styling(font_size = 10, bootstrap_options = c("striped", "hover"), full_width = T)

# ---- Interaction-weighted Estimator
data2 <- data |> mutate(X_nfd = ifelse(is.na(X_nfd), 5000, X_nfd)) 
library(fixest)
IW <- feols(data = data2,
            fml = asmrs ~ sunab(X_nfd, year) + pcinc + asmrh + 
              cases | stfips + year)
coefs <- cbind(c(summary(IW)$coeftable[1:20, "Estimate"], 0, 
                 summary(IW)$coeftable[21:48, "Estimate"]), coefs)
colnames(coefs)[1] <- "feols IW"
kbl(list(coefs[1:21,], coefs[22:49,]), booktabs = T, digits = 2, linesep = "") %>% 
  kable_styling(font_size = 10, bootstrap_options = c("striped", "hover"), full_width = T)

# ---- Interaction-weighted Estimator
# Create Cols for IW Estimates Information
plot_df <- plot_df |> mutate(IWEstimate = NA,
                             IWSE = NA)
# Assign IW Estimates Information
plot_df[1:20, c("IWEstimate", "IWSE")] <- IW$coeftable[1:20, c("Estimate",
                                                               "Std. Error")]
plot_df[21, c("IWEstimate", "IWSE")] <- 0
plot_df[22:49, c("IWEstimate", "IWSE")] <- IW$coeftable[21:48, c("Estimate",
                                                               "Std. Error")]
# Graph
ggplot(data = plot_df) + geom_point(aes(x = Time, y = Estimate)) +
  geom_errorbar(aes(ymin = Estimate - 1.96 * SE, ymax = Estimate + 1.96 * SE, 
                    x = Time)) + 
  geom_point(aes(x = Time, y = IWEstimate), color = "blue",
             position = position_nudge(x = 0.4)) +
  geom_errorbar(aes(ymin = IWEstimate - 1.96 * IWSE, 
                    ymax = IWEstimate + 1.96 * IWSE, 
                    x = Time), color = "blue", 
                position = position_nudge(x = 0.4)) + 
  geom_hline(yintercept = 0, color = 'red') + geom_vline(xintercept = -1) +
  scale_x_continuous(limits = c(-21, 28), breaks = seq(-20, 25, 5)) +
  scale_y_continuous(limits = c(-40, 40), breaks = seq(-40, 40, 20)) +
  labs(x = 'Time To Treatment', y = 'Suicide per 1m Woman')

# ---- Code Call-Out 4.3(b): Alternative time-varying treatment effects
data <- read.csv(file = "data/Stevenson_Wolfers_2006.csv")

# ---- Sun and Abraham (2021)’s Event Study Analogue
library(dplyr)
data <- data |> mutate(X_nfd2 = ifelse(is.na(X_nfd), 5000, X_nfd)) 
library(fixest)
SA <- feols(data = data,
            fml = asmrs ~ sunab(X_nfd2, year, bin.rel = c(-10:-21, 16:27))
            | stfips + year)

# ---- Sun and Abraham (2021)’s Event Study Analogue
# Extra SA coefficients, focusing on years of interest in table

coeftable <- summary(SA)$coeftable

SA_b <- c(coeftable[5:9,  "Estimate"],     # periods -6 to -2 (rows 5 to 9)
          0,                               # reference period -1
          coeftable[10:25, "Estimate"])    # lags 0 to 15 (rows 10 to 25)

SA_v <- c(coeftable[5:9,  "Std. Error"]^2,
          0,
          coeftable[10:25, "Std. Error"]^2)

# Join as df for later processing
SA_df <- data.frame(SA_b = SA_b, SA_v = SA_v)

# ---- Chaisemartin and D’Haultfœuille (2020)’s Event Study Analogue
library(polars)
library(DIDmultiplegtDYN)
dCDH <- did_multiplegt_dyn(df = data, outcome = "asmrs", group = "stfips", 
                           time = "year", treatment = "post", effects = 15, 
                           placebo = 6, cluster = "stfips", graph_off = T, 
                           dont_drop_larger_lower = T)

# ---- Chaisemartin and D’Haultfœuille (2020)’s Event Study Analogue
# Extract estimates and SEs for dCDH
dCDH_b <- c(rev(dCDH$results$Placebos[, "Estimate"]),  
            0,                                         
            dCDH$results$Effects[, "Estimate"])        
dCDH_v <- c(rev(dCDH$results$Placebos[, "SE"])^2,
            0,
            dCDH$results$Effects[, "SE"]^2)

dCDH_df <- data.frame(dCDH_b = dCDH_b, dCDH_v = dCDH_v)

# ---- Callaway and Sant’Anna (2021)’s Event Study Analogue
library(did)
data['X_nfd3'] = ifelse(is.na(data$X_nfd), 0, data$X_nfd)
CS = att_gt(yname = 'asmrs', tname = 'year', idname = 'stfips',
            gname = 'X_nfd3', xformla = ~ pcinc + asmrh + cases,
            data = data, control_group = 'notyettreated') |>
  aggte(type = 'dynamic', min_e = -6, max_e = 15, na.rm = T)

# ---- Callaway and Sant’Anna (2021)’s Event Study Analogue
CS_b <- CS$att.egt
CS_v <- CS$se.egt^2
CS_df <- data.frame(CS_b = CS_b, CS_v = CS_v)

# ---- Borusyak, Jaravel, and Spiess (2024)’s Event Study Analogue
library(didimputation)
BJS = did_imputation(data = data, yname = 'asmrs', gname = 'X_nfd',
                     tname = 'year', idname = 'stfips',
                     horizon = 0:15, pretrends = -10:-1)

# ---- Borusyak, Jaravel, and Spiess (2024)’s Event Study Analogue
BJS_sub <- BJS[BJS$term %in% as.character(c(-6:-2, 0:15)), ]
BJS_sub$term <- as.integer(BJS_sub$term)
BJS_sub <- BJS_sub[order(BJS_sub$term), ]

BJS_b <- c(BJS_sub$estimate[BJS_sub$term < 0],  
           0,                                   
           BJS_sub$estimate[BJS_sub$term >= 0]) 
BJS_v <- c(BJS_sub$std.error[BJS_sub$term < 0]^2,
           0,
           BJS_sub$std.error[BJS_sub$term >= 0]^2)

BJS_df <- data.frame(BJS_b = BJS_b, BJS_v = BJS_v)

# ---- Bringing things together and visualising all estimates
# Create data frame to store results
Estimates <- data.frame(Time = -6:15,
                        Estimate_SA   = SA_df$SA_b,     StdErr_SA   = sqrt(SA_df$SA_v),
                        Estimate_dCDH = dCDH_df$dCDH_b, StdErr_dCDH = sqrt(dCDH_df$dCDH_v),
                        Estimate_CS   = CS_df$CS_b,     StdErr_CS   = sqrt(CS_df$CS_v),
                        Estimate_BJS  = BJS_df$BJS_b,   StdErr_BJS  = sqrt(BJS_df$BJS_v))


# Reshape data and plot
library(tidyr)
library(ggplot2)
Estimates |>
  pivot_longer(cols = starts_with("Estimate"), names_to = "Estimator",
               values_to = "Estimate", names_prefix = "Estimate_") |>
  pivot_longer(cols = starts_with("StdErr"), names_to = "Estimator2",
               values_to = "StdErr", names_prefix = "StdErr_",
               names_repair = "minimal") |>
  filter(Estimator == Estimator2) |> 
  mutate(Time = case_when(Estimator == "dCDH" ~ Time - 0.2,
                          Estimator == "CS" ~ Time + 0.2,
                          Estimator == "BJS" ~ Time + 0.4,
                          .default = Time),
         Estimator = case_when(
           Estimator == "SA" ~ "Sun & Abraham",
           Estimator == "dCDH" ~ "de Chaisemartin & D'Haultfoeuille",
           Estimator == "CS" ~ "Callaway & Sant'Anna",
           Estimator == "BJS" ~ "Borusyak et al.")) |>
  select(-Estimator2) |>
  ggplot(aes(x = Time, shape = Estimator, colour = Estimator)) +
  geom_point(aes(y = Estimate)) +
  geom_errorbar(aes(ymin = Estimate - 1.96 * StdErr,
                    ymax = Estimate + 1.96 * StdErr)) +
  geom_hline(yintercept = 0, linetype = 'dashed') +
  geom_vline(xintercept = -1, color = 'red', linetype = 'dashed') +
  scale_colour_manual("", 
                      values = c(
                        "Sun & Abraham" = 'indianred3',
                        "de Chaisemartin & D'Haultfoeuille" = 'navy',
                        "Callaway & Sant'Anna" = 'forestgreen',
                        "Borusyak et al." = 'darkorange')) +
  scale_shape_manual("",
                     values = c(
                        "Sun & Abraham" = 21,
                        "de Chaisemartin & D'Haultfoeuille" = 23,
                        "Callaway & Sant'Anna" = 0,
                        "Borusyak et al." = 2)) +
  scale_x_continuous(breaks = seq(-10, 15, 5),
                     labels = seq(-10, 15, 5)) +
  labs(x = 'Time To Treatment', y = 'ATT',
       title = "Event Study estimators in Stevenson & Wolfers (2006)") +
  theme(legend.position = "bottom")

# ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
df <- read.csv("data/Abadie_et_al_2010.csv")
head(df)

# ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
library(Synth)
library(ggplot2)

DataPrep <- dataprep(
  foo = df,
  time.predictors.prior = 1970:1988,
  special.predictors = list(
    list("cigsale", 1970, "mean"),
    list("cigsale", 1971, "mean"),
    list("cigsale", 1972, "mean"),
    list("cigsale", 1973, "mean"),
    list("cigsale", 1974, "mean"),
    list("cigsale", 1975, "mean"),
    list("cigsale", 1976, "mean"),
    list("cigsale", 1977, "mean"),
    list("cigsale", 1978, "mean"),
    list("cigsale", 1979, "mean"),
    list("cigsale", 1980, "mean"),
    list("cigsale", 1981, "mean"),
    list("cigsale", 1982, "mean"),
    list("cigsale", 1983, "mean"),
    list("cigsale", 1984, "mean"),
    list("cigsale", 1985, "mean"),
    list("cigsale", 1986, "mean"),
    list("cigsale", 1987, "mean"),
    list("cigsale", 1988, "mean")),
  dependent = "cigsale",
  unit.variable = "state",
  unit.names.variable = "state_name",
  time.variable = "year",
  treatment.identifier = "California",
  controls.identifier = setdiff(unique(df$state_name), "California"),
  time.optimize.ssr = 1970:1988,
  time.plot = 1970:2000
)

# Fit synthetic control model
Synth <- synth(data.prep.obj = DataPrep, optimxmethod = "Nelder-Mead")

# ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
# Visualize the Synthetic Control
data.frame(Year = rep(1970:2000, 2), 
           state = c(rep("California", 31), rep("Synthetic", 31)),
           cigsale = c(DataPrep$Y1plot, 
                       DataPrep$Y0plot %*% Synth$solution.w)) |>
  ggplot(aes(x = Year, y = cigsale, linetype = state)) +
  geom_line(linewidth = 0.7) +
  scale_linetype_manual(values = c("California" = "solid",
                                   "Synthetic" = "dashed"),
                        name = NULL) +
  geom_vline(xintercept = 1989, linetype = "dashed", color = "blue",
             linewidth = 1) +
  scale_y_continuous(breaks = seq(50, 130, 10)) +
  scale_x_continuous(breaks = seq(1970, 2000, 5)) +
  theme(legend.position = c(0.8, 0.8),
        legend.background = element_rect(fill = "gray90"),
        legend.key = element_rect(fill = "gray90"))

# ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
library(dplyr)
Weights <- data.frame(state = c(1, 2, 4:39),
                      Weight = round(Synth$solution.w, 3))
df |> select(state, state_name) |> unique() |>
  right_join(Weights, by = "state")

# ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
library(synthdid)
df2 <- df |> 
  mutate(treatment = if_else(state_name == "California" &
                               year >= 1989, 1, 0)) |>
  select(state_name, year, cigsale, treatment) |>
  panel.matrices(unit = "state_name", time = "year",
                 outcome = "cigsale", treatment = "treatment")

# ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
res <- synthdid_estimate(Y = df2$Y, N0 = df2$N0, T0 = df2$T0)
summary(res)

# ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
se = sqrt(vcov(res, method = 'placebo'))
data.frame(ATT = res[1], StdErr = se,
           t = res[1] / se, 
           P = 2 * (1 - pnorm(abs(res[1] / se)))) |>
  rename(`Std. Err.` = "StdErr", `P>|t|` = "P")

# ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
synthdid_plot(estimates = res, se.method = "placebo")
synthdid_units_plot(estimates = res, se.method = "placebo")

# ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
res.sc <- sc_estimate(Y = df2$Y, N0 = df2$N0, T0 = df2$T0)
synthdid_plot(estimates = res.sc, se.method = "placebo")
synthdid_units_plot(estimates = res.sc, se.method = "placebo")

# ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
res.dd <- did_estimate(Y = df2$Y, N0 = df2$N0, T0 = df2$T0)
synthdid_plot(estimates = res.dd, se.method = "placebo")
synthdid_units_plot(estimates = res.dd, se.method = "placebo")
