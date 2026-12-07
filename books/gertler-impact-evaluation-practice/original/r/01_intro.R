# ---- Chapter 1 Introduction
# Loading of packages, data, and seed setting here
library(broom)
library(clusterPower)
library(estimatr)
library(fishmethods)
library(haven)
library(kableExtra)
library(MatchIt)
library(modelsummary)
library(pwr)
library(rddensity)
library(skimr)
library(texreg)
library(tidyverse)


df <- read_dta("./data/evaluation.dta")
vars <- read_csv("./data/variable_desc.csv")

theme_set(ggpubr::theme_pubclean())

# subset data to only "eligible" units
df_elig <- df %>%
  filter(eligible == 1)
