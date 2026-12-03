# ---- Chapter 1 Introduction
rm(list=ls()) # Caution: this clears the Environment

# ---- Chapter 1 Introduction
library(bookdown)
library(PoEdata)
library(knitr)
library(xtable)
library(printr)
library(stargazer)
library(rmarkdown)

# ---- Chapter 1 Introduction
install.packages("devtools")
devtools::install_git(
  "https://github.com/ccolonescu/PoEdata")

# ---- 1.1 The RStudio Screen
knitr::include_graphics(
  "01-intro_files/RStudio_screen_1.PNG")

# ---- 1.2 How to Open a Data File
devtools::install_git(
  "https://github.com/ccolonescu/PoEdata")
library(PoEdata) # Makes datasets ready to use

# ---- 1.2 How to Open a Data File
library(PoEdata)
data("andy")  # makes the dataset "andy" ready to use
?andy         # shows information about the dataset

# Show head of dataset, with variables as column names:
head(andy) 

# Show a few rows in dataset:
some(andy)

# ---- 1.3 Creating Graphs
curve(x^1, from=-2, to=2, xlab="x", ylab="y = x" )
# Add another curve to the existing graph:
curve(x^2, add = TRUE) 
#plot(1:100, type='n')
curve(sqrt(x), from=0, to=100, xlab="x", ylab="y")

# ---- 1.3 Creating Graphs
plot(1:10, type="n") # creates an empty graph
# Add straight lines to graph:
abline(a=8, b=-0.5, h=3.5, v=4) 
curve(x^2, from=0, to=20)
abline(v=10)
