* de Chaisemartin and D'Haultfoeuille, Chapter 5 with Gentzkow, Shapiro and
* Sinkinson (2011): the number of daily newspapers and presidential turnout in
* US counties, a design with a non-binary treatment and variation in timing.
* The authors' Solutions/Gentzkow et al 2011/solution.do, "Chapter 5", with
* every number exported.
clear all
do dd_setup.do
parity_open ch05

use "$dd/gentzkowetal_didtextbook.dta", clear

*** 1. TWFE Regression
areg prestout i.year numdailies, absorb(cnty90) cluster(cnty90)
pvars ex5_1_twfe numdailies
twowayfeweights prestout cnty90 year numdailies, type(feTR)
ptwfw ex5_1_weights

*** 2. TWFE with state-specific trends
qui tab styr, gen(styr)
qui areg prestout i.year i.styr numdailies, absorb(cnty90) cluster(cnty90)
pvars ex5_2_twfe_trends numdailies
twowayfeweights prestout cnty90 year numdailies, type(feTR) controls(styr1-styr683)
ptwfw ex5_2_weights

*** 3. FD Regression with state-specific trends
areg changeprestout changedailies, absorb(styr) cluster(cnty90)
pvars ex5_3_fd changedailies
twowayfeweights changeprestout cnty90 year changedailies numdailies, type(fdTR) controls(styr1-styr683)
ptwfw ex5_3_weights
* Assessing if weights correlated with year variable
twowayfeweights changeprestout cnty90 year changedailies numdailies, type(fdTR) controls(styr1-styr683) test_random_weights(year)
ptwfw ex5_3_weights_year

parity_close
