* Wodtke and Zhou, Causal Mediation Analysis, Chapter 4 (exposure-induced
* confounding). Reference run for ch04_exposure_induced_confounding.py; the
* authors' programs are the .do files under original/code/ch4.
clear all
do cma_setup.do
parity_open ch04

* ---- Table 4.1: cell means (NLSY79) ----------------------------------------
use "$data/nlsy79BK_ed2.dta", clear
recode momedu (0/12=0) (13/20=1), gen(momcol)
recode faminc_adj_age3539 (0/49999.99=0) (50000/9999999=1), gen(incgt50k)
dropmiss cesd_age40 att22 ever_unemp_age3539 momcol incgt50k
egen std_cesd_age40 = std(cesd_age40)
forvalues c = 0/1 {
    forvalues d = 0/1 {
        forvalues i = 0/1 {
            forvalues l = 0/1 {
                quietly summarize std_cesd_age40 if momcol==`c' & att22==`d' & incgt50k==`i' & ever_unemp_age3539==`l'
                pnum ex4_1_cells y_c`c'd`d'i`i'l`l' r(mean) n_c`c'd`d'i`i'l`l' r(N)
            }
        }
    }
}

* ---- Figure 4.9: the models of the plough-use simulation -------------------
use "$data/plowUse.dta", clear
dropmiss women_politics plow ln_income agricultural_suitability tropical_climate large_animals rugged polity2_2000
replace plow = round(plow)
replace women_politics = women_politics/100
recode polity2_2000 (-10/-6=1) (-5/5=2) (6/10=3), gen(authGov)
global CP agricultural_suitability tropical_climate large_animals rugged
ologit authGov plow $CP
pex ex4_9_lmodel
forvalues k = 1/2 {
    file write pfile "ex4_9_lmodel,/cut`k'," %21.0g (_b[/cut`k']) "," %21.0g (_se[/cut`k']) _n
}
regress ln_income plow $CP
pex ex4_9_mmodel
gen double plow_x_ln_income = plow*ln_income
glm women_politics plow ln_income plow_x_ln_income authGov $CP, family(binomial) link(logit)
pex ex4_9_ymodel

parity_close
