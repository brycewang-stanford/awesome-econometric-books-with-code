* Adams, Learning Microeconometrics with R -- Chapter 5, selection (ch05.do).
* The simulated draws are the ones ch05_selection.py writes to $adm/sim.
clear all
do adm_setup.do
parity_open ch05

* 5.2 censored data
import delimited "$adm/sim/ch05_tobit.csv", asdouble clear
gen double y = max(2 - 3*x + u, 0)
gen double pos = y > 0
regress y x
pex sec5_2_lm1
regress y x if x < 0.6
pex sec5_2_lm2
probit pos x
pex sec5_2_probit
tobit y x, ll(0)
pex sec5_2_tobit
pnum sec5_2_tobit_sigma sig_ml _b[/var(e.y)]^0.5

* 5.3 NLSY97, minimum wages
import delimited "$adm/NLSY97_min.csv", varnames(nonames) rowrange(2) asdouble clear
* v2 sex, v4 birth year, v6 race, v7 grade, v8 income, v9 hours
gen double wage = v8/v9 if v9 > 0 & v8 > 0 & !missing(v8, v9)
mata: st_numscalar("q90", rq7(select(st_data(., "wage"), st_data(., "wage") :< .), 0.9))
replace wage = . if !(wage < q90)
gen double lwage = cond(wage > 7.25, log(wage), 0) if !missing(wage)
gen double ed = v7 if v7 > 0 & v7 < 25
gen double exp = 2010 - v4 - ed - 6
gen double exp2 = exp^2/100
gen double female = v2 == 2
gen double black = v6 == 1
keep if !missing(lwage, wage, ed, exp, black, female)
gen double pos = lwage > 0
regress lwage ed exp exp2 female black
pex sec5_3_lm1
probit pos ed exp exp2 female black
pex sec5_3_probit
tobit lwage ed exp exp2 female black, ll(0)
pex sec5_3_tobit
pnum sec5_3_tobit_sigma sig_ml _b[/var(e.lwage)]^0.5

* 5.4 selection model simulation
import delimited "$adm/sim/ch05_heck.csv", asdouble clear
gen double sel = 4 - 5*z + u1 > 0
gen double y = cond(sel == 1, 6 - 3*x + u2, 0)
regress y x
pex sec5_4_lm1
regress y x if z < 0.6
pex sec5_4_lm2
probit sel z
pex sec5_4_probit
gen double yo = y if sel == 1
heckman yo x, select(sel = z)
pex sec5_4_heckman
pex sec5_4_heckman_select, eq(sel)
pnum sec5_4_heckman_aux rho_ml e(rho) sig_ml e(sigma)

* 5.5 gender wage gap, NLSY97 2007
import delimited "$adm/NLSY97_gender_book.csv", varnames(nonames) rowrange(2) clear
* v3 sex, v5 birth year, v7 race, v8 region, v9 degree, v10 marital status,
* v11 MSA, v12 children, v13 urban-rural, v14 income, v15 hours
destring v*, replace force
gen double wage = cond(v15 > 0, v14/v15, 0) if !missing(v15) & !(v15 > 0 & missing(v14))
gen double lwage = cond(wage > 1, log(wage), 0) if !missing(wage)
gen double fulltime = v15 > 1750 if !missing(v15)
gen double lpos = lwage > 0 if !missing(lwage)
* R's three-valued &: FALSE if either side is FALSE
gen double ft = cond(lpos == 0 | fulltime == 0, 0, cond(missing(lpos, fulltime), ., 1))
gen double lftwage = cond(ft == 1, lwage, 0) if !missing(ft)
gen double female = v3 == 2
gen double black = v7 == 1
gen double age = 2007 - v5
gen double age2 = age^2
gen double college = v9 >= 3 if !missing(v9)
gen double south = v8 == 3 if !missing(v8)
gen double urban = v13 == 1 if !missing(v13)
gen double msa = v11 > 1 & v11 < 5 if !missing(v11)
gen double married = v10 == 2 if !missing(v10)
gen double children = v12 > 0 if !missing(v12)
keep if !missing(black, lftwage, age, msa, urban, south, college, female, married, children)
gen double works = lftwage > 0
local xw age age2 black college south msa
regress lftwage `xw' if female == 0
pex sec5_5_lm1
regress lftwage `xw' if female == 1
pex sec5_5_lm2
regress lftwage female `xw'
pex sec5_5_lm3
regress works college if female == 1
pex sec5_5_glm1
regress works college south if female == 1
pex sec5_5_glm2
regress works college south married children if female == 1
pex sec5_5_glm3
quietly summarize lftwage
gen double lftwage_norm3 = cond(lftwage == 0, 0, (lftwage - r(mean))/r(sd))
gen double yo = lftwage_norm3 if works == 1
* rho is weakly identified here (se 0.39), and the default tolerances stop at 0.0707539
heckman yo `xw' if female == 1, select(works = college south married children) nrtolerance(1e-12) ltolerance(1e-14)
pex sec5_5_heckman
pex sec5_5_heckman_select, eq(works)
pnum sec5_5_heckman_aux rho_ml e(rho) sig_ml e(sigma)

* 5.6 back to school, NLSM
import delimited "$adm/nls.csv", asdouble clear
destring lwage76, replace force
keep if !missing(lwage76)
quietly summarize lwage76
gen double lwage76_norm = (lwage76 - r(mean))/r(sd)
gen double exp = age76 - ed76 - 6
gen double exp2 = exp^2/100
gen double college = ed76 > 12
gen double nocollege = 1 - college
local xs exp exp2 black reg76r smsa76r
local zs nearc4 momdad14 black smsa66r reg662 reg663 reg664 reg665 reg666 reg667 reg668 reg669
regress lwage76_norm `xs' if college == 1
pex sec5_6_lm1c
regress lwage76_norm `xs' if college == 0
pex sec5_6_lm1nc
probit college nearc4
pex sec5_6_glm1
probit college nearc4 momdad14
pex sec5_6_glm2
probit college nearc4 momdad14 black smsa66r
pex sec5_6_glm3
probit college `zs'
pex sec5_6_glm4
gen double yc = lwage76_norm if college == 1
gen double ync = lwage76_norm if college == 0
heckman yc `xs', select(college = `zs')
pex sec5_6_heckman_c
pex sec5_6_heckman_c_select, eq(college)
pnum sec5_6_heckman_c_aux rho_ml e(rho) sig_ml e(sigma)
matrix bc = e(b)
matrix bc = bc[1, 1..6]
heckman ync `xs', select(nocollege = `zs')
pex sec5_6_heckman_nc
pex sec5_6_heckman_nc_select, eq(nocollege)
pnum sec5_6_heckman_nc_aux rho_ml e(rho) sig_ml e(sigma)
matrix bn = e(b)
matrix d = bc - bn[1, 1..6]
gen double one = 1
mata: st_numscalar("eff", mean(st_data(., ("exp", "exp2", "black", "reg76r", "smsa76r", "one"))*st_matrix("d")')/4)
pnum sec5_6_effect per_year eff

parity_close
