* Wooldridge, Introductory Econometrics (7e), Chapter 9 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch09.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch09

* Example 9.1
bcuse crime1, clear nodesc
regress narr86 pcnv avgsen tottime ptime86 qemp86 inc86 black hispan
pex ex9_1_linear
regress narr86 pcnv pcnvsq avgsen tottime ptime86 pt86sq qemp86 inc86 inc86sq black hispan
pex ex9_1_quad
test pcnvsq pt86sq inc86sq
psc ex9_1_f r(F)

* Example 9.2: RESET with yhat^2 and yhat^3 (estat ovtest would add yhat^4)
bcuse hprice1, clear nodesc
regress price lotsize sqrft bdrms
pex ex9_2_level
predict yhat, xb
gen yhat2 = yhat^2
gen yhat3 = yhat^3
regress price lotsize sqrft bdrms yhat2 yhat3
test yhat2 yhat3
psc ex9_2_reset_level r(F)
drop yhat yhat2 yhat3

* logs in double precision (the stored lprice, llotsize, lsqrft are floats)
gen double lp  = ln(price)
gen double llot = ln(lotsize)
gen double lsq = ln(sqrft)
regress lp llot lsq bdrms
pex ex9_2_log
predict double yhat, xb
gen double yhat2 = yhat^2
gen double yhat3 = yhat^3
regress lp llot lsq bdrms yhat2 yhat3
test yhat2 yhat3
psc ex9_2_reset_log r(F)
drop yhat yhat2 yhat3

* Section 9.1: nonnested alternatives
regress price lotsize sqrft bdrms llotsize lsqrft
test llotsize lsqrft
psc sec9_1_encompass_logs r(F)
test lotsize sqrft
psc sec9_1_encompass_levels r(F)
regress price llotsize lsqrft bdrms
predict yhat2, xb
regress price lotsize sqrft bdrms yhat2
psc sec9_1_dm_t _b[yhat2]/_se[yhat2]

* Example 9.3
bcuse wage2, clear nodesc
regress lwage educ exper tenure married south urban black
pex ex9_3_noiq
regress lwage educ exper tenure married south urban black IQ
pex ex9_3_iq
gen educIQ = educ * IQ
regress lwage educ exper tenure married south urban black IQ educIQ
pex ex9_3_interact

* Example 9.4
bcuse crime2, clear nodesc
keep if year == 87
regress lcrmrte unem llawexpc
pex ex9_4_static
regress lcrmrte unem llawexpc lcrmrt_1
pex ex9_4_lagged

* Section 9.5: missing data
bcuse lawsch85, clear nodesc
regress lsalary LSAT GPA llibvol lcost rank
pex sec9_5_missing

* Example 9.8
bcuse rdchem, clear nodesc
regress rdintens sales profmarg
pex ex9_8_all
summarize sales, meanonly
local smax = r(max)
regress rdintens sales profmarg if sales < `smax'
pex ex9_8_drop

* Example 9.9: R&D intensity in logs
regress lrd lsales profmarg
pex ex9_9_all
test lsales = 1
psc ex9_9_unit r(F)
regress lrd lsales profmarg if sales < `smax'
pex ex9_9_drop

* Section 9.6: least absolute deviations
qreg rdintens sales profmarg
pex sec9_6_lad_all
qreg rdintens sales profmarg if sales < `smax'
pex sec9_6_lad_drop

* Example 9.10
bcuse infmrt, clear nodesc
keep if year == 1990
regress infmort lpcinc lphysic lpopul
pex ex9_10_all
regress infmort lpcinc lphysic lpopul if DC == 0
pex ex9_10_nodc

parity_close
