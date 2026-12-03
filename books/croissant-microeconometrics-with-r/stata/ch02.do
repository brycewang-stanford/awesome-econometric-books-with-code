* Croissant, Microeconometrics with R, Chapter 2 (ch02.do).
clear all
do mx_setup.do
parity_open ch02

use "$mx/price_time.dta", clear
rename (trafic_rail trafic_air price_rail price_air time_rail time_air) (qr qa pr pa tr ta)
gen sr = qr / (qr + qa)
gen h = (pa - pr) / ((tr - ta) / 60)
keep if sr < 0.75

* 2.1
regress sr h
pex ex2_1_lm
pnum ex2_1_sigma s e(rmse) df e(df_r) n e(N)
matrix V = e(V)
* lower triangle of [h, _cons] reordered as R's (Intercept, h)
pnum ex2_1_vcov v1 V[2,2] v2 V[1,2] v3 V[1,1]
quietly summarize h
scalar N = r(N)
scalar bx = r(mean)
scalar sx = sqrt(r(Var)*(N-1)/N)
scalar seps = e(rmse)
pnum ex2_1_byhand salpha sqrt(bx^2+sx^2)*seps/(sqrt(N)*sx) sbeta seps/(sqrt(N)*sx)

regress sr h, noconstant
pex ex2_1_noint
gen ratio = sr / h
quietly summarize ratio
scalar slope = r(mean)
gen r2 = (sr - slope*h)^2
gen ih2 = 1/h^2
gen h2 = h^2
quietly summarize r2
scalar se2 = sqrt(r(sum)/8)
quietly summarize ih2
scalar H = 9/r(sum)
quietly summarize h2
scalar A = r(sum)/9
pnum ex2_1_indslopes slope slope seps se2 H H A A sdtilde se2/sqrt(N)/sqrt(H)

* 2.3
regress sr h, level(90)
matrix T = r(table)
pnum ex2_3_confint lo_cons T[5,2] hi_cons T[6,2] lo_h T[5,1] hi_h T[6,1]
scalar ha = _b[_cons]
scalar hb = _b[h]
scalar hs = e(rmse)
scalar a = -ha/hb
scalar b = (1-ha)/hb
scalar sa = abs(hs/sx/sqrt(N)/hb*sqrt(sx^2+(bx+ha/hb)^2))
scalar sb = abs(hs/sx/sqrt(N)/hb*sqrt(sx^2+(bx-(1-ha)/hb)^2))
pnum ex2_3_delta_byhand a a b b sa sa sb sb
nlcom -_b[_cons]/_b[h]
matrix bb = r(b)
matrix VV = r(V)
file write pfile "ex2_3_a,est," %21.0g (bb[1,1]) "," %21.0g (sqrt(VV[1,1])) _n
nlcom (1-_b[_cons])/_b[h]
matrix bb = r(b)
matrix VV = r(V)
file write pfile "ex2_3_b,est," %21.0g (bb[1,1]) "," %21.0g (sqrt(VV[1,1])) _n
scalar cv = invttail(e(df_r), 0.025)
pnum ex2_3_ci_ab a_lo a-cv*sa a_hi a+cv*sa b_lo b-cv*sb b_hi b+cv*sb

regress sr h
predict fit, xb
predict sem, stdp
predict sef, stdf
scalar tcv = invttail(e(df_r), 0.025)
forvalues i = 1/3 {
    pnum ex2_3_predict fit`i' fit[`i'] lowhy`i' fit[`i']-tcv*sem[`i'] uphy`i' fit[`i']+tcv*sem[`i'] lowy`i' fit[`i']-tcv*sef[`i'] upy`i' fit[`i']+tcv*sef[`i']
}
keep if town == "Bordeaux"
keep town pr pa tr ta
set obs 2
replace town = "BordeauxSim" in 2
replace pr = 75 in 2
replace pa = 82.6 in 2
replace tr = 180 in 2
replace ta = 165 in 2
gen h = (pa - pr) / ((tr - ta) / 60)
predict fit, xb
predict sem, stdp
pnum ex2_3_bordeaux fit1 fit[1] lwr1 fit[1]-tcv*sem[1] upr1 fit[1]+tcv*sem[1] fit2 fit[2] lwr2 fit[2]-tcv*sem[2] upr2 fit[2]+tcv*sem[2]

parity_close
