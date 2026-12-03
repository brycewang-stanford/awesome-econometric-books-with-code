* Croissant, Microeconometrics with R, Chapter 1 (ch01.do).
clear all
do mx_setup.do
parity_open ch01

* 1.1
use "$mx/birthwt.dta", clear
gen smoke = cigarettes > 0
summarize birthwt if smoke == 0, meanonly
scalar m0 = r(mean)
summarize birthwt if smoke == 1, meanonly
scalar m1 = r(mean)
pnum ex1_1_smoke nonsmoker m0 smoker m1 beta m1-m0

use "$mx/adoptees.dta", clear
keep if educ >= 12 & educ <= 15
foreach e of numlist 12/15 {
    summarize income if educ == `e', meanonly
    scalar i`e' = r(mean)
}
pnum ex1_1_adoptees educ12 i12 educ13 i13 educ14 i14 educ15 i15

* 1.2
use "$mx/price_time.dta", clear
rename (trafic_rail trafic_air price_rail price_air time_rail time_air) (qr qa pr pa tr ta)
gen sr = qr / (qr + qa)
summarize sr
pnum ex1_2_sr mean r(mean) min r(min) max r(max)
gen h = (pa - pr) / ((tr - ta) / 60)
summarize h
pnum ex1_2_h mean r(mean) min r(min) max r(max)
keep if sr < 0.75

* 1.3
quietly summarize h
scalar N = r(N)
scalar xb = r(mean)
quietly summarize sr
scalar yb = r(mean)
gen dx = h - xb
gen dy = sr - yb
gen dxx = dx^2
gen dyy = dy^2
gen dxy = dx*dy
foreach v in dxx dyy dxy {
    quietly summarize `v'
    scalar S`v' = r(sum)
}
scalar sx = sqrt(Sdxx/N)
scalar sy = sqrt(Sdyy/N)
scalar sxy = Sdxy/N
pnum ex1_3_moments N N xb xb yb yb Sxx Sdxx Syy Sdyy Sxy Sdxy sx sx sy sy sxy sxy rxy sxy/(sx*sy)
pnum ex1_3_hand slope Sdxy/Sdxx intercept yb-Sdxy/Sdxx*xb

* 1.5
regress sr h
pex ex1_5_lm
pnum ex1_5_deviance n e(N) deviance e(rss)
nlcom -_b[_cons]/_b[h]
matrix b = r(b)
matrix V = r(V)
file write pfile "ex1_5_ahat,est," %21.0g (b[1,1]) "," %21.0g (sqrt(V[1,1])) _n
nlcom 1/_b[h] - _b[_cons]/_b[h]
matrix b = r(b)
matrix V = r(V)
file write pfile "ex1_5_bhat,est," %21.0g (b[1,1]) "," %21.0g (sqrt(V[1,1])) _n
predict yhat, xb
predict ehat, resid
gen eps = sr - (-0.2 + 0.032*h)
gen eps_x = eps*h
gen eps_y = eps*yhat
foreach v in eps eps_x eps_y {
    quietly summarize `v'
    scalar s_`v' = r(sum)
}
quietly summarize eps
scalar sd_eps = r(sd)
quietly summarize ehat
scalar sd_hat = r(sd)
pnum ex1_5_errors sum_eps s_eps sum_eps_x s_eps_x sum_eps_yhat s_eps_y sd_eps sd_eps sd_hat_eps sd_hat

parity_close
