* Pfaff, Financial Risk Modelling and Portfolio Optimization with R, Chapter 7 (ch07.do):
* GEV and GPD fits by maximum likelihood (mlexp), and the GPD risk measures.
clear all
do pf_setup.do
parity_open ch07

capture program drop ppar
program define ppar
    * ppar <id> <param> ...: _b[/param] and _se[/param] of mlexp, then N
    gettoken id 0 : 0
    foreach p of local 0 {
        file write pfile "`id',/`p'," %21.0g (_b[/`p']) "," %21.0g (_se[/`p']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

* Listing 7.1: Siemens losses, maxima by calendar semester, GEV
import delimited using "$csv/siemens.csv", clear asdouble case(preserve)
gen double loss = -100 * siemens
gen d = date(date, "YMD")
gen yr = year(d)
gen h = month(d) > 6
collapse (max) loss, by(yr h)
mlexp (-ln({sigma}) - (1 + 1/{xi}) * ln(1 + {xi} * (loss - {mu}) / {sigma}) ///
       - (1 + {xi} * (loss - {mu}) / {sigma})^(-1/{xi})), ///
       from(mu=2.5 sigma=1 xi=0.1) technique(nr) nrtolerance(1e-10) tolerance(1e-12) ltolerance(1e-14)
ppar ex7_1_gev mu sigma xi
summarize loss, meanonly
scalar mloss = r(max)
scalar z = 1 + _b[/xi] * (mloss - _b[/mu]) / _b[/sigma]
pnum ex7_1_years max_loss mloss years 1/(1-exp(-z^(-1/_b[/xi])))/2 loglik e(ll)

* Listing 7.3: Boeing losses over 3%, GPD of the excesses, risk measures
import delimited using "$csv/DowJones30.csv", clear asdouble case(preserve)
gen double l = -100 * (ln(BA) - ln(BA[_n-1]))
drop in 1
count
scalar n = r(N)
keep if l > 3
gen double y = l - 3
scalar nu = _N
mlexp (-ln({beta}) - (1 + 1/{xi}) * ln(1 + {xi} * y / {beta})), ///
      from(xi=0.1 beta=1) technique(nr) nrtolerance(1e-10) tolerance(1e-12) ltolerance(1e-14)
ppar ex7_3_gpd xi beta
foreach p in 0.99 0.995 {
    scalar q = 3 + _b[/beta] / _b[/xi] * (((1 - `p') * n / nu)^(-_b[/xi]) - 1)
    scalar es = q / (1 - _b[/xi]) + (_b[/beta] - _b[/xi] * 3) / (1 - _b[/xi])
    pnum ex7_3_risk var_`p' q es_`p' es
}

parity_close
