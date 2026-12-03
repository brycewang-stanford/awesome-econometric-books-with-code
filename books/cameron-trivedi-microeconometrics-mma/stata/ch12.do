* Cameron and Trivedi, Chapter 12 -- simulation-based methods: numerical
* integration (mma12p1integration.do) and maximum simulated likelihood /
* method of simulated moments (mma12p2mslmsm.do).
clear all
do mma_setup.do
parity_open ch12

* ---- 12.3.3 midpoint rule for E[x] and E[exp(-exp(x))], x ~ N(0,1) ----
foreach n in 20 200 2000 {
    clear
    quietly set obs `n'
    local inc = 10/`n'
    gen xbar = -5 - 0.5*`inc' + `inc'*_n
    gen density = exp(-xbar*xbar/2)/sqrt(2*_pi)
    gen f1 = xbar*density
    gen f2 = exp(-exp(xbar))*density
    quietly summarize f1
    local e1 = r(sum)*`inc'
    quietly summarize f2
    pnum sec12_3_midpoint_`n' Ex `e1' Eexp r(sum)*`inc'
}
* Monte Carlo integration with the first n of the shared draws
import delimited using "$mma/mc_ch12_integration.csv", clear asdouble
gen f2 = exp(-exp(x))
foreach n in 10 25 50 100 500 1000 100000 1000000 {
    quietly summarize x in 1/`n'
    local e1 = r(mean)
    quietly summarize f2 in 1/`n'
    pnum sec12_3_sim_`n' Ex `e1' Eexp r(mean)
}

* ---- 12.4.5 maximum simulated likelihood: y = theta + u + e,
*      u extreme value, e N(0,1); 100 simulations per observation ----
import delimited using "$mma/mc_ch12_msl.csv", clear asdouble
gen g = -log(-log(uu))
keep rep i g ee
reshape wide g ee, i(i) j(rep)
tempfile draws
save `draws'
infile u e y using "$mma/mma12p2mslmsm.asc", clear
gen long i = _n
merge 1:1 i using `draws', nogenerate assert(match)
program define msl
    args todo b lnf
    tempvar theta dens
    mleval `theta' = `b', eq(1)
    quietly gen double `dens' = 0
    forvalues s = 1/100 {
        quietly replace `dens' = `dens' + normalden($ML_y1 - `theta' - g`s')
    }
    mlsum `lnf' = ln(`dens'/100)
end
gen one = 1
ml model d0 msl (y = one, nocons)
ml maximize
pex sec12_4_msl
* ---- 12.5.5 method of simulated moments ----
egen gbar = rowmean(g?*)
egen ebar = rowmean(ee*)
gen theta = y - gbar - ebar
quietly summarize theta
pnum sec12_5_msm theta r(mean) approx_se r(sd)/sqrt(100)

parity_close
