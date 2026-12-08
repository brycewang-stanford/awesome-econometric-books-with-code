* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 15 (ch15.do).
do rd_setup.do
parity_open ch15

* Declaration 15.1: mean of a 7-point scale, HC2
import delimited using "$sim/d15_1.csv", clear asdouble
regress y if sim == 1, vce(hc2)
pex ex15_1
pdiag ex15_1_diag, cmd(regress y) opts(vce(hc2)) term(_cons) inq(inq)

* Declaration 15.2: nonresponse (Y missing when R == 0)
import delimited using "$sim/d15_2.csv", clear asdouble
regress y if sim == 1, vce(hc2)
pex ex15_2
pdiag ex15_2_diag, cmd(regress y) opts(vce(hc2)) term(_cons) inq(inq)
quietly summarize r, meanonly
psc ex15_2_response r(mean)

* Declaration 15.3: two-stage cluster sample, CR1 by locality
import delimited using "$sim/d15_3.csv", clear asdouble
regress y if sim == 1, vce(cluster locality)
pex ex15_3
pdiag ex15_3_diag, cmd(regress y) opts(vce(cluster locality)) term(_cons) inq(inq)

* Declarations 15.4 and 15.5: MRP (Laplace), no pooling, full pooling; post-stratified by state
import delimited using "$sim/d15_4.csv", clear asdouble
melogit policy_support hs if sim == 1 || state_id:, intmethod(laplace)
pex ex15_4
forvalues j = 1/3 {
    scalar s`j' = 0
    scalar q`j' = 0
}
scalar nn = 0
scalar nbfgs = 0
forvalues s = 1/100 {
    preserve
    quietly keep if sim == `s'
    * Newton-Raphson stops short of the maximum in some data sets (r(430));
    * BFGS then reaches the same log likelihood as StatsPAI
    capture quietly melogit policy_support hs || state_id:, intmethod(laplace)
    if _rc | e(converged) == 0 {
        capture quietly melogit policy_support hs || state_id:, intmethod(laplace) technique(bfgs) iterate(500)
        display "sim `s': BFGS, converged = " e(converged) ", ll = " %12.6f e(ll)
        scalar nbfgs = nbfgs + 1
    }
    quietly predict double eta, xb
    quietly generate double p1 = invlogit(eta)
    quietly regress policy_support hs i.state_id
    quietly predict double p2, xb
    quietly regress policy_support hs
    quietly predict double p3, xb
    forvalues j = 1/3 {
        quietly generate double w`j' = ps_weight * p`j'
    }
    quietly collapse (sum) w1 w2 w3 ps_weight (first) state_mean, by(state_id)
    forvalues j = 1/3 {
        quietly generate double e`j' = w`j' / ps_weight - state_mean
        quietly generate double sq`j' = e`j'^2
        quietly summarize e`j'
        scalar s`j' = s`j' + r(sum)
        quietly summarize sq`j'
        scalar q`j' = q`j' + r(sum)
    }
    scalar nn = nn + _N
    restore
}
pnum ex15_4_partial bias s1/nn rmse sqrt(q1/nn)
pnum ex15_5_none bias s2/nn rmse sqrt(q2/nn)
pnum ex15_5_full bias s3/nn rmse sqrt(q3/nn)

* Declaration 15.6: four indices, mean among X == 1
import delimited using "$sim/d15_6.csv", clear asdouble
foreach y in y_avg y_avg_adjusted y_avg_rescaled y_first_factor {
    pdiag ex15_6_`y', cmd(regress `y') cond(& x == 1) opts(vce(hc2)) term(_cons) inq(inq)
}

parity_close
