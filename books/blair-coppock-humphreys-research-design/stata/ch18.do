* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 18 (ch18.do).
do rd_setup.do
parity_open ch18

* Lin's estimator: treatment interacted with the covariate centred within each simulation
capture program drop linvars
program define linvars
    capture drop xc zxc
    bysort sim: egen double xc = mean(x)
    quietly replace xc = x - xc
    generate double zxc = z * xc
end

* Declaration 18.2: Lin
import delimited using "$sim/d18_2.csv", clear asdouble
linvars
regress y z xc zxc if sim == 1, vce(hc2)
pterm ex18_2 z
pdiag ex18_2_diag, cmd(regress y z xc zxc) opts(vce(hc2)) term(z) inq(inq)

* Declaration 18.3: DIM, OLS, Lin
import delimited using "$sim/d18_3.csv", clear asdouble
linvars
pdiag ex18_3_dim, cmd(regress y z) opts(vce(hc2)) term(z) inq(inq)
pdiag ex18_3_ols, cmd(regress y z x) opts(vce(hc2)) term(z) inq(inq)
pdiag ex18_3_lin, cmd(regress y z xc zxc) opts(vce(hc2)) term(z) inq(inq)

* Declaration 18.4: Lin with inverse probability weights
import delimited using "$sim/d18_4.csv", clear asdouble
linvars
regress y z xc zxc if sim == 1 [aw = ipw], vce(hc2)
pterm ex18_4 z
pdiag ex18_4_diag, cmd(regress y z xc zxc) cond([aw = ipw]) opts(vce(hc2)) term(z) inq(inq)

* Declaration 18.5: CR2 with Bell-McCaffrey df
import delimited using "$sim/d18_5.csv", clear asdouble
regress y z if sim == 1, vce(hc2 cluster, dfadjust)
pex ex18_5
pdiag ex18_5_diag, cmd(regress y z) opts(vce(hc2 cluster, dfadjust)) term(z) inq(inq)

* Declaration 18.6: difference in CATEs
import delimited using "$sim/d18_6.csv", clear asdouble
generate double zx = z * x
regress y z x zx if sim == 1, vce(hc2)
pex ex18_6
pdiag ex18_6_diag, cmd(regress y z x zx) opts(vce(hc2)) term(zx) inq(inq)

* Declaration 18.7: factorial
import delimited using "$sim/d18_7.csv", clear asdouble
generate double inq_5a = 0.2 + 0.1 / 2
generate double inq_5b = 0.1 + 0.1 / 2
generate double z12 = z1 * z2
pdiag ex18_7_e1, cmd(regress y z1) cond(& z2 == 0) opts(vce(hc2)) term(z1) inq(inq_1)
pdiag ex18_7_e2, cmd(regress y z1) cond(& z2 == 1) opts(vce(hc2)) term(z1) inq(inq_2)
pdiag ex18_7_e3, cmd(regress y z2) cond(& z1 == 0) opts(vce(hc2)) term(z2) inq(inq_3)
pdiag ex18_7_e4, cmd(regress y z2) cond(& z1 == 1) opts(vce(hc2)) term(z2) inq(inq_4)
pdiag ex18_7_e5a, cmd(regress y z1 z2) opts(vce(hc2)) term(z1) inq(inq_5a)
pdiag ex18_7_e5b, cmd(regress y z1 z2) opts(vce(hc2)) term(z2) inq(inq_5b)
pdiag ex18_7_e6, cmd(regress y z1 z2 z12) opts(vce(hc2)) term(z12) inq(inq_6)

* Declaration 18.8: 2SLS, as treated, per protocol
import delimited using "$sim/d18_8.csv", clear asdouble
ivhc2 y d z if sim == 1
pex ex18_8
pdiag ex18_8_iv_ate, cmd(ivhc2 y d z) term(d) inq(inq_ate)
pdiag ex18_8_iv_cace, cmd(ivhc2 y d z) term(d) inq(inq_cace)
pdiag ex18_8_at_cace, cmd(regress y d) opts(vce(hc2)) term(d) inq(inq_cace)
pdiag ex18_8_pp_cace, cmd(regress y d) cond(& d == z) opts(vce(hc2)) term(d) inq(inq_cace)

* Declaration 18.9: encouragement (2SLS) and placebo-controlled (OLS among compliers)
import delimited using "$sim/d18_9b.csv", clear asdouble
pdiag ex18_9_encouragement, cmd(ivhc2 y d z) term(d) inq(inq)
import delimited using "$sim/d18_9c.csv", clear asdouble
pdiag ex18_9_placebo, cmd(regress y z) cond(& x == 1) opts(vce(hc2)) term(z) inq(inq)

* Declaration 18.10: stepped wedge, TWFE, periods 1 and 2. With a dummy per unit and clusters
* by unit, vce(hc2 units, dfadjust) leaves every s.e. missing ("variance matrix is nonsymmetric
* or highly singular"), so only the coefficient and its bias, RMSE and mean are compared.
import delimited using "$sim/d18_10.csv", clear asdouble
regress y z i.periods i.units if sim == 1 & periods < 3
psc ex18_10 _b[z]
matrix B = J(500, 2, .)
forvalues s = 1/500 {
    quietly regress y z i.periods i.units if sim == `s' & periods < 3
    quietly summarize inq if sim == `s', meanonly
    matrix B[`s', 1] = (_b[z], r(mean))
}
mata: B = st_matrix("B"); e = B[., 1] - B[., 2]; st_numscalar("b1", mean(e)); st_numscalar("b2", sqrt(mean(e:^2))); st_numscalar("b3", mean(B[., 1]))
pnum ex18_10_diag bias b1 rmse b2 mean_est b3

* Declaration 18.11
import delimited using "$sim/d18_11.csv", clear asdouble
pdiag ex18_11_diag, cmd(regress y z) opts(vce(hc2)) term(z) inq(inq)

* Declaration 18.12: saturation (clustered DIM: CR2, Bell-McCaffrey df) and blocked DIM
import delimited using "$sim/d18_12.csv", clear asdouble
regress y s if sim == 1 & z == 0, vce(hc2 group, dfadjust)
pex ex18_12_s
dimblock y z if sim == 1 & s == 0, block(group)
pex ex18_12_z
pdiag ex18_12_s_diag, cmd(regress y s) cond(& z == 0) opts(vce(hc2 group, dfadjust)) term(s) inq(inq_s)
pdiag ex18_12_z_diag, cmd(dimblock y z) cond(& s == 0) opts(block(group)) term(z) inq(inq_z)

parity_close
