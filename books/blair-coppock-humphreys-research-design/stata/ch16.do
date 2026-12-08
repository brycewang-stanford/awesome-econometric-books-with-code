* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 16 (ch16.do).
do rd_setup.do
parity_open ch16

* Declaration 16.2: matched (weighted, HC2) and raw differences in means
import delimited using "$sim/d16_2.csv", clear asdouble
regress y d if sim == 1 [aw = weights], vce(hc2)
pex ex16_2_matched
dimwelch y d if sim == 1
pex ex16_2_raw
pdiag ex16_2_matched_diag, cmd(regress y d) cond([aw = weights]) opts(vce(hc2)) term(d) inq(inq)
pdiag ex16_2_raw_diag, cmd(dimwelch y d) term(d) inq(inq)

* Declaration 16.3: TWFE (HC2) and did_multiplegt_dyn
import delimited using "$sim/d16_3.csv", clear asdouble
regress y d i.units i.periods if sim == 1, vce(hc2)
pterm ex16_3_twfe d
pdiag ex16_3_twfe_att, cmd(regress y d i.units i.periods) opts(vce(hc2)) term(d) inq(inq_att)
pdiag ex16_3_twfe_sw, cmd(regress y d i.units i.periods) opts(vce(hc2)) term(d) inq(inq_sw)
preserve
keep if sim == 1
did_multiplegt_dyn y units periods d, effects(1) graph_off
matrix B = e(b)
matrix list B
psc ex16_3_dcdh B[1,1]
restore

* Declaration 16.4: IV with estimatr's HC2
import delimited using "$sim/d16_4.csv", clear asdouble
ivhc2 y d z if sim == 1
pex ex16_4
pdiag ex16_4_diag, cmd(ivhc2 y d z) term(d) inq(inq)

* Declaration 16.5: rdrobust, bias-corrected estimate with conventional s.e.
import delimited using "$sim/d16_5.csv", clear asdouble
rdrobust y x if sim == 1, c(0.5)
pnum ex16_5 conventional e(tau_cl) bias_corrected e(tau_bc) se_conventional e(se_tau_cl) se_robust e(se_tau_rb) h e(h_l) b e(b_l)
pdiag ex16_5_diag, cmd(rdbc y x) opts(c(0.5)) term(rd) inq(inq)

* Declaration 16.6: local linear regression, bandwidth 0.25
generate double xd = x_c * d
regress y x_c d xd if sim == 1 & abs(x_c) < 0.25, vce(hc2)
pex ex16_6
pdiag ex16_6_diag, cmd(regress y x_c d xd) cond(& abs(x_c) < 0.25) opts(vce(hc2)) term(d) inq(inq)

parity_close
