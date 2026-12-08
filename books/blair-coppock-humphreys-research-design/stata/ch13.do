* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 13 (ch13.do).
do rd_setup.do
parity_open ch13

* Declaration 13.2: unadjusted and adjusted estimators
import delimited using "$sim/d13_2.csv", clear asdouble
regress y z x if sim == 1, vce(hc2)
pex ex13_2
pdiag ex13_2_dim, cmd(regress y z) opts(vce(hc2)) term(z) inq(inq)
pdiag ex13_2_ols, cmd(regress y z x) opts(vce(hc2)) term(z) inq(inq)

parity_close
