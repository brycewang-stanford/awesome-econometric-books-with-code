* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 5 (ch05.do).
do rd_setup.do
parity_open ch05

* Declaration 5.1: mean of Y among X == 1, HC2 standard error
import delimited using "$sim/d5_1.csv", clear asdouble
regress y if sim == 1 & x == 1, vce(hc2)
pex ex5_1
pdiag ex5_1_diag, cmd(regress y) cond(& x == 1) opts(vce(hc2)) term(_cons) inq(inq)

parity_close
