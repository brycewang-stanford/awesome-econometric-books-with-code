* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 2 (ch02.do).
* The simulated data sets are written by ch02_what_is_a_design.py (rdss_sim.simulate).
do rd_setup.do
parity_open ch02

* Declaration 2.1: complete random assignment, difference in means
import delimited using "$sim/d2_1.csv", clear asdouble
dimwelch y z if sim == 1
pex ex2_1
pdiag ex2_1_diag, cmd(dimwelch y z) term(z) inq(inq)

* Declaration 2.2: block random assignment, blocked difference in means
import delimited using "$sim/d2_2.csv", clear asdouble
dimblock y z if sim == 1, block(history)
pex ex2_2
pdiag ex2_2_diag, cmd(dimblock y z) opts(block(history)) term(z) inq(inq)

parity_close
