* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 4 (ch04.do).
do rd_setup.do
parity_open ch04

* Declaration 4.1 (100 simulations, as in the book)
import delimited using "$sim/d4_1.csv", clear asdouble
dimwelch y z if sim == 1
pex ex4_1
pdiag ex4_1_diag, cmd(dimwelch y z) term(z) inq(inq)

parity_close
