* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 23 (ch23.do).
do rd_setup.do
parity_open ch23

forvalues m = 1/3 {
    import delimited using "$sim/d23_1_m`m'.csv", clear asdouble
    pdiag ex23_1_m`m'_a, cmd(regress y z) opts(vce(hc2)) term(z) inq(inq)
    pdiag ex23_1_m`m'_aprime, cmd(regress y z x) opts(vce(hc2)) term(z) inq(inq)
}
regress y z x if sim == 1, vce(hc2)
pex ex23_1

parity_close
