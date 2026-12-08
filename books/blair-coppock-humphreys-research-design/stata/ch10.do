* Blair, Coppock and Humphreys, Research Design in the Social Sciences, Chapter 10 (ch10.do).
do rd_setup.do
parity_open ch10

* Declarations 10.1 and 10.2
foreach k in 1 2 {
    import delimited using "$sim/d10_`k'.csv", clear asdouble
    regress y z if sim == 1, vce(hc2)
    pex ex10_`k'
    pdiag ex10_`k'_diag, cmd(regress y z) opts(vce(hc2)) term(z) inq(inq)
}

* Declaration 10.3: two outcomes under two models
foreach t in a b {
    import delimited using "$sim/d10_3`t'.csv", clear asdouble
    pdiag ex10_3`t'_dim1, cmd(regress y1 z) opts(vce(hc2)) term(z) inq(inq1)
    pdiag ex10_3`t'_dim2, cmd(regress y2 z) opts(vce(hc2)) term(z) inq(inq2)
}

* Declaration 10.4: unadjusted and adjusted
import delimited using "$sim/d10_4.csv", clear asdouble
regress y z x if sim == 1, vce(hc2)
pex ex10_4
pdiag ex10_4_unadjusted, cmd(regress y z) opts(vce(hc2)) term(z) inq(inq)
pdiag ex10_4_adjusted, cmd(regress y z x) opts(vce(hc2)) term(z) inq(inq)

* Declaration 10a: coverage over 21 designs
local lc
local lh
forvalues k = 1/21 {
    import delimited using "$sim/d10a_`k'.csv", clear asdouble
    pdiag x, cmd(regress y z) term(z) inq(inq) noexport
    local lc `lc' c`k' `=pd_cov'
    pdiag x, cmd(regress y z) opts(vce(hc2)) term(z) inq(inq) noexport
    local lh `lh' c`k' `=pd_cov'
}
pnum ex10_5_classical `lc'
pnum ex10_5_hc2 `lh'

parity_close
