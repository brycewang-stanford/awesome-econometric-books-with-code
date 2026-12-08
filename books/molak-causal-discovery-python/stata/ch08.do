* Molak, Causal Inference and Discovery in Python, Chapter 8 (ch08.do).
clear all
do cd_setup.do
parity_open ch08

* 8.1 mean of the 20 linear-regression estimates per sample size, noise 0.3
import delimited using "$sim/ch08_noise3.csv", clear asdouble
local args
foreach n in 30 100 1000 10000 {
    local s = 0
    forvalues i = 0/19 {
        quietly regress y x q if n == `n' & draw == `i'
        local s = `s' + _b[x]
    }
    local args `args' mean_n`n' `s'/20
}
pnum ex8_1 `args'

* 8.2 selection bias
import delimited using "$sim/ch08_selection.csv", clear asdouble
summarize y
scalar m_all = r(mean)
summarize y if c == 1
scalar m_c1 = r(mean)
summarize y if c == 0
pnum ex8_2 mean_all m_all mean_c1 m_c1 mean_c0 r(mean)

parity_close
