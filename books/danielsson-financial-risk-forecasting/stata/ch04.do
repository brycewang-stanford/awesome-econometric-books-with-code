* Daníelsson, Financial Risk Forecasting, Chapter 4 (ch04.do).
clear all
do frf_setup.do
parity_open ch04

* Listing 4.1: VaR and ES of the standard normal
foreach k in 50 10 5 2_5 1 0_1 {
    local p = real(subinstr("`k'", "_", ".", .))/100
    pnum ex4_1 var`k' -invnormal(`p') es`k' normalden(invnormal(`p'))/(`p')
}

parity_close
