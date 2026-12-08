* Pfaff, Financial Risk Modelling and Portfolio Optimization with R, Chapter 10 (ch10.do).
clear all
do pf_setup.do
parity_open ch10

* Listing 10.5: monthly discrete returns (%) of six stock indices
import delimited using "$csv/StockIndex.csv", clear asdouble case(preserve)
foreach v in SP500 N225 FTSE100 CAC40 GDAX HSI {
    gen double r`v' = 100 * (`v' / `v'[_n-1] - 1)
}
drop in 1
foreach v in SP500 N225 FTSE100 CAC40 GDAX HSI {
    quietly summarize r`v', detail
    local N = r(N)
    local mn = r(min)
    local mx = r(max)
    local mean = r(mean)
    local sk = r(skewness)
    local ku = r(kurtosis) - 3
    ptype7 r`v', p(0.25)
    local q1 = r(q)
    ptype7 r`v', p(0.5)
    local md = r(q)
    ptype7 r`v', p(0.75)
    local q3 = r(q)
    local lv = lower("`v'")
    pnum ex10_5_`lv' N `N' min `mn' q1 `q1' median `md' mean `mean' q3 `q3' max `mx' skew `sk' exkurt `ku'
}

parity_close
