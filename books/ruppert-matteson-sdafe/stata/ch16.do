* Ruppert & Matteson, SDAFE 2e, Chapter 16 (ch16.do).
clear all
do sd_setup.do
parity_open ch16

import delimited using "$csv/CRSPday.csv", clear asdouble case(preserve)
foreach v in ge ibm mobil {
    replace `v' = 100*`v'
}
mata:
    X = st_data(., ("ge", "ibm", "mobil"))
    mu = mean(X)'
    S = variance(X)
    one = J(3, 1, 1)
    rf = 1.3/253
    wm = lusolve(S, one); wm = wm/sum(wm)
    wt = lusolve(S, mu :- rf); wt = wt/sum(wt)
    st_matrix("R", (wm', wm'mu, sqrt(wm'S*wm), wt', wt'mu, sqrt(wt'S*wt), (wt'mu - rf)/sqrt(wt'S*wt)))
end
local names mv_ge mv_ibm mv_mobil mv_mean mv_sd tan_ge tan_ibm tan_mobil tan_mean tan_sd sharpe
local out
forvalues j = 1/11 {
    local out `out' `: word `j' of `names'' `=R[1,`j']'
}
pnum ex16_1_frontier `out'

parity_close
