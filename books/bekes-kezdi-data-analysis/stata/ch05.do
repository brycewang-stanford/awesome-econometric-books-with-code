* Békés and Kézdi, Chapter 5 -- likelihood of a loss on a stock portfolio
* (ch05.do). After the authors' ch05-stock-market-loss-generalize.do; the
* samples are the row numbers drawn in bk_sim.py, not Stata's own draws.
clear all
do bk_setup.do
parity_open ch05

use "$bk/SP500_2006_16_data.dta", clear
sort date
generate year = year(date)
generate pct_return = (value - value[_n-1]) / value[_n-1] * 100
pstat ex5_1_daily pct_return, s(N mean sd min p50 max)
preserve
collapse (mean) value, by(year)
sort year
generate pct_return = (value - value[_n-1]) / value[_n-1] * 100
list
forvalues r = 2/`=_N' {
    pnum ex5_1_yearly r`=year[`r']' pct_return[`r']
}
restore

forvalues j = 1/10 {
    generate loss`j' = 100 * (pct_return < -`j')
}
summarize loss5
pnum ex5_2_loss mean r(mean) sd r(sd) N r(N) se 1/sqrt(r(N))*r(sd)
mata: L = st_data(., "loss1 loss2 loss3 loss4 loss5 loss6 loss7 loss8 loss9 loss10")

* ---- repeated samples: share of loss days in each sample, then tabstat
foreach n in 500 1000 {
    use "$bk/sim/ch05_samples`n'.dta", clear
    mata: X = st_data(., .)
    clear
    mata: S = J(rows(X), 10, .)
    mata: for (j = 1; j <= 10; j++) S[., j] = rowsum(colshape(L[vec(X'), j], cols(X))) :/ cols(X)
    getmata (loss1 loss2 loss3 loss4 loss5 loss6 loss7 loss8 loss9 loss10) = S
    tabstat loss*, s(mean median min max sd n)
    forvalues j = 1/10 {
        quietly summarize loss`j', detail
        pnum ex5_3_n`n' mean_loss`j' r(mean) p50_loss`j' r(p50) min_loss`j' r(min) max_loss`j' r(max) sd_loss`j' r(sd) N_loss`j' r(N)
    }
}

* ---- bootstrap
use "$bk/sim/ch05_bootstrap.dta", clear
mata: X = st_data(., .)
clear
mata: B = rowsum(colshape(L[vec(X'), 5], cols(X))) :/ cols(X)
getmata loss_5 = B
tabstat loss_5, s(mean sd median min max n)
pstat ex5_4_bootstrap loss_5, s(mean sd p50 min max N)

parity_close
