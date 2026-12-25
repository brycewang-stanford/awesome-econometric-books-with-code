* 陈强《计量经济学及Stata应用》第2版, Chapter 18: Synthetic control method
* (Chapter_18.do): California's Proposition 99 (Abadie, Diamond and
* Hainmueller 2010).
*
* The book runs synth ..., nested sigf(6). Its search for the predictor weights V
* stops at a local minimum of the pre-1989 MSPE (RMSPE 1.7963), and synth rounds
* the donor weights to three decimals before it builds the synthetic outcome.
* ch18_original.do keeps the book's commands and their results. Here the same
* criterion is minimized over the same V with synth's own solver, but from many
* random starting points and without the rounding (synthv.ado): RMSPE 1.7540.
* The placebo and leave-one-out refits are done at the global minimum in R
* (../r/ch18.R). The in-time placebo test is the book's command.
clear all
do cq_setup.do
parity_open ch18

use "$cq/synth_smoking.dta", clear
xtset state year
sum cigsale if state == 3 & year < 1989
pnum sec18_1_sum mean r(mean) sd r(sd) min r(min) max r(max) N r(N)

* 18.x synth2: in-time placebo test (fake treatment year 1985), as in the book
synth2 cigsale lnincome age15to24 retprice beer cigsale(1980) cigsale(1975), trunit(3) trperiod(1989) xperiod(1980(1)1984) ///
    nested sigf(6) placebo(period(1985)) frame(s2b) nofigure
frame s2b {
    keep if state == 3 & year >= 1985
    sort year
    quietly ds tr*1985
    local v `r(varlist)'
    forvalues i = 1/`=_N' {
        pnum sec18_3_placebo_time eff`i' `v'[`i']
    }
}

* predictors, as synth builds them: means over xperiod() (beer from 1984 on)
foreach v in lnincome age15to24 retprice beer {
    by state: egen double a_`v' = mean(cond(inrange(year, 1980, 1988), `v', .))
}
keep state year cigsale a_*
quietly reshape wide cigsale, i(state) j(year)
mkmat a_* cigsale1988 cigsale1980 cigsale1975, matrix(X)
mkmat cigsale1970-cigsale1988, matrix(Y)
mkmat cigsale1970-cigsale2000, matrix(Yall)
mkmat state, matrix(S)

* 18.x California
synthv 3 X Y
matrix w = r(w)
matrix v = r(v)
psc sec18_1_rmspe sqrt(r(mspe))
mata:
st = st_matrix("S")
Y = st_matrix("Yall")
w = st_matrix("w")'
co = select(1::39, st :!= 3)
gap = Y[3, .] - w' * Y[co, .]
st_matrix("gap", gap)
st_matrix("bal", w' * st_matrix("X")[co, .])
pre = 1..19
post = 20..31
st_matrix("fit", (mean(gap[post]'), sqrt(mean(gap[pre]':^2)), 1 - sum(gap[pre]:^2) / sum((Y[3, pre] :- mean(Y[3, pre]')):^2)))
end
forvalues i = 1/38 {
    pnum sec18_1_w w`=state[`i' + (`i' >= 3)]' w[1,`i']
}
forvalues j = 1/7 {
    pnum sec18_1_v v`j' v[1,`j']
    pnum sec18_1_bal synth`j' bal[1,`j']
}
forvalues t = 1/31 {
    pnum sec18_1_gap g`=1969+`t'' gap[1,`t']
}
pnum sec18_2_fit att fit[1,1] rmse fit[1,2] r2 fit[1,3]

parity_close
