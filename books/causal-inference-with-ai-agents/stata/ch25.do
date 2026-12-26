* Chapter 25. Synthetic Control
* https://brycewang-stanford.github.io/statspai-book/chapters/25-synthetic-control.html
* Run from the book's folder.
cd data/ch25

* --- The synthetic control ---
use prop99, clear
encode state, generate(sid)
tsset sid year
quietly synth cigsale beer(1984(1)1988) lnincome retprice age15to24 ///
    cigsale(1988) cigsale(1980) cigsale(1975), ///
    trunit(3) trperiod(1989) xperiod(1980(1)1988) keep(synthout, replace)
display "pre-period RMSPE " %7.5f el(e(RMSPE), 1, 1)
use synthout, clear
list _Co_Number _W_Weight if _W_Weight > 0 & !missing(_W_Weight), noobs
generate gap = _Y_treated - _Y_synthetic
summarize gap if _time >= 1989

* --- Synthetic difference-in-differences ---
use prop99, clear
egen id = group(state)
foreach m in did sc sdid {
    quietly sdid cigsale id year treated, vce(placebo) reps(200) seed(1) method(`m')
    display "`m'" _col(8) %9.5f e(ATT) "   placebo se " %8.5f e(se)
}

* --- In StatsPAI, Stata and R ---
use prop99, clear
encode state, generate(sid)
tsset sid year
quietly synth_runner cigsale beer(1984(1)1988) lnincome retprice age15to24 ///
    cigsale(1988) cigsale(1980) cigsale(1975), ///
    trunit(3) trperiod(1989) xperiod(1980(1)1988) gen_vars
display "placebos: " e(n_pl)
display "share with a post/pre RMSPE ratio at least California's: " %6.4f e(pval_joint_post_std)
display "share with a post-period RMSPE at least California's:    " %6.4f e(pval_joint_post)
keep if year == 1989
generate ratio = post_rmspe / pre_rmspe
gsort -ratio
list state pre_rmspe post_rmspe ratio in 1/5, noobs
