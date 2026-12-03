* Coding for Economists -- regression diagnostics (ch05.do).
clear all
do tc_setup.do
parity_open ch05

* murder rates: OLS and influence measures
import delimited using "$tc/statecrime.csv", varnames(1) asdouble clear
regress murder hs_grad urban poverty single
pex sec5_1_crime
predict lev, leverage
predict rst, rstudent
predict cd, cooksd
pvar sec5_2_leverage lev, prefix(obs)
pvar sec5_2_rstudent rst, prefix(obs)
pvar sec5_2_cooksd cd, prefix(obs)

* simulated marketplace
import delimited using "$tc/marketplace.csv", varnames(1) asdouble clear
gen lsales = ln(sales)
gen lage = ln(age)
regress lsales lage
pex sec5_3_loglog
regress lsales i.online lage products
pex sec5_4_controls

* binsreg with the bins chosen on the full sample
tempfile b1 b2
binsreg sales age, savedata(`b1') replace randcut(1) nodraw
preserve
use `b1', clear
sort dots_binid
pnum sec5_5_bins nbins _N
pvar sec5_5_dots dots_fit, prefix(bin)
restore
binsreg sales age products, savedata(`b2') replace randcut(1) nodraw
use `b2', clear
sort dots_binid
pnum sec5_5_bins_w nbins _N
pvar sec5_5_dots_w dots_fit, prefix(bin)

* Box-Cox lambda of horsepower
import delimited using "$tc/mtcars.csv", varnames(1) asdouble clear
boxcox hp, model(lhsonly)
psc sec5_6_boxcox _b[/theta]
scalar lam = _b[/theta]

* specification curve: mpg on lnhp or Box-Cox hp; gear always, subsets of drat, qsec, cyl
gen lnhp = ln(hp)
gen hp_boxcox = (hp^lam - 1)/lam
gen cyl6 = cyl == 6
gen cyl8 = cyl == 8
foreach x in lnhp hp_boxcox {
    local id = cond("`x'" == "lnhp", "sec5_7_spec_lnhp", "sec5_7_spec_boxcox")
    local k = 0
    foreach c in "" "drat" "qsec" "cyl6 cyl8" "drat qsec" "drat cyl6 cyl8" "qsec cyl6 cyl8" "drat qsec cyl6 cyl8" {
        local ++k
        quietly regress mpg `x' gear `c'
        file write pfile "`id',s`k'," %21.0g (_b[`x']) "," %21.0g (_se[`x']) _n
    }
}

parity_close
