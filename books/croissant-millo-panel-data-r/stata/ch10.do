* Croissant and Millo, Panel Data Econometrics with R, Chapter 10 (ch10.do).
clear all
do cm_setup.do
parity_open ch10

capture program drop unitres
program define unitres
    * unitres <newvar> <depvar> <xvars>, id(): residuals of OLS unit by unit
    syntax namelist(min=2), id(varname)
    gettoken new rest : namelist
    quietly gen double `new' = .
    quietly levelsof `id', local(ids)
    foreach i of local ids {
        quietly regress `rest' if `id' == `i'
        tempvar r
        quietly predict double `r' if e(sample), residuals
        quietly replace `new' = `r' if e(sample)
        drop `r'
    }
end

* Example 10-2
import delimited "$cm/usaw49.csv", clear
mkmat _all, matrix(W49)
use "$cm/HousePricesUS.dta", clear
gen lp = ln(price)
gen li = ln(income)
pcd price, id(state) t(year) w(W49)
pnum ex10_2_lcd_price cd r(cd) mean_rho r(rho) mean_absrho r(absrho)
bysort year: egen double lp_bar = mean(lp)
bysort year: egen double li_bar = mean(li)
sort state year
unitres e lp li lp_bar li_bar, id(state)
pcd e, id(state) t(year) w(W49)
pnum ex10_2_lcd_ccemg cd r(cd) mean_rho r(rho) mean_absrho r(absrho)

* Example 10-14
import delimited "$cm/etw.csv", clear
mkmat _all, matrix(ETW)
use "$cm/EvapoTransp.dta", clear
local X prec meansmd potet infil biomass plantcover softforbs tallgrass diversity matgram dwarfshrubs legumes
regress et `X'
pex ex10_14_pooling
sort period id
gen long obs = _n
spset obs
quietly levelsof period
local T : word count `r(levels)'
mata: st_matrix("WB", I(`T') # st_matrix("ETW"))
mata: spmatrix_ids = st_data(., "obs")
mata: WBm = st_matrix("WB")
spmatrix spfrommata WB = WBm spmatrix_ids, normalize(none) replace
spregress et `X', ml errorlag(WB)
file write pfile "ex10_14_sem,_cons," %21.0g (_b[et:_cons]) "," %21.0g (_se[et:_cons]) _n
foreach v of local X {
    file write pfile "ex10_14_sem,`v'," %21.0g (_b[et:`v']) "," %21.0g (_se[et:`v']) _n
}
file write pfile "ex10_14_sem,_N," %21.0g (e(N)) "," _n
display "lambda " _b[WB:e.et] "  se " _se[WB:e.et]
parity_close
