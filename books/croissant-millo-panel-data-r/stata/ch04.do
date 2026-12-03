* Croissant and Millo, Panel Data Econometrics with R, Chapter 4 (ch04.do).
clear all
do cm_setup.do
parity_open ch04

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

* Example 4-10
use "$cm/RDSpillovers.dta", clear
xtset id year
unitres e_unit lny lnl lnk lnrd, id(id)
pcd e_unit, id(id) t(year)
pnum ex4_10_cd_unit cd r(cd)
xtreg lny lnl lnk lnrd i.year, fe
file write pfile "ex4_10_2fe,lnl," %21.0g (_b[lnl]) "," %21.0g (_se[lnl]) _n
file write pfile "ex4_10_2fe,lnk," %21.0g (_b[lnk]) "," %21.0g (_se[lnk]) _n
file write pfile "ex4_10_2fe,lnrd," %21.0g (_b[lnrd]) "," %21.0g (_se[lnrd]) _n
file write pfile "ex4_10_2fe,_N," %21.0g (e(N)) "," _n
predict double e2, e
pcd e2, id(id) t(year)
pnum ex4_10_cd_2fe cd r(cd) mean_rho r(rho) mean_absrho r(absrho)

* Example 4-11
use "$cm/HousePricesUS.dta", clear
xtset state year
gen lp = ln(price)
gen dlp = D.lp
pcd dlp, id(state) t(year)
pnum ex4_11_cd_dlp cd r(cd) mean_rho r(rho) mean_absrho r(absrho)

preserve
keep state year dlp
drop if missing(dlp)
reshape wide dlp, i(year) j(state)
quietly correlate dlp*
matrix C = r(C)
restore
preserve
bysort state: keep if _n == 1
mkmat region, matrix(R)
restore
mata:
    C = st_matrix("C"); R = st_matrix("R")
    for (a = 1; a <= 8; a++) {
        for (b = 1; b <= a; b++) {
            s = 0; n = 0
            for (i = 1; i <= rows(R); i++) {
                for (j = 1; j <= rows(R); j++) {
                    if (R[i] == a & R[j] == b & (a != b | j > i)) {
                        s = s + C[i, j]; n++
                    }
                }
            }
            st_numscalar("r" + strofreal(a) + strofreal(b), s / n)
        }
    }
end
local args
forvalues a = 1/8 {
    forvalues b = 1/`a' {
        local args `args' r`a'`b' r`a'`b'
    }
}
pnum ex4_11_cortab `args'

gen dlp1 = L.dlp
gen dlp2 = L2.dlp
unitres e_ar dlp dlp1 dlp2, id(state)
pcd e_ar, id(state) t(year)
pnum ex4_11_cd_ar2 cd r(cd)
parity_close
