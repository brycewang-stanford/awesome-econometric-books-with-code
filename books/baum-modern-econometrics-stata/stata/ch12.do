* Baum, IMEUS 2e, Appendix B -- the basics of Stata programming (author's
* appendixb.do). Numbered ex12_1, ex12_2, ... (12 stands for Appendix B).
* The book's programs declare version 19.5; here they run under version 18.
* Graphs and the display of macros are not exported; tsmktim (SSC) only
* creates calendar variables for a listing.
clear all
do bm_setup.do
parity_open ch12

use "$im/gdp4cty", clear
scalar root2 = sqrt(2.0)
generate double rootGDP = gdp * root2
psumm ex12_1 rootGDP
forvalues i = 1/4 {
    generate double lngdp`i' = log(gdp`i')
}
psumm ex12_2 lngdp1 lngdp2 lngdp3 lngdp4
psumm ex12_3 gdp1_1995 gdp2_1995 gdp3_1995 gdp4_1995 gdp1_1997 gdp2_1997 gdp3_1997 gdp4_1997 gdp1_1999 gdp2_1999 gdp3_1999 gdp4_1999

use "$wu/lifeexp", clear
foreach v of varlist lexp-safewater {
    quietly correlate popgrowth `v'
    file write pfile "ex12_4,r_`v'," %21.0g (r(rho)) ",0" _n
    file write pfile "ex12_4,N_`v'," %21.0g (r(N)) ",0" _n
}
psumm ex12_5 popgrowth lexp gnppc safewater

use "$im/gdp4cty", clear
local ctycode 111 112 136 134
local i 0
foreach c of local ctycode {
    local ++i
    local rc "`rc' (`i'=`c')"
}
recode cc `rc', gen(newcc)
tabulate newcc, matcell(F)
pmat ex12_6 F
levelsof newcc
pnum ex12_6_codes n r(r)

use "$im/abdata", clear
summarize emp, detail
scalar iqr = r(p75) - r(p25)
scalar semean = r(sd)/sqrt(r(N))
pnum ex12_7 mean r(mean) sd r(sd) p25 r(p25) p50 r(p50) p75 r(p75) skew r(skewness) kurt r(kurtosis) iqr iqr semean semean N r(N)

use "$im/abdata", clear
tsset
generate lowind = (ind<6)
ttest emp, by(lowind)
pnum ex12_8 mu_1 r(mu_1) mu_2 r(mu_2) t r(t) df r(df_t) p r(p) N_1 r(N_1) N_2 r(N_2)
regress emp wage cap
pex ex12_9

capture program drop semean
program define semean, rclass byable(recall) sortpreserve
    version 18
    syntax varlist(max=1 ts numeric) [if] [in] [, noPRInt FUNCtion(string)]
    marksample touse
    tempvar target
    if "`function'" == "" {
        local tgt "`varlist'"
    }
    else {
        local tgt "`function'(`varlist')"
    }
    capture tsset
    capture generate double `target' = `tgt' if `touse'
    if _rc > 0 {
        display as err "Error: bad function `tgt'"
        error 198
    }
    quietly summarize `target'
    scalar semean = r(sd)/sqrt(r(N))
    if ("`print'" != "noprint") {
        display _n "Mean of `tgt' = " r(mean) " S.E. = " semean
    }
    return scalar semean = semean
    return scalar mean = r(mean)
    return scalar N = r(N)
    return local var `tgt'
end

use "$im/abdata", clear
tsset
semean emp
pnum ex12_10 mean r(mean) semean r(semean) N r(N)
semean emp if year < 1982, noprint
pnum ex12_11 mean r(mean) semean r(semean) N r(N)
semean D.emp
pnum ex12_12 mean r(mean) semean r(semean) N r(N)
semean emp if year == 1982
pnum ex12_13 mean r(mean) semean r(semean) N r(N)
semean emp, func(sqrt)
pnum ex12_14 mean r(mean) semean r(semean) N r(N)
semean emp if year == 1982, func(log)
pnum ex12_15 mean r(mean) semean r(semean) N r(N)
semean D.emp if year == 1982, func(log)
pnum ex12_16 mean r(mean) semean r(semean) N r(N)
levelsof year, local(years)
foreach y of local years {
    quietly semean emp if year == `y', noprint
    file write pfile "ex12_17,m`y'," %21.0g (r(mean)) "," %21.0g (r(semean)) _n
}

mata:
        void averageper(string scalar vname, real scalar per, string scalar touse)
        {
        string scalar vnew
        real scalar divisor
        real scalar resindex
        real matrix v1
        real matrix v3
        vnew = vname + "A" + strofreal(per)
        v1 = st_data(.,vname,touse)
        if (per <= 0 | per > rows(v1)) {
        	_error("per must be > 0 and < nobs.")
        	}
        if (mod(rows(v1),per) != 0) {
        	_error("nobs must be a multiple of per.")
        	}
        divisor = 1/per
        v3 = colshape(v1',per) * J(per,1,divisor)
        resindex = st_addvar("float",vnew)
        st_store((1,rows(v3)),resindex,v3)
        }
end
capture program drop averageper
program averageper, rclass
    version 18
    syntax varlist(max=1 numeric) [if] [in], per(integer)
    marksample touse
    mata: averageper("`varlist'",`per',"`touse'")
end

use "$wu/urates", clear
tsset
averageper tenn, per(3)
averageper tenn, per(12)
psumm ex12_18 tenn tennA3 tennA12

use "$wu/urates", clear
foreach v of varlist tenn-arkansas {
    averageper `v', per(3)
}
psumm ex12_19 tennA3 missouriA3 kentuckyA3 indianaA3 illinoisA3 arkansasA3

parity_close
