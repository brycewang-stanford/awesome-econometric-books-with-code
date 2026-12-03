* Croissant and Millo, Panel Data Econometrics with R, Chapter 9 (ch09.do).
* Needs xtmg and xtdcce2 (ssc install xtmg, xtdcce2).
clear all
do cm_setup.do
parity_open ch09

capture program drop pfirst
program define pfirst
    * pfirst <id> <varlist>: export only the listed terms (and N)
    gettoken id 0 : 0
    foreach v of local 0 {
        file write pfile "`id',`v'," %21.0g (_b[`v']) "," %21.0g (_se[`v']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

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

capture program drop cipsx
program define cipsx, rclass
    * cipsx <var>, id() t() [noconstant]: plm's cipstest (cmg, 2 lags, not
    * truncated): mean t of L.x in the unit regressions of D.x on L.x, two
    * lagged D.x and the period means of all four (with or without constant)
    syntax varname, id(varname) t(varname) [noconstant]
    preserve
    quietly {
        xtset `id' `t'
        gen double de = D.`varlist'
        gen double le = L.`varlist'
        gen double d1e = L.de
        gen double d2e = L2.de
        keep if !missing(de, le, d1e, d2e)
        foreach c in de le d1e d2e {
            bysort `t': egen double `c'_bar = mean(`c')
        }
        local s 0
        local n 0
        levelsof `id', local(ids)
        foreach i of local ids {
            regress de le d1e d2e de_bar le_bar d1e_bar d2e_bar if `id' == `i', `constant'
            local s = `s' + _b[le]/_se[le]
            local ++n
        }
    }
    return scalar cips = `s'/`n'
    restore
end

* Example 9-1
use "$cm/Dialysis.dta", clear
gen ly = ln(diffusion/(1 - diffusion))
gen trreg = trend*regulation
swamy ly trend trreg, id(state)
pex ex9_1_swamy
matrix D = e(Delta)
pnum ex9_1_delta_sd sd_cons sqrt(D[3,3]) sd_trend sqrt(D[1,1]) sd_trreg sqrt(D[2,2])

* Example 9-2
use "$cm/HousePricesUS.dta", clear
gen lp = ln(price)
gen li = ln(income)
xtset state year
swamy lp li, id(state)
pex ex9_2_swamy
xtrc lp li
pex ex9_2_xtrc
xtmg lp li
pex ex9_2_mg

* Example 9-4: pooltest
scalar ssr_u = 0
scalar df_u = 0
levelsof state, local(ids)
foreach i of local ids {
    quietly regress lp li if state == `i'
    scalar ssr_u = ssr_u + e(rss)
    scalar df_u = df_u + e(df_r)
}
regress lp li
scalar F = ((e(rss) - ssr_u)/(e(df_r) - df_u))/(ssr_u/df_u)
pnum ex9_4_pooltest F F df1 e(df_r)-df_u df2 df_u
areg lp li, absorb(state)
scalar F = ((e(rss) - ssr_u)/(e(df_r) - df_u))/(ssr_u/df_u)
pnum ex9_4_pooltest_within F F df1 e(df_r)-df_u

* Examples 9-5 and 9-6
xtmg lp li, cce
pfirst ex9_5_ccemg li
xtdcce2 lp li, cr(lp li) pooled(li)
pfirst ex9_6_ccep li

* Example 9-8
xtunitroot llc lp, lags(2) trend
pnum ex9_8_llc stat r(tds)
xtunitroot fisher lp, dfuller lags(2) trend
pnum ex9_8_madwu stat r(P)
xtunitroot ips lp, lags(2) trend
pnum ex9_8_ips stat r(wtbar)

* Example 9-9
foreach v in li lp {
    gen d`v' = D.`v'
    gen l`v' = L.`v'
    forvalues k = 1/4 {
        gen ld`v'`k' = L`k'.d`v'
    }
}
foreach v in li lp {
    local name = cond("`v'" == "li", "income", "price")
    forvalues p = 1/4 {
        local rhs l`v'
        forvalues k = 1/`p' {
            local rhs `rhs' ld`v'`k'
        }
        preserve
        keep if !missing(d`v', l`v', ld`v'`p')
        bysort state (year): gen trend = _n
        unitres e d`v' `rhs' trend, id(state)
        pcd e, id(state) t(year)
        pnum ex9_9_`name'_adf`p' cd r(cd) mean_rho r(rho) mean_absrho r(absrho)
        restore
    }
}

* Example 9-9: CIPS
pescadf lp, lags(2) trunoff
pnum ex9_9_cips_lp cips r(tbar)
cipsx dlp, id(state) t(year) noconstant
pnum ex9_9_cips_dlp cips r(cips)
bysort year: egen double lp_bar = mean(lp)
bysort year: egen double li_bar = mean(li)
sort state year
unitres e_mg lp li lp_bar li_bar, id(state)
cipsx e_mg, id(state) t(year) noconstant
pnum ex9_9_cips_ccemg cips r(cips)
xtdcce2 lp li, cr(lp li) pooled(li)
gen double r0 = lp - _b[li]*li
unitres e_p r0 lp_bar li_bar, id(state)
cipsx e_p, id(state) t(year) noconstant
pnum ex9_9_cips_ccep cips r(cips)

* Example 9-3
use "$cm/RDSpillovers.dta", clear
xtset id year
bysort id (year): gen trend = _n
xtmg lny lnl lnk lnrd trend
pex ex9_3_mg
gen lag_lny = L.lny
preserve
keep if !missing(lag_lny)
bysort id (year): replace trend = _n
xtmg lny lag_lny lnl lnk lnrd trend
pex ex9_3_dmg
nlcom _b[lnrd]/(1 - _b[lag_lny])
file write pfile "ex9_3_lr,est," %21.0g (r(b)[1,1]) "," %21.0g (sqrt(r(V)[1,1])) _n
restore

* Example 9-7
xtdcce2 lny lnl lnk lnrd, cr(lny lnl lnk lnrd) pooled(lnl lnk lnrd)
pfirst ex9_7_ccep lnl lnk lnrd
pfirst ex9_7_ccep_unit lnl lnk lnrd

* Example 9-7: spurious regressions (draws from cm_data.sim_ch09_spurious)
import delimited "$cm/sim_ch09_spurious.csv", clear
sort exp rep t
gen double y = ey
gen double x = ex
gen rho = cond(exp == "r02", 0.2, 1)
by exp rep: replace y = y + rho*y[_n-1] if _n > 1
by exp rep: replace x = x + rho*x[_n-1] if _n > 1
capture program drop q7
program define q7, rclass
    * type-7 quantile (R's default) of variable t at probability p
    args p
    sort t
    local h = (_N - 1)*`p' + 1
    local lo = floor(`h')
    return scalar q = t[`lo'] + (`h' - `lo')*(t[`lo' + 1] - t[`lo'])
end
foreach e in r02 r1 {
    preserve
    keep if exp == "`e'"
    statsby b = _b[x] se = _se[x], by(rep) clear nodots: regress y x
    gen t = b/se
    q7 0.025
    local q1 = r(q)
    q7 0.975
    local q2 = r(q)
    gen gt2 = abs(t) > 2
    summarize gt2, meanonly
    pnum ex9_7_spurious_`e' q025 `q1' q975 `q2' share_gt2 r(mean)
    restore
}
keep if exp == "df"
by exp rep: gen double Dy = y - y[_n-1]
by exp rep: gen double Ly = y[_n-1]
statsby b = _b[Ly] se = _se[Ly], by(rep) clear nodots: regress Dy Ly
gen lt = b/se < -1.64
summarize lt, meanonly
pnum ex9_7_df share_lt164 r(mean)
parity_close
