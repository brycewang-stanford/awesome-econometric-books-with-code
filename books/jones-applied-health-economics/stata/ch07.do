* Jones, Rice, Bago d'Uva and Balia, Applied Health Economics (2nd ed.), Chapter 7
* (original/AHE_2ed_Ch_7.do): health and retirement, discrete-time hazards (men).
clear all
do ahe_setup.do
parity_open ch07

use "$dd/AHE_2ed_Ch_7.dta", clear
drop if male ~= 1
* the book writes civlocgov, which Stata expands to civlocgov0
global summvars "retired hlltyes sah4ex sah4gvg sah4fair sah4vpp shlltyes ssah4ex ssah4gvg ssah4fair ssah4vpp m2lnhinc HseOwn HseMort HseRent HseAuthAss marcoup deghdeg hndalev ocse everppenr everemppr privcomp0 civlocgov0 jbsecto0 lspjb"
psumm sec7_2_summ $summvars
psumm sec7_2_summ_ret0 $summvars if retired == 0
psumm sec7_2_summ_ret1 $summvars if retired == 1

* latent health stock from an ordered probit of SAH on specific health problems
oprobit hlstatc4 hlparms hlpsee hlphear hlpskin hlpchest hlpheart hlpstom hlpdiab hlpanx hlpalch hlpepil hlpmigr hlpothr
pex sec7_3_oprobit
pnum sec7_3_oprobit_cuts cut1 _b[/cut1] cut2 _b[/cut2] cut3 _b[/cut3] cut1_se _se[/cut1] cut2_se _se[/cut2] cut3_se _se[/cut3]
predict sahlat if e(sample), xb
sort pid wavenum
by pid: gen lsahlat = sahlat[_n-1]
by pid: gen lhlltyes = hlltyes[_n-1]
by pid: gen sahlat0 = sahlat[1]
by pid: gen hlltyes0 = hlltyes[1]

xtset pid wavenum
sort pid wavenum
drop age0
by pid: gen age0 = age[1]
gen time = age0+wavenum-1
drop if time >= 65 | age >= 65
gen risk50 = 50
stset time, id(pid) failure(retired == 1) origin(risk50) enter(age0)
quietly count if _st == 1
pnum sec7_4_stset at_risk r(N)
quietly count if _d == 1
pnum sec7_4_stset retirements r(N)
quietly summ _t if _st == 1
pnum sec7_4_stset t_mean r(mean)

* Kaplan-Meier: proportion not retired, by health limitation at wave 1
tempvar S
sts generate `S' = s, by(hlltyes0)
foreach g in 0 1 {
    foreach t in 4 6 8 10 12 14 {
        quietly summarize `S' if _t <= `t' & _st == 1 & hlltyes0 == `g'
        local s = cond(r(N) == 0, 1, r(min))
        pnum sec7_4_km S`g'_`t' `s'
    }
}

* discrete-time hazards with age dummies
forvalues k = 50/64 {
    gen age`k' = age == `k'
}
drop if _d == .
global xvars "lspjb marcoup deghdeg hndalev ocse lHseMort lHseAuthAss lHseRent m2lnhinc everppenr everemppr privcomp0 civlocgov0 jbsecto0 NorthE NorthW SouthW London Midland Scot Wales"
cloglog _d lhlltyes hlltyes0 shlltyes $xvars age53-age64, nolog
pex sec7_5_cloglog
estat ic
matrix S = r(S)
pnum sec7_5_cloglog_ic ll S[1,3] aic S[1,5] bic S[1,6]
glm _d lhlltyes hlltyes0 shlltyes $xvars age53-age64, f(bin) l(cloglog)
pex sec7_5_glm
* the book: xtcloglog ..., re. It stops 1.5e-8 below the maximum (ll -457.4777757266 against
* -457.4777757120), also with the tight tolerances. mecloglog fits the
* same model with the same rule (12 mean-variance adaptive points) and reaches it; that fit is exported.
* Neither is the book's default run: the tolerances are tightened
local tight tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12)
xtcloglog _d lhlltyes hlltyes0 shlltyes $xvars age53-age64, re nolog `tight'
mecloglog _d lhlltyes hlltyes0 shlltyes $xvars age53-age64 || pid:, intpoints(12) nolog `tight'
foreach v in lhlltyes hlltyes0 shlltyes $xvars age53 age54 age55 age56 age57 age58 age59 age60 age61 age62 age63 age64 _cons {
    file write pfile "sec7_5_xtcloglog,`v'," %21.0g (_b[`v']) "," %21.0g (_se[`v']) _n
}
file write pfile "sec7_5_xtcloglog,_N," %21.0g (e(N)) "," _n
estat ic
matrix S = r(S)
local v2 = _b[/var(_cons[pid])]
local v2se = _se[/var(_cons[pid])]
pnum sec7_5_xtcloglog_aux ll S[1,3] aic S[1,5] bic S[1,6] lnsig2u ln(`v2') lnsig2u_se `v2se'/`v2'

* conditional on no health limitation at wave 1
drop if hlltyes0 == 1
cloglog _d lhlltyes shlltyes $xvars age53-age64
pex sec7_5_cloglog_cond
estat ic
matrix S = r(S)
pnum sec7_5_cloglog_cond_ic ll S[1,3] aic S[1,5] bic S[1,6]
xtcloglog _d lhlltyes shlltyes $xvars age53-age64, re nolog `tight'
pex sec7_5_xtcloglog_cond
estat ic
matrix S = r(S)
pnum sec7_5_xtcloglog_cond_aux ll S[1,3] aic S[1,5] bic S[1,6] lnsig2u _b[/lnsig2u] lnsig2u_se _se[/lnsig2u]

parity_close
