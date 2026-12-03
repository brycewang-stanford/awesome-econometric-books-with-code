* Brooks, Chapter 24 -- Fama-MacBeth (ch24.do)
clear all
do bf_setup.do
parity_open ch24
use "$bf/monthlyfactors.dta", clear
gen m = monthly(month, "YM")
keep if m >= tm(1980m10) & m <= tm(2010m12)
keep m smb hml umd rmrf rf
tempfile fac
save `fac'
use "$bf/vw_sizebm_25groups.dta", clear
gen m = monthly(month, "YM")
drop month
merge 1:1 m using `fac', keep(match) nogenerate
ds m smb hml umd rmrf rf, not
local P `r(varlist)'
foreach v of varlist `P' smb hml umd rmrf rf {
    replace `v' = 100*`v'
}
foreach v of local P {
    replace `v' = `v' - rf
}
* first stage
local k = 0
foreach v of local P {
    local ++k
    quietly regress `v' smb hml umd rmrf
    foreach f in smb hml umd rmrf {
        gen double b_`f'_`k' = _b[`f'] in 1
        pnum sec24_1_betas `v'_`f' _b[`f']
    }
    rename `v' ret`k'
}
* second stage: one cross-section regression per month
keep m ret* b_*
reshape long ret b_smb_ b_hml_ b_umd_ b_rmrf_, i(m) j(port)
foreach f in smb hml umd rmrf {
    bysort port (m): replace b_`f'_ = b_`f'_[1]
}
local NT = _N
statsby _b, by(m) clear nodots: regress ret b_smb_ b_hml_ b_umd_ b_rmrf_
local T = _N
foreach f in smb hml umd rmrf {
    quietly summarize _b_b_`f'_
    file write pfile "sec24_2_fmb,b_`f'," %21.0g (r(mean)) "," %21.0g (r(sd)/sqrt(r(N))) _n
}
quietly summarize _b_cons
file write pfile "sec24_2_fmb,_cons," %21.0g (r(mean)) "," %21.0g (r(sd)/sqrt(r(N))) _n
* N: portfolio-months, as sp.fama_macbeth counts them
file write pfile "sec24_2_fmb,_N," %21.0g (`NT') "," _n
parity_close
