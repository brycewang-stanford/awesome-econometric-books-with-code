* Cunningham, Causal Inference: The Mixtape (2021), Chapter 8 -- Stata reference run.
* The book's code (sasp.do) plus the export lines. The book's loops lack their
* braces ({ }); they are restored here.
version 18
clear
set more off
adopath + "../../../tools/stata"
if "$mixtape" == "" global mixtape "https://github.com/scunning1975/mixtape/raw/master"
parity_open ch08

* 8.1 Sex workers' earnings and condom use (sasp.do)
use "$mixtape/sasp_panel.dta", clear
tsset id session
local xs lnw age asq bmi hispanic black other asian schooling cohab married divorced separated age_cl unsafe llength reg asq_cl appearance_cl provider_second asian_cl black_cl hispanic_cl othrace_cl hot massage_cl
foreach x of local xs {
    drop if `x' == .
}
bysort id: gen s = _N
keep if s == 4
foreach x of local xs {
    egen mean_`x' = mean(`x'), by(id)
    gen demean_`x' = `x' - mean_`x'
    drop mean*
}
local rhs age asq bmi hispanic black other asian schooling cohab married divorced separated age_cl unsafe llength reg asq_cl appearance_cl provider_second asian_cl black_cl hispanic_cl othrace_cl hot massage_cl

* Pooled OLS
xi: reg lnw `rhs', robust
pex ex8_1_pooled
* Fixed effects
xi: xtreg lnw `rhs', fe i(id) robust
pex ex8_1_fe
* Demeaned OLS
local drhs
foreach x of local rhs {
    local drhs `drhs' demean_`x'
}
reg demean_lnw `drhs', robust cluster(id)
pex ex8_1_demeaned

parity_close
