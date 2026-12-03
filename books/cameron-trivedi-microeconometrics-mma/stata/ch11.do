* Cameron and Trivedi, Chapter 11.3 -- the bootstrap: an exponential
* regression with 50 observations and 999 resamples (mma11p1boot.do).
clear all
do mma_setup.do
parity_open ch11

infile y x z using "$mma/mma11p1boot.asc", clear
* ereg (the book's Stata 8 command) = streg, dist(exp) in the log-time metric
stset y
streg x z, dist(exp) time
pex sec11_3_ereg
local bx = _b[x]
local bz = _b[z]
local sex = _se[x]
local sez = _se[z]
* the resamples are the shared draws of mma_sim.py
pbootw ch11_ereg
tempname bb
tempfile bres
postfile `bb' double(bx bz sex sez) using `bres'
forvalues r = 1/999 {
    quietly stset y [fweight=w`r']
    capture quietly streg x z, dist(exp) time
    if _rc == 0 {
        post `bb' (_b[x]) (_b[z]) (_se[x]) (_se[z])
    }
    else post `bb' (.) (.) (.) (.)
}
postclose `bb'
use `bres', clear
summarize bx
local sebx = r(sd)
summarize bz
local sebz = r(sd)
pnum sec11_3_boot_se se_bx `sebx' se_bz `sebz' n_valid r(N)
_pctile bz, p(2.5 97.5)
pnum sec11_3_percentile_ci_z lo r(r1) hi r(r2)
gen tz = (bz - `bz')/sez
_pctile tz, p(2.5 97.5)
pnum sec11_3_percentile_t_z t_lo r(r1) t_hi r(r2) lo `bz'+r(r1)*`sez' hi `bz'+r(r2)*`sez'
gen abstz = abs(tz)
_pctile abstz, p(95)
pnum sec11_3_symmetric_t_z t95 r(r1) wald_boot_se `bz'/`sebz'

parity_close
