* Mitchell (2021), Chapter 4 -- continuous predictors: piecewise models.
clear all
do ivrm_setup.do
parity_open ch04
use "$iv/gss_ivrm", clear
keep if !missing(realrinc, educ, age)
mkspline ed1 12 ed2 = educ
generate double ed12 = max(educ-12, 0)
generate double ed16 = max(educ-16, 0)
mkspline s1 12 s2 16 s3 = educ

* 4.2 one knot
regress realrinc ed1 ed2 age i.female
pex sec4_2_spline
lincom ed2 - ed1
plc sec4_2_change
regress realrinc educ ed12 age i.female
pex sec4_2_marginal

* 4.3 two knots
regress realrinc s1 s2 s3 age i.female
pex sec4_3_spline
plcs sec4_3_changes "s2 - s1" "s3 - s2"

* 4.4 one knot, one jump
regress realrinc educ hsgrad ed12 age i.female
pex sec4_4_jump
lincom educ + ed12
plc sec4_4_after

* 4.5 two knots, two jumps
regress realrinc educ hsgrad ed12 cograd ed16 age i.female
pex sec4_5_jumps
estimates store m45
plcs sec4_5_slopes "educ + ed12" "educ + ed12 + ed16"

* 4.6 predicted values at the knots
estimates restore m45
margins, at(educ=8 hsgrad=0 ed12=0 cograd=0 ed16=0) at(educ=12 hsgrad=1 ed12=0 cograd=0 ed16=0) ///
    at(educ=14 hsgrad=1 ed12=2 cograd=0 ed16=0) at(educ=16 hsgrad=1 ed12=4 cograd=1 ed16=0) ///
    at(educ=20 hsgrad=1 ed12=8 cograd=1 ed16=4)
pmg sec4_6_margins

* 4.7 knot search
local args
local best = .
local bestr = .
forvalues k = 8/18 {
    capture drop edk
    generate double edk = max(educ-`k', 0)
    quietly regress realrinc educ edk age i.female
    scalar r`k' = e(rmse)
    local args `args' k`k' r`k'
    if e(rmse) < `bestr' {
        local bestr = e(rmse)
        local best = `k'
    }
}
pnum sec4_7_rmse `args' best `best'
* the knot as a parameter (nl): a local minimum between each pair of whole
* years of education, so start at 8.5, 9.5, ..., 17.5 and keep the smallest
* residual sum of squares
local bestrss = .
forvalues k = 8/17 {
    local k0 = `k' + .5
    capture drop edk
    generate double edk = max(educ-`k0', 0)
    quietly regress realrinc educ edk age female
    quietly nl (realrinc = {b0} + {b1}*educ + {b2}*(educ-{k})*(educ>{k}) + {b3}*age + {b4}*female), initial(b0 `=_b[_cons]' b1 `=_b[educ]' b2 `=_b[edk]' k `k0' b3 `=_b[age]' b4 `=_b[female]')
    if e(rss) < `bestrss' {
        local bestrss = e(rss)
        estimates store nlbest
    }
}
estimates restore nlbest
nl
foreach p in b0 b1 b2 k b3 b4 {
    file write pfile "sec4_7_nl,`p'," %21.0g (_b[/`p']) "," %21.0g (_se[/`p']) _n
}
file write pfile "sec4_7_nl,_N," %21.0g (e(N)) "," _n

parity_close
