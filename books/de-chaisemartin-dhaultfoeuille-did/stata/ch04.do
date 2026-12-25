* de Chaisemartin and D'Haultfoeuille, Chapter 4 with Moser and Voena (2012):
* relaxing parallel trends -- controls, interactive fixed effects, synthetic
* control and synthetic DID, and the Rambachan-Roth sensitivity analysis.
* The authors' Solutions/Moser and Voena 2012/solution.do, "Chapter 4", with
* every point estimate exported. Bootstrap standard errors are not compared:
* fect runs without -se- and sdid_event with vce(noinference), which give the
* same point estimates as the book's -se- and brep(200) runs.
clear all
do dd_setup.do
parity_open ch04

use "$dd/moser_voena_didtextbook.dta", clear

local pre reltimeminus1 reltimeminus2 reltimeminus3 reltimeminus4 reltimeminus5 reltimeminus6 ///
    reltimeminus7 reltimeminus8 reltimeminus9 reltimeminus10 reltimeminus11 reltimeminus12 ///
    reltimeminus13 reltimeminus14 reltimeminus15 reltimeminus16 reltimeminus17 reltimeminus18
local post reltimeplus1 reltimeplus2 reltimeplus3 reltimeplus4 reltimeplus5 reltimeplus6 reltimeplus7 ///
    reltimeplus8 reltimeplus9 reltimeplus10 reltimeplus11 reltimeplus12 reltimeplus13 reltimeplus14 ///
    reltimeplus15 reltimeplus16 reltimeplus17 reltimeplus18 reltimeplus19 reltimeplus20 reltimeplus21

*** 1) Estimators with controls
* TWFE event study with year x patents-in-1900 fixed effects
reghdfe patents reltimeminus* reltimeplus*, absorb(year#patents1900 treatmentgroup) cluster(subclass)
pvars ex4_1_es_controls `pre' `post'
test `pre'
pnum ex4_1_pretest F r(F) p r(p)
* Treatment group indicator and covariate are correlated
reg patents1900 treatmentgroup if year==1900
pex ex4_1_balance
* DID estimators with group-specific trends by patents in 1900
did_multiplegt_dyn patents subclass year twea, effects(21) placebo(18) trends_nonparam(patents1900) graph_off
pbv ex4_1_dcdh e(b) e(V)

*** 2) Interactive fixed effects
fect patents, treat(twea) unit(subclass) time(year) method("ife") r(4) tol(1e-4) cv
pnum ex4_2_cv r e(optimal_parameter)
fect patents, treat(twea) unit(subclass) time(year) method("ife") r(2) tol(1e-4)
matrix A=e(ATT)
pnum ex4_2_ife ATT A[1,1]
matrix S=e(ATTs)
* e(ATTs): one row per relative period (column 1), the ATT in column 3;
* rows 20 to 40 are periods 1 to 21 (the authors' figure code)
forvalues x = 1/21 {
    pnum ex4_2_ife_es t`x' S[`x'+19,3]
}

*** 3) Synthetic control
sdid_event patents subclass year twea, method("sc") vce(noinference)
matrix H=e(H)
pnum ex4_3_sc ATT H[1,1]
forvalues x = 1/21 {
    pnum ex4_3_sc_es t`x' H[`x'+1,1]
}
* Demeaned
bys subclass: egen pre_mean_temp=mean(patents) if year<=1918
bys subclass: egen pre_mean=mean(pre_mean_temp)
gen patents_demeaned=patents-pre_mean
sdid_event patents_demeaned subclass year twea, method("sc") vce(noinference)
matrix H=e(H)
pnum ex4_3_sc_demeaned ATT H[1,1]
forvalues x = 1/21 {
    pnum ex4_3_sc_demeaned_es t`x' H[`x'+1,1]
}

*** 4) Synthetic DID
sdid_event patents subclass year twea, vce(noinference)
matrix H=e(H)
pnum ex4_4_sdid ATT H[1,1]
forvalues x = 1/21 {
    pnum ex4_4_sdid_es t`x' H[`x'+1,1]
}
* Many control subclasses have exactly the same patents in every year up to 1918
* (6,912 subclasses, 2,259 different series). sdid's iterations meet exact ties
* between them, and rounding decides which one gets the weight: with the
* subclasses renumbered at random the ATT above is .30171 or .30185 instead of
* .30194. The total weight of each set of identical series is not affected.
* This row shares that total equally within the set, as the exact minimum of
* sdid's objective does, and recomputes the effects from sdid's own weights.
sdid patents subclass year twea, vce(noinference)
sort subclass year
mata:
Y   = rowshape(st_data(., "patents"), rows(uniqrows(st_data(., "subclass"))))
D   = rowshape(st_data(., "twea"), rows(Y))
id  = rowshape(st_data(., "subclass"), rows(Y))[., 1]
npre = 1918 - 1900 + 1
O   = st_matrix("e(omega)")
O   = sort(O[1..(rows(O) - 1), .], 2)
lam = st_matrix("e(lambda)")[1..npre, 1]
tr  = rowmax(D) :== 1
C   = select(Y, !tr)
assert(select(id, !tr) == O[., 2])
o   = order(C, 1..npre)
C   = C[o, .]
w   = O[o, 1]
i = 1
while (i <= rows(C)) {
    j = i
    while (j < rows(C) & C[min((j + 1, rows(C))), 1..npre] == C[i, 1..npre]) j++
    w[|i \ j|] = J(j - i + 1, 1, sum(w[|i \ j|]) / (j - i + 1))
    i = j + 1
}
gap = mean(select(Y, tr)) - w' * C
tau = gap[(npre + 1)..cols(gap)] :- gap[1..npre] * lam
st_matrix("T", (mean(tau'), tau))
end
pnum ex4_4_sdid_twins ATT T[1,1]
forvalues x = 1/21 {
    pnum ex4_4_sdid_twins t`x' T[1,`x'+1]
}

*** 5) Sensitivity analysis of Rambachan and Roth
gen reltimeminus0 = 0 // relative time 0 always 0, so that it is omitted
reghdfe patents reltimeminus18 reltimeminus17 reltimeminus16 reltimeminus15 reltimeminus14 reltimeminus13 reltimeminus12 reltimeminus11 reltimeminus10 reltimeminus9 reltimeminus8 reltimeminus7 reltimeminus6 reltimeminus5 reltimeminus4 reltimeminus3 reltimeminus2 reltimeminus1 reltimeminus0 reltimeplus*, absorb(year treatmentgroup) cluster(subclass)
honestdid, pre(1/19) post(20/40) delta(rm) mvec(1)
mata: st_matrix("HD", `s(HonestEventStudy)'.CI)
* row 1: the original CI; row 2: M = 1 (columns: M, lb, ub). The M = 1 bounds
* come from inverting tests over honestdid's internal grid (1000 points)
pnum ex4_5_honest_orig lb HD[1,2] ub HD[1,3]
psc ex4_5_rm1_lb HD[2,2]
psc ex4_5_rm1_ub HD[2,3]

parity_close
