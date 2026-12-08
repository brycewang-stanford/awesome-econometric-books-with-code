* Rosenbaum, Design of Observational Studies, Chapter 9 (Tables 9.5, 9.6) and
* Table 11.1: distance matrices for the welders of Costa et al.
clear all
do dos_setup.do
do dosdist.do
parity_open ch09

import delimited using "$csv/costa.csv", clear asdouble
gen z = welder == "Y"
gen aa = race == "A"
gen smk = smoker == "Y"
drop smoker
rename smk smoker
logit z age aa smoker
pex ex9_5_ps
predict double p, pr
egen double r_age = rank(age)
egen double r_aa = rank(aa)
egen double r_smoker = rank(smoker)
mata:
z = st_data(., "z"); X = st_data(., "age aa smoker"); p = st_data(., "p")
D = dos_mahal(z, X)
st_matrix("M", D[., 1..6])
Dc = dos_addcaliper(D, z, p, .5, 1000)
st_matrix("MC", Dc[., 1..6])
st_matrix("MA", dos_addalmostexact(D, z, st_data(., "smoker"), 10)[., 1..6])
F = dos_fine(Dc, z, st_data(., "aa"), 1)
st_matrix("F", F[., 1..6])
S = dos_smahal(z, st_data(., "r_age r_aa r_smoker"))
st_matrix("S", S[., 1..6])
st_matrix("SC", dos_addcaliper(S, z, p, .5, 1000)[., 1..6])
st_numscalar("nF", rows(F))
end
pmat ex9_5_mahal M
pmat ex9_5_caliper MC
pmat ex9_5_almostexact MA
pmat ex9_6_smahal S
pmat ex9_6_smahal_caliper SC
pmat ex11_1_fine F
psc ex11_1_fine_rows nF
parity_close
