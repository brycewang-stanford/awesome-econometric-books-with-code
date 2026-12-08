* Rosenbaum, Design of Observational Studies, Chapter 14 (Dynarski), Tables 14.2-14.4.
clear all
do dos_setup.do
do dosdist.do
parity_open ch14

import delimited using "$csv/dynarski.csv", clear asdouble
tabulate zb
count if zb == 0
local n0 = r(N)
count if zb == 1
pnum ex14_2_tab not_deceased `n0' deceased r(N)
logit zb faminc incmiss black hisp afqtpct edmissm edm female
pex ex14_3_ps
predict double p, pr
foreach v in faminc incmiss black hisp afqtpct edmissm edm female {
    egen double r_`v' = rank(`v')
}
mata:
z = st_data(., "zb"); p = st_data(., "p")
S = dos_smahal(z, st_data(., "r_faminc r_incmiss r_black r_hisp r_afqtpct r_edmissm r_edm r_female"))
st_matrix("S", S[., 1..5])
st_matrix("SC", dos_addcaliper(S, z, p, .2, 1000)[., 1..5])
end
pmat ex14_3_smahal S
pmat ex14_4_caliper SC
parity_close
