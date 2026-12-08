* Greene, Econometric Analysis (8th ed.), Chapter 19 (ch19.do).
clear all
do gr_setup.do
parity_open ch19

* 19.1 Fair's affairs, Tobit
grload F18.1
tobit Y Z2 Z3 Z5 Z7 Z8, ll(0)
pall sec19_1

* 19.2 hours of work, Tobit and truncated regression
grload F5.1
generate double NWINC = (FAMINC - WHRS*WW)/1000
tobit WHRS KL6 K618 WA WE NWINC, ll(0)
pall sec19_2_tobit
truncreg WHRS KL6 K618 WA WE NWINC if WHRS > 0, ll(0)
pall sec19_2_trunc

* 19.3 Heckman
generate double lnw = ln(WW) if LFP == 1
generate double AX2 = AX^2
generate double WA2 = WA^2
generate double FAMINC10 = FAMINC/10000
generate KIDS = (KL6 + K618) > 0
heckman lnw AX AX2 WE CIT, select(LFP = WA WA2 FAMINC10 WE KIDS) twostep
* sp.heckman's two-step result has the wage equation and lambda only
pkeep sec19_3_twostep lnw /mills
heckman lnw AX AX2 WE CIT, select(LFP = WA WA2 FAMINC10 WE KIDS)
pall sec19_3_ml

* 19.4 Swiss railroads, time-invariant inefficiency
grload F19.1
xtset RAILROAD YEAR
* half-normal inefficiency (mu = 0), as sp.xtfrontier's default; Stata's ti
* model is truncated normal unless mu is constrained
constraint 2 [mu]_cons = 0
xtfrontier LNCT LNQP LNQF LNPL LNPK, ti cost constraints(2)
pex sec19_4
pnum sec19_4_sigma sigma_u e(sigma_u) sigma_v e(sigma_v)

* 19.5 strike durations
grload F19.2
stset T
streg PROD, dist(weibull) time
pall sec19_5_weibull
streg PROD, dist(exponential) time
pall sec19_5_exponential
streg PROD, dist(lognormal) time
pall sec19_5_lognormal

* 19.6 LaLonde, propensity score matching
grload F19.3
local px AGE AGE2 EDUC EDUC2 MARR BLACK HISP RE74 RE75 RE742 RE752 BLACKU74
logit T `px'
pex sec19_6_pscore
teffects psmatch (RE78) (T `px', logit), atet
psc sec19_6_att _b[ATET:r1vs0.T]

parity_close
