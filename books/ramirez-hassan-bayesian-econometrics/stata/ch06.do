* Ramirez-Hassan, Introduction to Bayesian Econometrics, Chapter 6 (ch06.do).
* MCMC runs: 10,000 draws after 2,000 burn-in, rseed(10101).
clear all
set maxvar 10000
do bh_setup.do
parity_open ch06
local mc mcmcsize(10000) burnin(2000) rseed(10101)
* Stata's adaptive Metropolis-Hastings mixes slowly for the probit, ordered
* probit and tobit models: these run 50,000 draws after 10,000 (as the book's tobit)
local mclong mcmcsize(50000) burnin(10000) rseed(10101)

* 6.1 Gaussian linear model: football players
import delimited using "$app/1ValueFootballPlayers.csv", clear asdouble case(preserve)
gen double lvalue = ln(Value)
gen double lvc = ln(ValueCens)
local xs Perf Age Age2 NatTeam Goals Exp Exp2
regress lvalue `xs'
pex ex6_1_ols
bayes, gibbs prior({lvalue:}, normal(0, 1000)) prior({sigma2}, igamma(0.00025, 0.00025)) `mc': regress lvalue `xs'
pmcmc ex6_1

* 6.8 tobit, censored below at 13.82
tobit lvc `xs', ll(13.82)
pex ex6_8_mle
pnum ex6_8_sigma sigma_e sqrt(_b[/var(e.lvc)])
bayes, prior({lvc:}, normal(0, 1000)) prior({sigma2}, igamma(0.0005, 0.0005)) `mclong': tobit lvc `xs', ll(13.82)
pmcmc ex6_8

* 6.9 quantile regression
qreg lvc `xs', quantile(.5)
pex ex6_9_q50
qreg lvc `xs', quantile(.9)
pex ex6_9_q90

* 6.2 logit (simulated)
import delimited using "$sim/logit.csv", clear asdouble
logit y x2 x3
pex ex6_2_mle
bayes, prior({y:}, normal(0, 1000)) `mc': logit y x2 x3
pmcmc ex6_2

* 6.3 probit: hospitalisation
import delimited using "$app/2HealthMed.csv", clear asdouble case(preserve)
local x63 SHI Female Age Age2 Est2 Est3 Fair Good Excellent
probit Hosp `x63'
pex ex6_3_mle
* Stata's bayes: probit (adaptive MH) reaches an efficiency of only 0.0015 here
* even with 50,000 draws, so the reference is the book's own sampler (bayesm
* rbprobitGibbs, Albert-Chib data augmentation) written in Mata: 10,000 draws after 2,000.
do bh_gibbs.do
set seed 10101
gen double one = 1
mata: probitgibbs("Hosp", "`x63' one", 1, 10000, 2000)
gwrite ex6_3 `x63' _cons
drop one

* 6.6 ordered probit
local x66 `x63' PriEd HighEd VocEd UnivEd
oprobit MedVisPrevOr `x66'
pex ex6_6_mle
pex ex6_6_cuts, eq(/)
* bayes: oprobit mixes very slowly here (efficiency 0.0015 in 50,000 draws), so it is
* not the reference:
*   bayes, prior({MedVisPrevOr:}, normal(0, 1000)) prior({cut1} {cut2} {cut3} {cut4} {cut5}, flat): oprobit ...
* bh_gibbs.do samples the same posterior by independence Metropolis-Hastings, with the
* book's prior: N(0, 1) on the log distances between the cut points
matrix bml = e(b)
matrix Vml = e(V)
quietly levelsof MedVisPrevOr
assert "`r(levels)'" == "1 2 3 4 5 6"
mata: ordbayes("MedVisPrevOr", "`x66'", 1, 1000, 1, 20000, 1000)
gwrite ex6_6 `x66'

* 6.5 multinomial logit with alternative-specific attributes (long form)
import delimited using "$sim/mnl.csv", clear asdouble
clogit chosen a1 a2 a3 asc1 asc2 x4a1 x4a2, group(id)
pex ex6_5_mle
bayes, prior({chosen:}, normal(0, 1000)) `mclong': clogit chosen a1 a2 a3 asc1 asc2 x4a1 x4a2, group(id)
pmcmc ex6_5, params({chosen:})

* 6.7 negative binomial (simulated)
import delimited using "$sim/negbin.csv", clear asdouble
nbreg y x1 x2
pex ex6_7_mle
pnum ex6_7_alpha alpha_ml e(alpha)
bayes, prior({y:}, normal(0, 1000)) `mc': nbreg y x1 x2
pmcmc ex6_7, params({y:})

* 6.10 Bayesian bootstrap: weighted least squares on 2000 shared Dirichlet weight vectors
import delimited using "$sim/bootstrap_weights.csv", clear asdouble
mata: W = st_data(., .)
import delimited using "$sim/bootstrap.csv", clear asdouble
mata:
X = (J(st_nobs(), 1, 1), st_data(., ("x1", "x2")))
y = st_data(., "y")
S = cols(W)
B = J(S, 3, .)
for (s = 1; s <= S; s++) {
    w = W[., s]
    B[s, .] = (invsym(cross(X, w, X)) * cross(X, w, y))'
}
end
local n = _N
clear
getmata (b_cons b_x1 b_x2) = B
pdraws ex6_10 b_cons b_x1 b_x2, names(_cons x1 x2)
file write pfile "ex6_10,_N,`n'," _n
pdraws ex6_10_shared b_cons b_x1 b_x2, names(_cons x1 x2)
file write pfile "ex6_10_shared,_N,`n'," _n

parity_close
