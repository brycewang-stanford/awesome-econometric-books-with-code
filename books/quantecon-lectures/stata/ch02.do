* QuantEcon intro series, "Maximum Likelihood Estimation" (ch02.do).
clear all
do qel_setup.do
parity_open ch02

* 2.1 Poisson: goals per match, lambda-hat = exp(_cons) = sample mean
import delimited using "$csv/epl_match_goals.csv", clear asdouble case(preserve)
gen double goals = home_goals + away_goals
poisson goals
pex sec2_1
quietly summarize goals
pnum sec2_1_lambda lam exp(_b[_cons]) mean r(mean) ll e(ll)

* 2.2 Normal: heights of US adult women; sigma-hat with divisor n
import delimited using "$csv/us_adult_heights.csv", clear asdouble case(preserve)
keep if sex == "female"
quietly summarize height_cm
scalar n = r(N)
scalar mu = r(mean)
scalar sig = r(sd) * sqrt((r(N) - 1) / r(N))
gen double dev2 = (height_cm - mu)^2
quietly summarize dev2
scalar ll = -n/2*ln(2*_pi) - n*ln(sig) - r(sum)/(2*sig^2)
pnum sec2_2 mu_hat mu sigma_hat sig ll ll n n

parity_close
