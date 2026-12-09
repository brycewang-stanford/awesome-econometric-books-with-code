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

* 2.3 Gamma: house prices (thousands of dollars), ML from the moment estimates
import delimited using "$csv/ames_house_prices.csv", clear asdouble case(preserve)
gen double price_k = price / 1000
quietly summarize price_k
scalar m = r(mean)
scalar v = r(Var) * (r(N) - 1) / r(N)
scalar a_mom = m^2 / v
scalar s_mom = v / m
pnum sec2_3_mom a_mom a_mom s_mom s_mom
mlexp ((({a}-1)*ln(price_k) - price_k/{s} - {a}*ln({s}) - lngamma({a}))), ///
    from(a=`=a_mom' s=`=s_mom')
pnum sec2_3 a _b[a:_cons] s _b[s:_cons] se_a _se[a:_cons] se_s _se[s:_cons] ll e(ll)

parity_close
