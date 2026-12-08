* Ramirez-Hassan, Introduction to Bayesian Econometrics, Chapter 4 (ch04.do).
clear all
do bh_setup.do
parity_open ch04

* 4.1.1 Poisson change point: exact posterior by enumeration over k
import delimited using "$app/MiningDataCarlin.csv", clear asdouble case(preserve)
mata:
y = st_data(., "Count"); yr = st_data(., "year")
N = rows(y); k = (1::N)
cs = runningsum(y)
a1 = 0.5 :+ cs; b1 = 1 :+ k
a2 = 0.5 :+ (cs[N] :- cs); b2 = 1 :+ N :- k
lp = lngamma(a1) - a1:*ln(b1) + lngamma(a2) - a2:*ln(b2)
pk = exp(lp :- max(lp)); pk = pk/sum(pk)
m = .; w = .; maxindex(pk, 1, m, w)
st_matrix("R", (sum(pk:*a1:/b1), sum(pk:*a2:/b2), sum(pk:*k), m[1], pk[m[1]], yr[m[1]]))
end
matrix colnames R = theta1_mean theta2_mean k_mean k_mode p_k_mode year_mode
pmat ex4_1_exact R

parity_close
