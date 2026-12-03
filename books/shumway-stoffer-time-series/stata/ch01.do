* Shumway and Stoffer (5e), Chapter 1 -- sample autocorrelations and cross
* correlations (ch01.do). The simulated draws are NumPy draws written by
* ch01_characteristics.py (run it first).
clear all
do ss_setup.do
parity_open ch01

* Example 1.26
ssload soirec
pacf ex1_26 soi 6

* Example 1.29
pacf ex1_29_soi soi 48
pacf ex1_29_rec rec 48
pccf ex1_29_ccf soi rec 48

* Property 1.2: mean and sd of the lag 1-20 sample ACFs of 1000 samples
mata:
real colvector acf_all(real matrix X, real scalar H)
{
    real matrix A
    real colvector x
    real scalar j, h, c0
    A = J(H, cols(X), .)
    for (j = 1; j <= cols(X); j++) {
        x = X[., j] :- mean(X[., j])
        c0 = x' * x
        for (h = 1; h <= H; h++) A[h, j] = (x[|h + 1 \ rows(x)|]' * x[|1 \ rows(x) - h|]) / c0
    }
    return(vec(A))
}
end
foreach d in norm gamma {
    import delimited using "$sim/prop12_`d'.csv", clear asdouble
    mata: a = acf_all(st_data(., .), 20)
    mata: st_numscalar("m_`d'", mean(a)); st_numscalar("s_`d'", sqrt(variance(a)))
}
pnum sec1_2_white mean_norm m_norm sd_norm s_norm mean_gamma m_gamma sd_gamma s_gamma

* Example 1.27
import delimited using "$sim/coin.csv", clear asdouble
gen t = _n
tsset t
gen y = 5 + x - 0.5*L.x
drop in 1
replace t = _n
tsset t
preserve
keep in 1/10
pacf ex1_27_y10 y 4
restore
pacf ex1_27_y100 y 4

* Example 1.30
import delimited using "$sim/ex1_30.csv", clear asdouble
tsset t
gen X = 0.02*t + 2*e1
gen Y = 0.01*t + e2
regress Y t
predict double dY, residuals
pccf ex1_30_xy X Y 20
pccf ex1_30_xdy X dY 20

parity_close
