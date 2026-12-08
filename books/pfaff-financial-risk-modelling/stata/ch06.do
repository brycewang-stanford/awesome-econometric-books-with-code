* Pfaff, Financial Risk Modelling and Portfolio Optimization with R, Chapter 6 (ch06.do).
clear all
do pf_setup.do
parity_open ch06

* Listing 6.1: HWP daily log returns x 100, normal benchmark
import delimited using "$csv/DowJones30.csv", clear asdouble case(preserve)
gen double yret = 100 * (ln(HWP) - ln(HWP[_n-1]))
drop in 1
summarize yret
pnum ex6_1_normal N r(N) mean r(mean) sd r(sd)

* Listing 6.2: normal and empirical VaR and ES, p = 0.001 ... 0.05
mata:
x = sort(st_data(., "yret"), 1)
n = rows(x)
p = 0.001 :+ (0::49) * 0.001
m = mean(x)
s = sqrt(variance(x))
vn = abs(m :+ s * invnormal(p))
h = (n - 1) * p :+ 1
lo = floor(h)
ve = abs(x[lo] + (h - lo) :* (x[lo :+ 1] - x[lo]))
en = abs(m :- s * normalden(invnormal(1 :- p)) :/ p)
k = ceil(p * n)
ee = J(50, 1, .)
for (j = 1; j <= 50; j++) ee[j] = abs(mean(x[1..k[j]]))
st_matrix("VN", vn'); st_matrix("VE", ve'); st_matrix("EN", en'); st_matrix("EE", ee')
end
pvec ex6_2_var_nor v VN
pvec ex6_2_var_emp v VE
pvec ex6_2_es_nor v EN
pvec ex6_2_es_emp v EE

* Listing 6.4: QCOM weekly discrete losses (%), rolling 104-week normal VaR 99%
import delimited using "$csv/SP500.csv", clear asdouble case(preserve)
gen double L = -100 * (QCOM / QCOM[_n-1] - 1)
drop in 1
mata:
L = st_data(., "L")
nw = rows(L) - 103
V = J(nw, 1, .)
for (i = 1; i <= nw; i++) {
    w = L[i..i + 103]
    V[i] = invnormal(0.99) * sqrt(variance(w)) + mean(w)
}
ex = 0
for (i = 1; i < nw; i++) ex = ex + (L[i + 104] > V[i])
st_matrix("V", V')
st_numscalar("nw", nw); st_numscalar("nweeks", nw - 1); st_numscalar("ex", ex)
end
pvec ex6_4_var_nor v V
pnum ex6_4_backtest windows nw weeks nweeks exceed ex

parity_close
