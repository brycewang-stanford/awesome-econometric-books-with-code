* Tsay, Multivariate Time Series Analysis with R and Financial Applications,
* Chapter 5 -- unit roots and cointegration (rcommands_ch5.txt).
clear all
do mts_setup.do
parity_open ch05

capture program drop padf
program define padf
    * padf <id> <var> <lags> [noconstant|trend]
    args id v l opt
    quietly dfuller `v', lags(`l') `opt'
    pnum `id' Zt r(Zt) N r(N)
    if !missing(r(p)) pnum `id' p r(p)
end

* 5.1 U.S. log GDP
import delimited using "$csv/q-ungdp-4812.csv", clear asdouble
gen t = _n
tsset t
padf ex5_1_adf_nc gdp 3 noconstant
padf ex5_1_adf_c gdp 3
padf ex5_1_adf_ct gdp 3 trend
pperron gdp, lags(5)
pnum ex5_1_pp Zrho r(Zrho) Zt r(Zt) p r(pval)

* 5.5 Aaa and Baa yields
import delimited using "$csv/m-bnd.csv", clear asdouble
rename (v4 v5) (aaa baa)
gen t = _n
tsset t
varsoc aaa baa, maxlag(13)
pvarsoc ex5_5_bnd_varsoc
pmtsorder ex5_5_bnd_mts 2 609
padf ex5_5_adf_aaa aaa 3
padf ex5_5_adf_baa baa 2
vecrank aaa baa, lags(2) max
pvecrank ex5_5_cajo 2
vec aaa baa, lags(2) rank(1)
pvar ex5_5_vec D_aaa D_baa
pbeta ex5_5_vec_beta
gen double w = aaa - 0.886*baa
padf ex5_5_adf_w w 3
* ECMvar1's data: differences padded with a zero, w demeaned, sample t >= p
gen double daaa = cond(_n == 1, 0, D.aaa)
gen double dbaa = cond(_n == 1, 0, D.baa)
quietly summarize w
gen double wd = w - r(mean)
regress daaa L.wd L(1/2).daaa L(1/2).dbaa if t >= 3, noconstant
pex ex5_5_ecm1_aaa
regress dbaa L.wd L(1/2).daaa L(1/2).dbaa if t >= 3, noconstant
pex ex5_5_ecm1_baa
vec aaa baa, lags(3) rank(1) trend(none)
pvar ex5_5_ecmvar D_aaa D_baa
pbeta ex5_5_ecmvar_beta

* 5.6 four macro series
import delimited using "$csv/q-4macro.csv", clear asdouble
gen double lnm1 = ln(m1sk)
replace rgnp = ln(rgnp)
gen t = _n
tsset t
varsoc rgnp tb3m lnm1 gs10, maxlag(13)
pvarsoc ex5_6_macro_varsoc
vecrank rgnp tb3m lnm1 gs10, lags(5) max
pvecrank ex5_6_cajo_c 4
vecrank rgnp tb3m lnm1 gs10, lags(5) trend(rconstant) max
pvecrank ex5_6_cajo_rc 4
gen double w1 = rgnp - 0.282*tb3m - 0.792*lnm1 + 0.313*gs10
gen double w2 = rgnp - 0.78*tb3m - 0.673*lnm1 + 0.773*gs10
padf ex5_6_adf_w1 w1 6
padf ex5_6_adf_w2 w2 6
foreach x in rgnp tb3m lnm1 gs10 {
    gen double d`x' = cond(_n == 1, 0, D.`x')
}
foreach x in rgnp tb3m lnm1 gs10 {
    regress d`x' L.w1 L.w2 L(1/5).drgnp L(1/5).dtb3m L(1/5).dlnm1 L(1/5).dgs10 if t >= 6
    pex ex5_6_ecm1_`x'
}

parity_close
