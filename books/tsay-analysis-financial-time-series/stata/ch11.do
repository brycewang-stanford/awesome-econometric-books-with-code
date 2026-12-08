* Tsay, Analysis of Financial Time Series, 3rd ed., Chapter 11 (ch11.do).
clear all
do af_setup.do
parity_open ch11

* 11.1 local trend model of the log realised volatility of Alcoa
import delimited using "$csv/aa-3rv.csv", clear asdouble
gen t = _n
tsset t
foreach c in rv10 rv5 rv20 {
    gen double y = ln(`c')
    ucm y, model(llevel)
    file write pfile "sec11_1_llevel_`c',var_obs," %21.0g (_b[/var(y)]) ",0" _n
    file write pfile "sec11_1_llevel_`c',var_level," %21.0g (_b[/var(level)]) ",0" _n
    drop y
}

parity_close
