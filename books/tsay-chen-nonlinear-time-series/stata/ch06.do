* Tsay and Chen, Nonlinear Time Series Analysis, Chapter 6 (ch06.do).
clear all
do nts_setup.do
parity_open ch06

ldcsv FF_example
local X mkt_rf smb hml mom

* 6.3 Fama-French-Carhart regression over the whole sample
regress y `X'
pex ex6_3_ff_ols

* 6.3 Three-year regressions a year apart: 63 windows (as rolling,
* window(36) stepsize(12)), each coefficient named w<window>_<term>
local w 0
forvalues s = 1(12)745 {
    local ++w
    quietly regress y `X' in `s'/`=`s'+35'
    foreach v in `X' _cons {
        local nm = cond("`v'" == "_cons", "cons", "`v'")
        file write pfile "ex6_3_ff_rolling,w`w'_`nm'," %21.0g (_b[`v']) "," %21.0g (_se[`v']) _n
    }
}
file write pfile "ex6_3_ff_rolling,_N," %21.0g (`w') "," _n

parity_close
