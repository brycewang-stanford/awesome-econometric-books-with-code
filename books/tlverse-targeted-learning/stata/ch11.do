* Targeted Learning in R (tlverse handbook), draft Chapter 11: Kaplan-Meier context.
do tl_setup.do
parity_open ch11
import delimited using "$tl/veteran.csv", clear asdouble varnames(1)
stset time, failure(status)
tempfile km
sts list, by(trt) at(1/10) saving(`km')
use `km', clear
list
forvalues a = 0/1 {
    forvalues t = 1/10 {
        quietly summarize survivor if trt == `a' & time == `t'
        local sv = r(mean)
        quietly summarize std_err if trt == `a' & time == `t'
        pbse ex11_1 S`a'_`t' `sv' r(mean)
    }
}
parity_close
