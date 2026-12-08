* Henderson and Parmeter, Chapter 4 -- Stata reference run for ch04_density_testing.py
clear all
do anp_setup.do
parity_open ch04

capture program drop kdesorted
program define kdesorted
    * kdesorted <id> <expression> [if]: Gaussian KDE at the sorted values, 1.06 sd n^(-1/5)
    syntax anything [if]
    gettoken id expr : anything
    preserve
    marksample touse, novarlist
    quietly keep if `touse'
    quietly gen double xx = `expr'
    sort xx
    quietly summarize xx
    local h = 1.06 * r(sd) * r(N)^(-0.2)
    kdensity xx, kernel(gaussian) bwidth(`h') at(xx) generate(f) nograph
    pvec `id' f
    restore
end

hpdata
gen double yy = y / l
gen double kk = k / l
gen double hh = h / l / l
quietly summarize yy
local ym = r(mean)
foreach v in yy kk hh {
    quietly summarize `v' if year == 2005
    local `v'05 = r(mean)
}
kdesorted sec4_6_y1960 yy/`ym' if year == 1960
kdesorted sec4_6_y2005 yy/`ym' if year == 2005
kdesorted sec4_6_oecd yy/`ym' if region == 1
kdesorted sec4_6_nonoecd yy/`ym' if region != 1
kdesorted sec4_6_norm_y yy/`yy05' if year == 2005
kdesorted sec4_6_norm_k kk/`kk05' if year == 2005
kdesorted sec4_6_norm_h hh/`hh05' if year == 2005
kdesorted sec4_6_sym_y yy/`yy05'-1 if year == 2005

parity_close
