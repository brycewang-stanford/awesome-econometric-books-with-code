* Common set-up of the reference runs: the parity helpers and the data cache
* (python hps_data.py downloads the data into it).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env HPS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/hansen-prob"
global hps "`cache'"

capture program drop cpsload
program define cpsload
    * the CPS extract as the R programs read it, with wage and experience
    import delimited using "$hps/cps09mar.csv", varnames(1) asdouble clear
    gen double wage = earnings/(hours*week)
    gen double lwage = ln(wage)
    gen double experience = age - education - 6
end

capture program drop pvec
program define pvec
    * pvec <id> <prefix> <matrix>: export the elements of a row or column
    * vector as terms <prefix>1, <prefix>2, ...
    args id prefix M
    local k = max(rowsof(`M'), colsof(`M'))
    forvalues j = 1/`k' {
        if rowsof(`M') >= colsof(`M') local v = `M'[`j', 1]
        else local v = `M'[1, `j']
        file write pfile "`id',`prefix'`j'," %21.0g (`v') ",0" _n
    }
end

capture program drop kdat
program define kdat
    * kdat <var> <bw> <kernel> <points-matrix> <result-matrix> [if]: kernel
    * density of <var> at the points, R's density() conventions (bw = kernel
    * standard deviation), computed with Stata's kdensity
    syntax varname, bw(real) kernel(string) at(name) gen(name) [touse(varname)]
    preserve
    if "`touse'" != "" quietly keep if `touse'
    local k = max(rowsof(`at'), colsof(`at'))
    quietly count
    local n = r(N)
    if `k' > `n' quietly set obs `k'
    tempvar pt d
    quietly gen double `pt' = .
    forvalues j = 1/`k' {
        if rowsof(`at') >= colsof(`at') quietly replace `pt' = `at'[`j', 1] in `j'
        else quietly replace `pt' = `at'[1, `j'] in `j'
    }
    * Stata's gaussian and epanechnikov kernels have standard deviation 1;
    * its rectangle kernel is uniform on [-1, 1] (sd 1/sqrt(3))
    local h = `bw'
    local kern "`kernel'"
    if "`kernel'" == "rectangular" {
        local h = `bw'*sqrt(3)
        local kern "rectangle"
    }
    quietly kdensity `varlist' in 1/`n', kernel(`kern') bwidth(`h') at(`pt') generate(`d') nograph
    mkmat `d' in 1/`k', matrix(`gen')
    restore
end

capture program drop pgmm
program define pgmm
    * pgmm <id>: export every parameter of gmm / mlexp, named by its equation
    * (each scalar parameter of these commands is <name>:_cons)
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local eqs : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `eqs'
        file write pfile "`id',`nm'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
