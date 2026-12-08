*! pirf.ado -- export impulse responses and FEVDs from an irf file (book-local)
* pirf <irffile> <irfname> <stub> <steps>: examples <stub>_oirf_<imp>_<resp>
* and <stub>_irf_<imp>_<resp> (terms s0..s<steps>, with standard errors) and
* <stub>_fevd (terms <imp>_<resp>_<step>, steps 1..<steps>; no s.e.).
program define pirf
    args file irfname stub fevdid fsteps
    preserve
    use `file', clear
    keep if irfname == "`irfname'"
    sort impulse response step
    forvalues i = 1/`=_N' {
        local s = step[`i']
        local imp = impulse[`i']
        local res = response[`i']
        file write pfile "`stub'_oirf_`imp'_`res',s`s'," %21.0g (oirf[`i']) "," %21.0g (stdoirf[`i']) _n
        file write pfile "`stub'_irf_`imp'_`res',s`s'," %21.0g (irf[`i']) "," %21.0g (stdirf[`i']) _n
        if `s' >= 1 & `s' <= `fsteps' {
            file write pfile "`fevdid',`imp'_`res'_`s'," %21.0g (fevd[`i']) ",0" _n
        }
    }
    restore
end
