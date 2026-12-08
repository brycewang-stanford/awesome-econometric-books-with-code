*! pvec.ado -- export the values of a variable, observation by observation,
* as one example: pvec <id> <var> <prefix>  (terms <prefix>1 ... <prefix>N)
program define pvec
    args id v pre
    forvalues i = 1/`=_N' {
        file write pfile "`id',`pre'`i'," %21.0g (`v'[`i']) ",0" _n
    }
end
