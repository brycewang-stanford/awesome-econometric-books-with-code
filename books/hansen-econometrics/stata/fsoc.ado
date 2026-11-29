*! fsoc.ado -- export varsoc's information criteria (r(stats)) per lag
program define fsoc
    args id
    matrix S = r(stats)
    local n = rowsof(S)
    forvalues i = 1/`n' {
        local L = S[`i', 1]
        local j = 0
        foreach c in FPE AIC HQIC SBIC {
            file write pfile "`id'_L`L'_`c',_scalar," %21.0g (S[`i', colnumb(S, "`c'")]) "," _n
        }
    }
end
