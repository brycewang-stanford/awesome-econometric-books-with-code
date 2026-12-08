*! psvar.ado -- export the free elements of svar's B (or long-run C) matrix, row by row,
* named B[i,j] as in sp.svar(...).table
* psvar <id> <B|C> <pattern matrix name, missing = free>
program define psvar
    args id M P
    local k = rowsof(`P')
    forvalues i = 1/`k' {
        forvalues j = 1/`k' {
            if missing(`P'[`i',`j']) {
                file write pfile "`id',`M'[`i'#`j']," %21.0g (_b[/`M':`i'_`j']) "," %21.0g (_se[/`M':`i'_`j']) _n
            }
        }
    }
end
