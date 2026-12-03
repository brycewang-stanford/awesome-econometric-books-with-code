*! ptab.ado -- export the frequency of each level of one variable
* ptab <id> <var> [if]: levels ascending, missing left out.
program define ptab
    gettoken id 0 : 0
    syntax varname [if]
    preserve
    quietly {
        if `"`if'"' != "" keep `if'
        drop if missing(`varlist')
        contract `varlist'
        sort `varlist'
    }
    forvalues k = 1/`=_N' {
        file write pfile "`id',n`k'," %21.0g (_freq[`k']) ",0" _n
    }
    restore
end
