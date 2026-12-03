*! pstat.ado -- export summarize, detail statistics (book-local parity helper)
* pstat <id> <var> [if], s(<r() names>) [by(<groupvar>)]
* Writes one term per statistic (per level of by(), levels ascending).
program define pstat
    gettoken id 0 : 0
    syntax varname [if], Stats(string) [by(varname)]
    marksample touse, novarlist
    if "`by'" == "" {
        quietly summarize `varlist' if `touse', detail
        foreach s of local stats {
            file write pfile "`id',`s'," %21.0g (r(`s')) ",0" _n
        }
        exit
    }
    tempvar grp
    quietly egen `grp' = group(`by') if `touse'
    quietly summarize `grp', meanonly
    forvalues k = 1/`r(max)' {
        quietly summarize `varlist' if `touse' & `grp' == `k', detail
        foreach s of local stats {
            file write pfile "`id',g`k'_`s'," %21.0g (r(`s')) ",0" _n
        }
    }
end
