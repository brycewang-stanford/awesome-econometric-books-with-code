*! pby.ado -- export summary statistics of one variable by one or two grouping variables
* pby <id> <var> [if], by(<g1> [<g2>]) [stats(N mean sd Var)]
* terms <stat>_<level of g1>[_<level of g2>]; levels are integers
program define pby
    gettoken id 0 : 0
    syntax varname [if] [in], by(varlist min=1 max=2) [stats(string)]
    if "`stats'" == "" local stats "N mean sd"
    marksample touse, novarlist
    gettoken g1 g2 : by
    local g2 = trim("`g2'")
    quietly levelsof `g1' if `touse', local(l1)
    foreach a of local l1 {
        if "`g2'" == "" {
            quietly summarize `varlist' if `touse' & `g1' == `a'
            foreach s of local stats {
                file write pfile "`id',`s'_`a'," %21.0g (r(`s')) ",0" _n
            }
        }
        else {
            quietly levelsof `g2' if `touse' & `g1' == `a', local(l2)
            foreach b of local l2 {
                quietly summarize `varlist' if `touse' & `g1' == `a' & `g2' == `b'
                foreach s of local stats {
                    file write pfile "`id',`s'_`a'_`b'," %21.0g (r(`s')) ",0" _n
                }
            }
        }
    }
end
