*! pshare.ado -- mean of a probability by alternative, one term per alternative
* pshare <id> <prob var> <alt var (string)>
program define pshare
    args id p alt
    quietly levelsof `alt', local(alts)
    foreach a of local alts {
        quietly summarize `p' if `alt' == "`a'", meanonly
        file write pfile "`id',`a'," %21.0g (r(mean)) ",0" _n
    }
end
