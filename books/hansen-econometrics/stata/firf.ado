*! firf.ado -- export selected IRF values of an irf file as scalars
* firf <id> <irffile> <irfname> <impulse> <response> <stat> <steps...>
program define firf
    args id file name imp resp stat
    local steps
    local i = 7
    while "``i''" != "" {
        local steps `steps' ``i''
        local ++i
    }
    preserve
    use "`file'.irf", clear
    keep if irfname == "`name'" & impulse == "`imp'" & response == "`resp'"
    foreach s of local steps {
        quietly summarize `stat' if step == `s'
        file write pfile "`id'_s`s',_scalar," %21.0g (r(mean)) "," _n
    }
    restore
end

