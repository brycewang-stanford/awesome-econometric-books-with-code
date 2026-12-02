*! mcrun14.ado -- run a replication program on blocks of a stacked Monte Carlo file
* mcrun14 <program>, reps(#) n(#) stats(<names>) [chunk(#)]
* The data hold `reps' replications of `n' rows each, sorted by replication.
* <program> takes `in' and returns r(<name>) for each name in stats(); the
* results replace the data in memory, one row per replication (faster than
* statsby, which scans the whole file for every group). The replications
* are loaded `chunk' at a time (default 50), since every estimation command
* marks its sample over all the rows in memory.
program define mcrun14
    syntax name(name=prog), reps(integer) n(integer) stats(string) [chunk(integer 50)]
    tempname pf
    tempfile res all
    quietly save `all'
    postfile `pf' `stats' using `res'
    forvalues c0 = 1(`chunk')`reps' {
        local c1 = min(`c0' + `chunk' - 1, `reps')
        quietly use in `=(`c0' - 1)*`n' + 1'/`=`c1'*`n'' using `all', clear
        forvalues r = `c0'/`c1' {
            local a = (`r' - `c0')*`n' + 1
            local b = (`r' - `c0' + 1)*`n'
            `prog' in `a'/`b'
            local vals
            foreach s of local stats {
                local vals `vals' (r(`s'))
            }
            post `pf' `vals'
        }
    }
    postclose `pf'
    use `res', clear
end
