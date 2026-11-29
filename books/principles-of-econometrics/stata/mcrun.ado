*! mcrun.ado -- run a replication program on blocks of a stacked Monte Carlo file
* mcrun <program>, reps(#) n(#) stats(<names>)
* The data hold `reps' replications of `n' rows each, sorted by replication.
* <program> takes `in' and returns r(<name>) for each name in stats(); the
* results replace the data in memory, one row per replication (faster than
* statsby, which scans the whole file for every group).
program define mcrun
    syntax name(name=prog), reps(integer) n(integer) stats(string)
    tempname pf
    tempfile res
    postfile `pf' `stats' using `res'
    forvalues r = 1/`reps' {
        local a = (`r' - 1)*`n' + 1
        local b = `r'*`n'
        `prog' in `a'/`b'
        local vals
        foreach s of local stats {
            local vals `vals' (r(`s'))
        }
        post `pf' `vals'
    }
    postclose `pf'
    use `res', clear
end
