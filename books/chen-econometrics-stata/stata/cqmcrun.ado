*! cqmcrun.ado -- run a replication program on the blocks of a stacked Monte Carlo file
* cqmcrun <program>, reps(#) n(#) stats(<names>) [chunk(#)]
* The data in memory hold `reps' replications of `n' rows each, in order (cq_sim.py,
* mc_*.csv). <program> takes `in' and returns r(<name>) for each name in stats();
* the results replace the data, one row per replication, like simulate. The
* replications are loaded `chunk' at a time (default 50), since every estimation
* command marks its sample over all the rows in memory.
program define cqmcrun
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
            quietly `prog' in `a'/`b'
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
