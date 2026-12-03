*! pbootw.ado -- merge the shared bootstrap weights w1 ... wR of mma_sim.py
* pbootw <name>: boot_<name>.csv has one row per observation, in data order.
program define pbootw
    args name
    tempfile t
    gen long __obs = _n
    preserve
    import delimited using "$mma/boot_`name'.csv", clear
    gen long __obs = _n
    save `t'
    restore
    merge 1:1 __obs using `t', nogenerate assert(match)
    drop __obs
end
