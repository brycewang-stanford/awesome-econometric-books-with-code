*! ptab.ado -- table(x) of R for the parity file (Rossi, Allenby & McCulloch port)
* ptab <id> <varlist>: one row <var>_<value> per value of each variable,
* b = its count, se = 0. Negative values are written m1, m2, ...
program define ptab
    gettoken id 0 : 0
    syntax varlist
    foreach v of local varlist {
        local p `v'
        quietly levelsof `v', local(vals)
        foreach x of local vals {
            quietly count if `v' == `x'
            local lab = subinstr("`x'", "-", "m", 1)
            file write pfile "`id',`p'_`lab'," %21.0g (r(N)) ",0" _n
        }
    }
end
