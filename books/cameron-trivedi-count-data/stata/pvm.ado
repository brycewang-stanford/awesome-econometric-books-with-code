*! pvm.ado -- export mean and variance of a variable: terms mean, var.
program define pvm
    args id v
    quietly summarize `v'
    file write pfile "`id',mean," %21.0g (r(mean)) ",0" _n
    file write pfile "`id',var," %21.0g (r(Var)) ",0" _n
end
