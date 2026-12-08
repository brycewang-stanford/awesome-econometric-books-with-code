*! pvar.ado -- export each equation of a var / regression system (book-local)
* pvar <stub> <eq1> <eq2> ...: example <stub>_<eq> holds equation <eq> of e(b)
* (lags, exogenous variables, _cons), with standard errors and N.
program define pvar
    gettoken stub 0 : 0
    foreach e of local 0 {
        pex `stub'_`e', eq(`e')
    }
end
