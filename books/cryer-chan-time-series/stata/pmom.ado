*! pmom.ado -- skewness, excess kurtosis and Jarque-Bera (book-local parity helper)
* pmom <id> <var>: summarize's moment estimates (divisor n), as TSA's
* skewness() and kurtosis(); JB = n (s^2/6 + k^2/24).
program define pmom
    args id v
    quietly summarize `v', detail
    local s = r(skewness)
    local k = r(kurtosis) - 3
    file write pfile "`id',skewness," %21.0g (`s') ",0" _n
    file write pfile "`id',kurtosis," %21.0g (`k') ",0" _n
    file write pfile "`id',jb," %21.0g (r(N) * ((`s')^2 / 6 + (`k')^2 / 24)) ",0" _n
end
