*! plrse: DML partialling-out estimate and its standard error from residuals
program define plrse, rclass
    version 18
    * plrse <ry> <rd>: theta = sum(ry*rd)/sum(rd^2), se = sqrt(mean(psi^2)/J^2/n)
    args ry rd
    tempvar a b c
    quietly gen double `a' = `ry'*`rd'
    quietly gen double `b' = `rd'^2
    quietly summarize `a'
    local s1 = r(sum)
    quietly summarize `b'
    local th = `s1'/r(sum)
    local J = r(mean)
    local n = r(N)
    quietly gen double `c' = ((`ry' - `th'*`rd')*`rd')^2
    quietly summarize `c'
    return scalar b = `th'
    return scalar se = sqrt(r(mean)/`J'^2/`n')
end
