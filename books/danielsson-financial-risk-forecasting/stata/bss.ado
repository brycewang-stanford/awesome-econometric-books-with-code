*! bss.ado -- the book's Black-Scholes function (Listing 6.1) for numbers
* bss X P r sigma T: r(call), r(put), r(dcall), r(dput), r(gamma)
program define bss, rclass
    args X P r sigma T
    tempname d1 d2
    scalar `d1' = (ln(`P'/`X') + (`r'+0.5*`sigma'^2)*(`T'))/(`sigma'*sqrt(`T'))
    scalar `d2' = `d1' - `sigma'*sqrt(`T')
    return scalar call = `P'*normal(`d1') - `X'*exp(-`r'*(`T'))*normal(`d2')
    return scalar put = `X'*exp(-`r'*(`T'))*normal(-`d2') - `P'*normal(-`d1')
    return scalar dcall = normal(`d1')
    return scalar dput = normal(`d1') - 1
    return scalar gamma = normalden(`d1')/(`P'*`sigma'*sqrt(`T'))
end
