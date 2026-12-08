*! bsvars.ado -- the book's Black-Scholes function for a variable of prices
* bsvars <prefix> X <price variable> r sigma T: new variables <prefix>call, <prefix>put
program define bsvars
    args pre X P r sigma T
    tempvar d1 d2
    quietly gen double `d1' = (ln(`P'/`X') + (`r'+0.5*`sigma'^2)*(`T'))/(`sigma'*sqrt(`T'))
    quietly gen double `d2' = `d1' - `sigma'*sqrt(`T')
    quietly gen double `pre'call = `P'*normal(`d1') - `X'*exp(-`r'*(`T'))*normal(`d2')
    quietly gen double `pre'put = `X'*exp(-`r'*(`T'))*normal(-`d2') - `P'*normal(-`d1')
end
