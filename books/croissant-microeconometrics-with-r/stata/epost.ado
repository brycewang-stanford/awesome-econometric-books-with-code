*! epost.ado -- post a coefficient vector and a variance matrix as e()
program define epost, eclass
    args b V N
    tempname bb VV
    matrix `bb' = `b'
    matrix `VV' = `V'
    ereturn post `bb' `VV', obs(`N')
end
