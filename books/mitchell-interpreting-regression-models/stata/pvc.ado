*! pvc.ado -- export the variance components of a two-level mixed model: terms m1, m2, ...
* pvc <id>: var(slope), var(_cons), cov(slope,_cons), var(Residual) after
* mixed ... || g: x, cov(un); var(_cons), var(Residual) after mixed ... || g:
program define pvc
    args id
    local eqs : coleq e(b)
    if strpos("`eqs'", "atr1_1_1_2") {
        nlcom (exp(2*_b[lns1_1_1:_cons])) (exp(2*_b[lns1_1_2:_cons])) ///
              (tanh(_b[atr1_1_1_2:_cons])*exp(_b[lns1_1_1:_cons]+_b[lns1_1_2:_cons])) ///
              (exp(2*_b[lnsig_e:_cons]))
    }
    else {
        nlcom (exp(2*_b[lns1_1_1:_cons])) (exp(2*_b[lnsig_e:_cons]))
    }
    pmg `id'
end
