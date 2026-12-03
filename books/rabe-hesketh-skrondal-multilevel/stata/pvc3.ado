*! pvc3.ado -- variance components of a three-level random-intercept mixed model
* pvc3 <id>: var(level 3), var(level 2), var(Residual) as named numbers (no SEs)
program define pvc3
    args id
    pnum `id' v3 exp(2*_b[lns1_1_1:_cons]) v2 exp(2*_b[lns2_1_1:_cons]) ve exp(2*_b[lnsig_e:_cons])
end
