*! amez.ado -- average marginal effect (derivative) of a binary z after logit/probit, delta method
* amez <logit|probit> <y> <z> [if]
* Same number as margins, dydx(z); written out with nlcom because margins reports the
* effect as "(omitted)" with no standard error when the prediction is constant (b[z] = 0).
program define amez, eclass
    syntax anything [if]
    gettoken model anything : anything
    gettoken y z : anything
    marksample touse, novarlist
    quietly `model' `y' `z' if `touse'
    quietly count if `touse' & `z' == 1
    local n1 = r(N)
    quietly count if `touse' & `z' == 0
    local n0 = r(N)
    if "`model'" == "logit" {
        local f0 invlogit(_b[_cons])*(1-invlogit(_b[_cons]))
        local f1 invlogit(_b[_cons]+_b[`z'])*(1-invlogit(_b[_cons]+_b[`z']))
    }
    else {
        local f0 normalden(_b[_cons])
        local f1 normalden(_b[_cons]+_b[`z'])
    }
    quietly nlcom (ame: _b[`z'] * (`n0' * `f0' + `n1' * `f1') / (`n0' + `n1')), post
    ereturn display
end
