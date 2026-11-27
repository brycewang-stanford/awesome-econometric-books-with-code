*! psc.ado -- StatsPAI parity helper (see tools/stata/README)
* psc <id> <expression>: the expression may contain spaces.
program define psc
    gettoken id 0 : 0
    file write pfile "`id',_scalar," %21.0g (`0') "," _n
end
