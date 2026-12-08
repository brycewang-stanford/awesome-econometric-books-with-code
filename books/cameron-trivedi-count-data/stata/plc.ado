*! plc.ado -- export a lincom result: one term "est" with r(estimate), r(se)
program define plc
    args id
    file write pfile "`id',est," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
end
