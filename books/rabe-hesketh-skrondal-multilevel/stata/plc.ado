*! plc.ado -- export the last lincom: term est with its standard error
program define plc
    args id
    file write pfile "`id',est," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
end
