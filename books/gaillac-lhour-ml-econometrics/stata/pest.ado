*! pest.ado -- export one estimate (term "est") with its standard error, no N
* pest <id> <coefficient name>
program define pest
    args id name
    file write pfile "`id',est," %21.0g (_b[`name']) "," %21.0g (_se[`name']) _n
end
