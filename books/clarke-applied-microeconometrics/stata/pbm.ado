*! pbm.ado -- export a two-column matrix of estimates and variances
* pbm <id> <prefix> <M> : column 1 the estimates, column 2 their variances;
* terms <prefix>1, <prefix>2, ... (rows)
program define pbm
    args id prefix M
    forvalues i = 1/`=rowsof(`M')' {
        file write pfile "`id',`prefix'`i'," %21.0g (`M'[`i',1]) "," %21.0g (sqrt(`M'[`i',2])) _n
    }
end
