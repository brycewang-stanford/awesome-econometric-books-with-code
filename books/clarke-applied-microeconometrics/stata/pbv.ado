*! pbv.ado -- export a coefficient vector and the square roots of a variance diagonal
* pbv <id> <prefix> <b> <V> : b a row vector, V its variance matrix;
* terms <prefix>1, <prefix>2, ...
program define pbv
    args id prefix b V
    forvalues j = 1/`=colsof(`b')' {
        file write pfile "`id',`prefix'`j'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
end
