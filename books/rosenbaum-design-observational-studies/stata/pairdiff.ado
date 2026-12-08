*! pairdiff.ado -- R's y[z==1] - y[z==0] in pair order
* pairdiff <y> <z> <newvar>: keeps one row per pair holding the difference of
* the k-th treated and the k-th control row (in the data's row order).
program define pairdiff
    args y z new
    tempvar k
    gen long `k' = sum(`z' == 1) if `z' == 1
    replace `k' = sum(`z' == 0) if `z' == 0
    keep `y' `z' `k'
    reshape wide `y', i(`k') j(`z')
    gen double `new' = `y'1 - `y'0
    keep `new'
end
