*! prow.ado -- export one row (estimate and standard error) of a table
* prow <id> <term> <b> <se>: the rows of one id are compared by position
* with the rows of a StatsPAI table (m2mfit.tab).
program define prow
    args id term b se
    file write pfile "`id',`term'," %21.0g (`b') "," %21.0g (`se') _n
end
