*! pcoef.ado -- pcoef <id> <term> <name>: write _b[term] and _se[term] under <name>
program define pcoef
    args id term name
    file write pfile "`id',`name'," %21.0g (_b[`term']) "," %21.0g (_se[`term']) _n
end
