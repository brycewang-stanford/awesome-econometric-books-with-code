*! prb.ado -- export the rows of r(outmat) after rbounds
* prb <id>: sig+/sig- (only where above 1e-12: rbounds computes them as
* 1 - normal(z), which loses every digit below that), t-hat+/t-hat-, CI+/CI-
* (not when rbounds writes its -99 / 99 for an interval with no finite end).
* prb <id> <term> ...: leaves out the terms listed after <id>.
program define prb
    gettoken id skip : 0
    matrix M = r(outmat)
    forvalues k = 1/`=rowsof(M)' {
        if M[`k',2] > 1e-12 pskip `id' sigp_`k' M[`k',2] `skip'
        if M[`k',3] > 1e-12 pskip `id' sigm_`k' M[`k',3] `skip'
        * an estimate of zero is compared by neither side (both stop at their
        * own root-finding tolerance, e.g. -2.7e-7 here and -3.9e-14 in StatsPAI)
        if abs(M[`k',4]) > 1e-6 pskip `id' thp_`k' M[`k',4] `skip'
        if abs(M[`k',5]) > 1e-6 pskip `id' thm_`k' M[`k',5] `skip'
        * rbounds writes -99 / 99 when the interval has no finite end
        if abs(M[`k',6]) != 99 pskip `id' cip_`k' M[`k',6] `skip'
        if abs(M[`k',7]) != 99 pskip `id' cim_`k' M[`k',7] `skip'
    }
end

program define pskip
    gettoken id 0 : 0
    gettoken term 0 : 0
    gettoken val skip : 0
    if !`: list term in skip' pnum `id' `term' `val'
end
