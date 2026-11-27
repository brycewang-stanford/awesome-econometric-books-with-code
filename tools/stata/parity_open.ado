*! parity_open.ado -- StatsPAI parity helper (see tools/stata/README)
program define parity_open
    args chapter
    capture file close pfile
    file open pfile using "../parity/stata_results/`chapter'.csv", write replace
    file write pfile "id,term,b,se" _n
end
