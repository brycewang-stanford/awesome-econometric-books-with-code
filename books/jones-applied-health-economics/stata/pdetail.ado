*! pdetail.ado -- export summarize, detail (book-local parity helper)
* pdetail <id> <var> [if]
program define pdetail
    gettoken id 0 : 0
    syntax varname [if] [in]
    quietly summarize `varlist' `if' `in', detail
    pnum `id' N r(N) mean r(mean) sd r(sd) var r(Var) skewness r(skewness) kurtosis r(kurtosis)
    pnum `id' p1 r(p1) p5 r(p5) p10 r(p10) p25 r(p25) p50 r(p50) p75 r(p75) p90 r(p90) p95 r(p95) p99 r(p99)
    pnum `id' sum r(sum) min r(min) max r(max)
end
