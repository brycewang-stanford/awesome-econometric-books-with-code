*! nwbw.ado -- after regress on tsset data (a contiguous sample in time
* order): the lag that R's NeweyWest(m, prewhite = FALSE) chooses, the
* floor of sandwich::bwNeweyWest() (Newey and West 1994, Bartlett kernel,
* the sum of the slope scores, pilot lag floor(4 (n/100)^(2/9))), in r(lag).
program define nwbw, rclass
    tempvar u touse
    quietly gen byte `touse' = e(sample)
    quietly predict double `u' if `touse', residuals
    local xs : colnames e(b)
    local cons _cons
    local xs : list xs - cons
    mata: _nwbw("`xs'", "`u'", "`touse'")
    return scalar bw = r(bw)
    return scalar lag = floor(r(bw))
end

version 18
mata:
void _nwbw(string scalar xs, string scalar uv, string scalar tv)
{
    real matrix X
    real colvector h, s
    real scalar n, m, j, s0, s1

    X = st_data(., tokens(xs), tv)
    n = rows(X)
    h = rowsum(X :* st_data(., uv, tv))
    m = floor(4 * (n / 100)^(2/9))
    s = J(m + 1, 1, .)
    for (j = 0; j <= m; j++) s[j + 1] = h[|1 \ n - j|]' * h[|j + 1 \ n|] / n
    s0 = s[1] + 2 * sum(s[|2 \ m + 1|])
    s1 = 2 * sum((1::m) :* s[|2 \ m + 1|])
    st_numscalar("r(bw)", 1.1447 * ((s1 / s0)^2 * n)^(1/3))
}
end
