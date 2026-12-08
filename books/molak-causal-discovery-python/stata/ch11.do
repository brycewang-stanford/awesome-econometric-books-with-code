* Molak, Causal Inference and Discovery in Python, Chapter 11 (ch11.do).
clear all
do cd_setup.do
parity_open ch11

* 11.1 synthetic control: simplex-constrained least squares on the
* pre-takeover days (before 2022-10-28), solved exactly over every support
import delimited using "$sim/ch11_gt.csv", clear asdouble
gen double d = date(date, "YMD")
gen byte pre = d < td(28oct2022)
mata:
    y  = st_data(., "twitter", "pre")
    X  = st_data(., ("tiktok", "linkedin", "instagram"), "pre")
    best = .
    for (s = 1; s <= 7; s++) {
        S = select(1..3, (mod(floor(s :/ (1, 2, 4)), 2)))
        A = X[., S]
        n = cols(S)
        K = (2*A'A, J(n, 1, 1) \ J(1, n, 1), 0)
        sol = lusolve(K, (2*A'y \ 1))
        ws = sol[1..n]
        if (min(ws) >= -1e-12) {
            ssr = sum((y - A*ws):^2)
            if (ssr < best) {
                best = ssr
                w = J(3, 1, 0)
                w[S] = ws
            }
        }
    }
    all = st_data(., ("twitter", "tiktok", "linkedin", "instagram"))
    post = all[select(1::rows(all), st_data(., "pre") :== 0), .]
    att = mean(post[., 1] - post[., 2..4]*w)
    st_numscalar("w1", w[1])
    st_numscalar("w2", w[2])
    st_numscalar("w3", w[3])
    st_numscalar("att", att)
end
pnum ex11_1 w_tiktok w1 w_linkedin w2 w_instagram w3 att att

parity_close
