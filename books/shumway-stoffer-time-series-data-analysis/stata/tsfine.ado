*! tsfine.ado -- arch and arima finished with accurate numerical derivatives
* (book-local)
* tsfine arch|arima <the command's arguments and options> [depsilon(<numbers>)]
* arch and arima have no analytic derivatives. Their difference steps are
* chosen so that the log likelihood changes by a relative 1e-8 to 1e-7, a few
* hundredths of a standard error, whatever the tolerances. That is too wide
* where the likelihood has kinks (|z| in an EGARCH, the threshold term of a GJR
* model): a second difference then steps across shocks near zero and the
* standard errors depend on where the search stopped. Such steps also end the
* Newton iterations short of the top of a flat likelihood. tsfine runs the
* command at Stata's default tolerances (technique() and from() are kept) and
* then once more from Stata's own estimates, by Newton-Raphson, with steps
* for which the log likelihood changes by a relative 1e-10 to 1e-9 (the
* option nobracket, and depsilon() of ml, which the manual does not list).
* r(ll0) and r(ll): the log likelihoods of the two runs.
program define tsfine, rclass
    gettoken cmd 0 : 0
    if !inlist("`cmd'", "arch", "arima") {
        display as error "tsfine: arch or arima"
        exit 198
    }
    syntax anything(everything) [, DEPSilon(string) *]
    if "`depsilon'" == "" local depsilon 1e-12 1e-10 1e-9 1e-12 1e-10 1e-9
    tempname b0 ll0
    * the model and vce() options without the tolerances
    local 0 ", `options'"
    syntax [, FROM(string) TECHnique(string) NRTOLerance(string) TOLerance(string) ///
        LTOLerance(string) ITERate(string) VCE(string) *]
    * first run: the command at Stata's default tolerances (with its default
    * steps, tighter ones may never be met)
    local start `options'
    if "`from'" != "" local start `start' from(`from')
    if "`technique'" != "" local start `start' technique(`technique')
    if "`vce'" != "" local start `start' vce(`vce')
    quietly `cmd' `anything', `start' iterate(100)
    * technique(nr) alone would change the default from OPG to OIM
    if "`vce'" == "" local vce `e(vce)'
    if "`vce'" == "" local vce oim
    matrix `b0' = e(b)
    scalar `ll0' = e(ll)
    `cmd' `anything', `options' vce(`vce') from(`b0', copy) nobracket depsilon(`depsilon') ///
        technique(nr) nrtolerance(1e-9) tolerance(1e-9) ltolerance(1e-14) iterate(20)
    if e(ll) < `ll0' - 1e-7 {
        display as error "tsfine: the second run ended lower (" %14.8f e(ll) " against " %14.8f `ll0' ")"
        exit 430
    }
    display as text "tsfine: log likelihood " %16.9f `ll0' " -> " %16.9f e(ll) ///
        "; largest relative change of a coefficient " %8.1e mreldif(e(b), `b0') "; `e(ic)' iterations"
    return scalar ll0 = `ll0'
    return scalar ll = e(ll)
end
