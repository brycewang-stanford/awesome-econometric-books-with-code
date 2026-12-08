* Khandker, Koolwal and Samad, Handbook on Impact Evaluation, Chapter 13:
* propensity score matching (original/psm.do), in Stata 18 syntax.
* Needs Becker and Ichino's pscore, attnd, atts, attr, attk (Stata Journal
* st0026_2: net install st0026_2, from(http://www.stata-journal.com/software/sj5-3))
* and Abadie et al.'s nnmatch (st0072: net search nnmatch).
* attk's bootstrap resamples are NumPy's: python ch13_psm.py writes them to $dd/csv.
clear all
do hie_setup.do
parity_open ch13

capture program drop pblocks
program define pblocks
    * pscore's table: number of blocks and the control/treated counts of each block
    args id treat block
    quietly summarize `block'
    local nb = r(max)
    local out "n_blocks `nb'"
    forvalues k = 1/`nb' {
        quietly count if `block' == `k' & `treat' == 0
        local out "`out' n0_`k' `r(N)'"
        quietly count if `block' == `k' & `treat' == 1
        local out "`out' n1_`k' `r(N)'"
    }
    pnum `id' `out'
end

capture program drop pcomsup
program define pcomsup
    * the common support of pscore's comsup: range of the treated scores, units inside
    args id treat
    quietly summarize ps98 if `treat' == 1
    scalar cs_lo = r(min)
    scalar cs_hi = r(max)
    quietly count if ps98 >= cs_lo & ps98 <= cs_hi
    pnum `id' lo cs_lo hi cs_hi N r(N)
end

capture program drop pattkbs
program define pattkbs
    * attk on the 50 shared resamples ($dd/csv/<file>.csv: rep row count); export their sd
    args id treat file
    tempfile base draws res
    tempname post
    quietly save `base'
    quietly import delimited using "$dd/csv/`file'.csv", clear asdouble
    quietly save `draws'
    postfile `post' double att using `res'
    forvalues r = 1/50 {
        quietly use `draws' if rep == `r', clear
        quietly merge 1:1 row using `base', keep(match) nogenerate
        quietly expand count
        quietly attk lexptot `treat', pscore(ps98) comsup
        post `post' (r(attk))
    }
    postclose `post'
    quietly use `res', clear
    quietly summarize att
    psc `id' r(sd)
    quietly use `base', clear
end

capture program drop pmatch
program define pmatch
    * Examples 13.k_<s>: the book's weighted score, its support, the unweighted
    * blocks, and attnd, atts (unweighted blocks), attr, attk with its bootstrap
    args s treat k covs
    capture drop ps98 blockf1 psu blocku
    * the book's command: the probit with the sampling weights gives the score
    pscore `treat' `covs' [pw=weight], pscore(ps98) blockid(blockf1) comsup level(0.001)
    pex ex13_`k'_`s'
    pcomsup ex13_`k'_`s'_cs `treat'
    * book's stratification estimate on the weighted blocks (shown, not compared: gap 1)
    if `k' > 1 | "`s'" == "f" atts lexptot `treat', pscore(ps98) blockid(blockf1) comsup
    * the blocks StatsPAI can compute: pscore without weights
    pscore `treat' `covs', pscore(psu) blockid(blocku) comsup level(0.001)
    pblocks ex13_`k'_`s'_blocks `treat' blocku
    if `k' == 1 & "`s'" == "m" exit
    attnd lexptot `treat' [pweight=weight], pscore(ps98) comsup
    pnum ex13_3_`s' att r(attnd) se r(seattnd)
    atts lexptot `treat', pscore(psu) blockid(blocku) comsup
    file write pfile "ex13_4_`s',ATT," %21.0g (r(atts)) "," %21.0g (r(seatts)) _n
    attr lexptot `treat', pscore(ps98) radius(0.001) comsup
    pnum ex13_5_`s' att r(attr) se r(seattr)
    attk lexptot `treat', pscore(ps98) comsup
    pnum ex13_6_`s' att r(attk)
    pattkbs ex13_6_`s'_bs `treat' ch13_attk
end

hie_use hh_98
gen long row = _n

*** male participants: the first specification, then the one used for matching
pmatch m dmmfd 1 "$X"
pmatch m dmmfd 2 "sexhead agehead educhead vaccess pcirr rice wheat milk oil"

*** female participants
pmatch f dfmfd 1 "$X"

*** direct matching on the covariates: the book's weighted runs (shown), then without weights
nnmatch lexptot dmmfd $X [pw=weight], tc(att) m(1)
nnmatch lexptot dfmfd $X [pw=weight], tc(att) m(1)
nnmatch lexptot dmmfd $X, tc(att) m(1)
pex ex13_7_m
nnmatch lexptot dfmfd $X, tc(att) m(1)
pex ex13_7_f

parity_close
