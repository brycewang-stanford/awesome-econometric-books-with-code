* Cameron and Trivedi, Chapter 27 -- missing data (mma27p1milinear.do,
* mma27p3milogit.do; the multiple imputations of the book's SAS programs).
* Listwise deletion and mean imputation on the authors' data sets; the ten
* imputations are those drawn by ch27_missing_data.py (sp.mice, written to
* the data cache: run the script first), pooled by -mi estimate-.
clear all
do mma_setup.do
parity_open ch27

foreach kind in linear logit {
    local cmd = cond("`kind'" == "linear", "regress", "logit")
    forvalues k = 1/4 {
        infile y x1missing x2missing using "$mma/mma27`kind'`k'.asc", clear
        `cmd' y x1missing x2missing
        pex sec27_8_`kind'`k'_listwise
        foreach v in x1missing x2missing {
            quietly summarize `v'
            replace `v' = r(mean) if missing(`v')
        }
        `cmd' y x1missing x2missing
        pex sec27_8_`kind'`k'_meanimpute
        import delimited using "$mma/mi_ch27_`kind'`k'.csv", clear asdouble
        mi import flong, m(m) id(obs) imputed(x1missing x2missing) clear
        mi estimate, post: `cmd' y x1missing x2missing
        pex sec27_8_`kind'`k'_mi
    }
}

parity_close
