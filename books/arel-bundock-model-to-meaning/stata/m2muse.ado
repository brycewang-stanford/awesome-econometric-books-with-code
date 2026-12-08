*! m2muse.ado -- load one of the book's data sets from the cache of m2m_data.py
* m2muse <name>: <name>.csv from $m2m (default ~/.cache/m2m-data), or a
* simulation from $m2m/csv. String factors are coded in the order of the
* book's factor levels (alphabetical, except agecat, education and affairs).
program define m2muse
    args name
    if "$m2m" == "" global m2m "~/.cache/m2m-data"
    capture confirm file "$m2m/`name'.csv"
    if _rc local file "$m2m/csv/`name'.csv"
    else local file "$m2m/`name'.csv"
    import delimited using "`file'", clear asdouble varnames(1) case(preserve) ///
        bindquote(strict)
    if "`name'" == "thornton" {
        gen byte a = cond(agecat == "<18", 1, cond(agecat == "18 to 35", 2, 3))
        drop agecat
        rename a agecat
        label define agecat 1 "<18" 2 "18 to 35" 3 ">35"
        label values agecat agecat
    }
    if "`name'" == "affairs" {
        gen byte a = .
        local i = 0
        foreach lev in "0" "1" "2" "3" "4-10" ">10" {
            local ++i
            replace a = `i' if affairs == "`lev'"
            label define affairs `i' "`lev'", add
        }
        drop affairs
        rename a affairs
        label values affairs affairs
    }
    if inlist("`name'", "ces_survey", "ces_demographics") {
        gen byte e = .
        local i = 0
        foreach lev in "No HS" "High school" "Some college" "2 year" "4 year" "Post grad" {
            local ++i
            replace e = `i' if education == "`lev'"
            label define education `i' "`lev'", add
        }
        drop education
        rename e education
        label values education education
    }
    * "NA" is R's missing value: numeric columns that hold it were read as
    * strings; the other string columns are factors, coded in alphabetical
    * order as R's factor() does
    ds, has(type string)
    foreach v in `r(varlist)' {
        if "`v'" == "Name" continue
        quietly replace `v' = "" if `v' == "NA"
        capture destring `v', replace
        capture confirm string variable `v'
        if !_rc {
            encode `v', gen(_e) label(`v')
            drop `v'
            rename _e `v'
        }
    }
end
