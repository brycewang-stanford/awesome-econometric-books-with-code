*! pweekly.ado -- Chapter 13's Wednesday series (book-local helper)
* pweekly <csv> <first Wednesday> <last Wednesday> [<last daily date>]:
* loads <csv> (a date column and prices), keeps days up to <last daily
* date>, and returns one row per Wednesday from the first to the last one,
* each with the last daily value on or before it (timeSeries interpNA,
* method = "before", on the union of the dates). Dates are Stata daily dates.
program define pweekly
    args csv w0 w1 dmax
    import delimited using "`csv'", clear asdouble case(preserve)
    gen d = date(date, "YMD")
    drop date
    if "`dmax'" != "" quietly keep if d <= `dmax'
    gen byte wed = 0
    tempfile daily
    quietly save `daily'
    clear
    quietly set obs `=(`w1' - `w0') / 7 + 1'
    gen d = `w0' + 7 * (_n - 1)
    gen byte wed = 1
    append using `daily'
    sort d wed
    quietly ds d wed, not
    foreach v of varlist `r(varlist)' {
        quietly replace `v' = `v'[_n-1] if missing(`v')
    }
    quietly keep if wed == 1
    drop wed
    format d %td
end
