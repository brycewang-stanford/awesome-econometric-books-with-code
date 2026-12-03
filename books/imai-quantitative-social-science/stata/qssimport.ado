*! qssimport.ado -- import one of the book's CSV files as R's read.csv reads it
* qssimport <CHAPTER> <file.csv>: "NA" is missing, numbers are doubles, text
* stays text ("NA" in a text column is an empty string). A text column is turned into a number when every value other
* than "NA" is a number.
program define qssimport
    args chapter file
    import delimited using "$qss/`chapter'/`file'", varnames(1) asdouble ///
        stringcols(_all) bindquotes(strict) clear
    foreach v of varlist _all {
        quietly replace `v' = strtrim(`v')
        quietly replace `v' = "" if `v' == "NA"
        quietly count if `v' != "" & missing(real(`v'))
        if r(N) == 0 {
            quietly destring `v', replace
            capture confirm string variable `v'
            if _rc quietly recast double `v'
        }
    }
end
