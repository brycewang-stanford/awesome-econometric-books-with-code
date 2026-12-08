*! ape_probit.ado -- the book's APE_probit.do as a program that exports the mean partial effects
* ape_probit <id>: after probit; counterfactual average partial effects of the Chapter 5 regressors
program define ape_probit
    args id
    tempvar ref alt
    quietly predict double `ref', xb
    * groups of mutually exclusive dummies: reference = all zero
    foreach grp in "sc12 sc45" "lhqdg lhqhndA lhqnone lhqoth" "part unemp sick retd keephse wkshft1" "sah" "nsmoker" "alqprud" "ethwheur" "male" "rural suburb" {
        foreach x of local grp {
            preserve
            foreach z of local grp {
                quietly replace `z' = 0
            }
            quietly predict double `ref'0, xb
            quietly replace `x' = 1
            quietly predict double `alt', xb
            quietly gen double PE = normal(`alt') - normal(`ref'0)
            quietly summ PE
            pnum `id' `x' r(mean)
            restore
        }
    }
    preserve
    quietly replace height = height + 1
    quietly predict double `alt', xb
    quietly gen double PE = normal(`alt') - normal(`ref')
    quietly summ PE
    pnum `id' height r(mean)
    restore
    preserve
    quietly replace age = age + 1
    quietly replace age2 = (age^2)/100
    quietly predict double `alt', xb
    quietly gen double PE = normal(`alt') - normal(`ref')
    quietly summ PE
    pnum `id' age r(mean)
    restore
end
