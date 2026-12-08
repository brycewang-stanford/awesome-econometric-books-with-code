*! ppca.ado -- export a pca: eigenvalues, proportions, eigenvectors (book-local)
* ppca <id> [<ncols>]: terms ev<j>, prop<j> = ev<j>/trace and the sign-fixed
* columns of e(L) as r<i>c<j> (psignvec).
program define ppca
    args id nc
    tempname E
    matrix `E' = e(Ev)
    local tr 0
    forvalues j = 1/`=colsof(`E')' {
        local tr = `tr' + `E'[1,`j']
    }
    forvalues j = 1/`=colsof(`E')' {
        file write pfile "`id',ev`j'," %21.0g (`E'[1,`j']) ",0" _n
        file write pfile "`id',prop`j'," %21.0g (`E'[1,`j']/`tr') ",0" _n
    }
    psignvec `id' e(L) `nc'
end
