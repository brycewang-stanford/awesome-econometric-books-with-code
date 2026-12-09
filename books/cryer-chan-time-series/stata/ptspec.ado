*! ptspec.ado -- ARMA spectral density of the model in e(b) (book-local parity helper)
* ptspec <id> [nfreq]: after arima (here at given parameters, iterate(0)),
* psdensity's power spectrum at nfreq frequencies from 0 to pi, times 2 pi:
* TSA's ARMAspec (sigma^2 |theta|^2 / |phi|^2 at f = omega / (2 pi)).
* Terms s1..s<nfreq>.
program define ptspec
    args id nfreq
    if "`nfreq'" == "" local nfreq 500
    preserve
    quietly {
        clear
        set obs `nfreq'
        generate t = _n
        tsset t
        psdensity double ps om, range(0 `=_pi') pspectrum
    }
    forvalues k = 1/`nfreq' {
        file write pfile "`id',s`k'," %21.0g (2 * _pi * ps[`k']) ",0" _n
    }
    restore
end
