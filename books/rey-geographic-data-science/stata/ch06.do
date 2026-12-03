* Rey, Arribas-Bel and Wolf, Chapter 6 -- global spatial autocorrelation (ch06.do).
* Reads the Brexit data and the weights that ch06_spatial_autocorrelation.py
* writes to $gds: brexit.csv, brexit_knn8.csv (8 nearest neighbours, binary)
* and brexit_band.csv (distance band, binary).
clear all
do gds_setup.do
parity_open ch06

import delimited using "$gds/brexit.csv", clear asdouble
local n = _N
gds_readw brexit_knn8 `n' Wb
gds_readw brexit_band `n' Wd
mata: Wr = gds_rowstd(Wb)
mata: y = st_data(., "pct_leave")

* Spatial lag with the row-standardised weights
mata: st_store(., st_addvar("double", "lag"), Wr * y)
summarize lag if lad16cd == "E08000012", meanonly
scalar l1 = r(mean)
summarize lag if lad16cd == "S12000019", meanonly
scalar l2 = r(mean)
pnum sec6_2_lag E08000012 l1 S12000019 l2

* Join counts with the binary weights
generate leave = pct_leave > 50
mata: jc = gds_joins(st_data(., "leave"), Wb)
mata: st_numscalar("bb", jc[1]); st_numscalar("ww", jc[2]); st_numscalar("bw", jc[3]); st_numscalar("J", jc[4])
pnum sec6_3_joins bb bb ww ww bw bw J J

* Moran plot: slope of the standardised lag on the standardised variable
summarize pct_leave
generate pct_leave_std = (pct_leave - r(mean)) / r(sd)
mata: st_store(., st_addvar("double", "pct_leave_lag_std"), Wr * st_data(., "pct_leave_std"))
regress pct_leave_lag_std pct_leave_std
pex sec6_4_moran_plot

* Moran's I with the randomisation variance
mata: m = gds_moran(y, Wr)
mata: st_numscalar("I", m[1]); st_numscalar("EI", m[2]); st_numscalar("VI", m[4])
pnum sec6_4_moran I I EI EI VI VI z (I-EI)/sqrt(VI)
set seed 20261203
mata: st_numscalar("psim", gds_moran_psim(y, Wr, 999))
psc sec6_4_moran_psim psim

* Cliff-Ord test of the residuals of a regression on a constant (exact moments,
* as spdep::lm.morantest). Stata's estat moran reports Kelejian and Prucha's
* (2001) large-sample version of the test instead; it is shown, not compared.
regress pct_leave
predict double e, residuals
mata: r = gds_moran_resid(st_data(., "e"), J(rows(y), 1, 1), Wr)
mata: st_numscalar("zr", (r[1] - r[2]) / sqrt(r[3]))
pnum sec6_4_moran_test chi2 zr^2 p 2*normal(-abs(zr))
gds_spmat Wr Wr
estat moran, errorlag(Wr)

* Geary's C with the randomisation variance; z = (E[C] - C) / sd, as spdep
mata: g = gds_geary(y, Wr)
mata: st_numscalar("C", g[1]); st_numscalar("VC", g[4])
pnum sec6_4_geary C C VC VC z (1-C)/sqrt(VC)

* Getis and Ord's G with the binary distance band
mata: G = gds_getis(y, Wd)
mata: st_numscalar("G", G[1]); st_numscalar("EG", G[2]); st_numscalar("VG", G[3])
pnum sec6_5_getis G G EG EG
pnum sec6_5_getis_var VG VG z (G-EG)/sqrt(VG)

parity_close
