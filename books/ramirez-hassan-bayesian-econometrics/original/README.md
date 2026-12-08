# Original code

The book prints its R code in the chapters of the online edition. `chapters/` holds that code, one file per web page of the book, named after the page (`sec61.R` is section 6.1, `sec13_4.R` section 13.4, `sec610.R` section 6.10). `BSTApp/` is the author's BEsmarter GUI (a Shiny app) that the chapters also use, with the scripts in `BSTApp/DataSim/` that simulate its template data sets.

The code this book's StatsPAI version was written against, as published at the sources below. It is here to be read side by side with the chapter scripts one folder up; nothing in this repository imports it.

Sources:

- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/negative-binomial-model.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec10_4.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec11.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec11_1.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec11_2.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec12.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec12_2.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec12_3.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec12_4.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec12_5.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_2.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_3.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_4.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_5.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_6.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_7.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_8.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_9.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec13_10.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec14.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec14_1.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec14_2.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec24.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec26.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec42.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec43.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec51.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec52.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec53.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec54.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec61.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec62.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec63.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec65.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec66.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec68.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec69.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec71.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec72.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec73.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec74.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec81.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec82.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec83.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec84.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec91.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec92.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec93.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec102.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec103.html>
- <https://andresramirezhassan-introduction-bayesian-econometrics-gui.share.connect.posit.cloud/sec610.html>
- <https://github.com/BEsmarter-consultancy/BSTApp>

Licence: GPL-3 for the BSTApp repository (see original/BSTApp/LICENSE); the online book and the code printed in it are CC BY-NC-SA 4.0.

The files are copied unchanged from the sources above, under that licence.

117 files as of 2026-12-07.
