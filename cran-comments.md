## Update

This version fixes an error in how `CIhybrid()` computes the bound `c_bd`.
Earlier versions standardised the simulated draws with a vector that R
recycled down the rows, so many entries were scaled by another column's
standard deviation. The fix can move the projection and MCUB intervals
slightly, so we are submitting it soon after 0.2.2. The update also adds the
article's volume, issue and pages to the citation, and a logo to the README.

## R CMD check results

0 errors | 0 warnings | 1 note

* Possibly misspelled words in DESCRIPTION: Bei, Dzhumashev, Imbens,
  Manski, Stoye and Tursunalieva are surnames; endogeneity and
  reparameterisation are technical terms.

## Test environments

* local: Windows 11, R 4.5.2
* win-builder: R-devel
* macOS builder: macOS 26.6 (Apple M1), R 4.6.1

## Other comments

* The \donttest example of iv_cr_test() uses the suggested package
  wooldridge. It is skipped when wooldridge is not installed, and it
  takes about 15 seconds when it runs.
