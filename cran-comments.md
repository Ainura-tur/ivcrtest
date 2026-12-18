## Update

This version fixes an error in how `CIhybrid()` computes the bound `c_bd`.
Earlier versions standardised the simulated draws with a vector that R
recycled down the rows, so many entries were scaled by another column's
standard deviation. The fix can move the projection and MCUB intervals
slightly, so we are submitting it soon after 0.2.2. The update also adds the
article's volume, issue and pages to the citation, and a logo to the README.

## R CMD check results

0 errors | 0 warnings | 1 note

* Days since last update: 6, in our checks on 18 December. This update
  fixes the c_bd error described above.

* The local check reported the ORCID URLs
  https://orcid.org/0000-0003-2428-2762 and
  https://orcid.org/0000-0003-2784-9031 with status 403. Both iDs are
  valid. orcid.org refuses some automated requests, and win-builder did
  not flag them.

## Test environments

* local: Windows 11, R 4.5.2
* win-builder: R-devel (2026-12-17 r91109 ucrt)

## Other comments

* The \donttest example of iv_cr_test() uses the suggested package
  wooldridge. It is skipped when wooldridge is not installed, and it
  takes about 15 seconds when it runs.
