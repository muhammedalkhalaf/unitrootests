## unitrootests 1.1.3

This release corrects one silent fault: garchur() printed a decision when its statistic was NA because of a missing value. The three tests now stop on missing values inside the series. Results on complete series do not change.

## Test environments

* Linux, R 4.5.3, R CMD check --as-cran

## R CMD check results

0 errors | 0 warnings | 1 note

The note is about the incoming checks, which need Internet access to CRAN; it was not available on the test machine.
