## unitrootests 1.2.0

This release corrects garchur(). The CRAN version (1.1.2) did not maximize the joint likelihood, left the first break out of the search for the second, and used critical values that are not in the cited paper. The mean and variance equations are now estimated jointly and the critical values are simulated. Results of garchur() change; this is stated at the top of NEWS.md. The release also contains the changes of version 1.1.3, which was not submitted: the tests stop on missing values inside a series.

## Test environments

* Linux, R 4.5.3, R CMD check --as-cran

## R CMD check results

0 errors | 0 warnings | 1 note

The note is about the incoming checks, which need Internet access to CRAN; it was not available on the test machine.
