# unitrootests 1.2.0

All results of `garchur()` change: the statistic, the critical values and, in many series, the decision. Results of version 1.1.3 and earlier should be computed again. The other functions are unchanged.

* The mean and the variance equation are now estimated jointly by maximum likelihood. Earlier versions kept the mean coefficients other than rho at their OLS values and replaced a failed estimation with fixed numbers. A failed estimation now gives `NA` and a warning.
* The t-ratio uses a covariance matrix that is robust to non-normal errors.
* Each break date is searched with the dates found before kept in the regression, as in equations (3) and (4) of Narayan and Liu (2015). Earlier versions left the first break out when they searched for the second.
* The critical values of earlier versions were attributed to the paper but are not in its Table 3. They are replaced by values simulated for the length, the number of breaks, the trimming and the GARCH parameters of the series. The new argument `nsim` sets the number of simulated series (default 499, some seconds); the result has the new elements `pvalue` and `nsim`. Call `set.seed()` to repeat a result.
* In simulated random walks (146 per case, nominal level 5 percent) the new version rejected in 4.8 to 5.5 percent of the series and version 1.1.3 in 5.5 to 17.1 percent, the largest share with strong ARCH effects.
* Breaking: `break_dates` holds the first observation after a break, the definition of the paper; it held the last observation before it.
* Corrected the volume and pages of Narayan and Liu (2015): 50, 391-402.

# unitrootests 1.1.3

* `garchur()`: with a missing value inside the series the statistic was `NA` and the printed decision was "Cannot reject H0". The function now stops and names the positions. If the statistic cannot be computed for another reason, a warning is given and the decision is "Not available".
* `urstat()` returned a table for a series with a missing value inside it, and `qadf()` stopped with an internal message. Both now stop and name the positions.
* Missing values at the start or end of a series are removed with a message.
* `qadf()`: the element `varname` holds the name of the series; it held the text of its values.
* All other results on complete series are identical to version 1.1.2.

# unitrootests 1.1.2

* Bug fix in `qadf()` (the same corrections as in the qadf package 1.0.2): the quantile autoregression is now estimated in levels, so `rho_tau` is rho rather than rho - 1; the statistic follows equation (9) of Koenker and Xiao (2004); the critical values of Hansen (1995) are interpolated in the estimated delta^2 instead of being indexed by tau; `delta2` is the squared correlation between the differenced series and psi_tau of the quantile residuals; and lag selection uses a common sample. For `model = "c"` the result agrees with the Stata command qadf (SSC).

# unitrootests 1.1.1

* Corrected the DOI of Hansen (1995) to 10.1017/S0266466600009993 in R and Rd files. No changes to code.

