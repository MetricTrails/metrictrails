## Requests from the review of 1.0.0

* The description no longer starts with "Tools to".
* All acronyms in the description are explained, LOESS included.

## R CMD check results

Local, Ubuntu 24.04.5, R 4.3.3, `R CMD check --as-cran --no-manual`: 0 errors, 0 warnings, 2 notes.

* checking CRAN incoming feasibility: "Version contains large components (1.0.0.9000)", the number of the development version.
* checking for future file timestamps: "unable to verify current time", the time server did not answer.

The examples in `\donttest{}` ran without errors. The tests that read the Copernicus DEM are skipped on CRAN; run apart with `NOT_CRAN=true`, all pass. `urlchecker::url_check()` finds all URLs correct.

Not run yet: the PDF manual (no LaTeX on that computer) and win-builder (R-devel).

## Reverse dependencies

None on CRAN.
