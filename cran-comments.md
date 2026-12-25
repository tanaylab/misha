## R CMD check results

0 errors | 0 warnings | 1 note

* Version jumps in minor (submitted: 5.25.0, existing: 5.11.23).
  The versions between were released on GitHub only.

## Changes

* 'stats' moved from Suggests to Imports, and the native routines are used by their
  registered symbols only (R_forceSymbols()). This removes the two NOTEs of the r-devel
  checks of 5.11.23 ("Base package in Suggests/Enhances imported in NAMESPACE" and
  "Please ensure forceSymbols = TRUE").
* BAM files are read and bigWig files are written by the package itself; 'samtools' and
  the UCSC tools are no longer in SystemRequirements.
* The example of gwget(), which downloads a file, does not fail when the server is down.
* New functions, fixes and speedups: see NEWS.md for the per-version detail.

