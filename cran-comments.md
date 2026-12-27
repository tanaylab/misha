## R CMD check results

The checks of this section, the test environments and the reverse dependency below are those
of 5.25.0. They have not been repeated for 5.25.1.

0 errors | 0 warnings | 1 note

* Version jumps in minor (submitted: 5.25.1, existing: 5.11.23).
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

## Test environments

* local: AlmaLinux 8.10, R 4.4.1, gcc 13.3
* local containers of R-hub: R-devel (2026-12-24) with clang 23, libc++, ASAN and UBSAN;
  R-devel (2026-12-23) with gcc 16, ASAN and UBSAN; R-devel with valgrind
* GitHub Actions: Ubuntu, R-devel, R-release and R-oldrel; macOS (arm64), R-release

## Reverse dependencies

shaman is the one reverse dependency on CRAN. One test of shaman 2.1.1 fails with
5.25.0: it compares the coordinates in an error message, and misha now cuts the 2D
intervals at a band one base shorter (a bug fix, see NEWS.md). The functions of shaman are
not affected. We also maintain shaman; a version whose test accepts both is submitted first.

## Note on portability

The package implements a database that is based on shared memory files and therefore
includes many unix-specific system calls. In addition, many parallel algorithms used in
the package rely on the unix forking mechanism, therefore the package is not fully
portable to Windows.
