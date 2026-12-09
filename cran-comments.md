## Resubmission

This is a resubmission of a first submission. In response to Leonore
Hochhauser's review of 2026-12-09:

* References in the Description field are now written as
  `Authors (year) <doi:...>`, with only the year in parentheses.

* Authors@R now lists every author and copyright holder of bundled or
  derived code. I searched every file in the package for copyright and
  authorship notices and added the ones that were missing:
  - Doug Whiting [ctb]: src/Random123/threefry.h is derived from his
    public-domain Skein/Threefish reference code;
  - Los Alamos National Security, LLC [cph]: the copyright of two
    Random123 compiler feature headers (src/Random123/features/);
  - David Blackman and Sebastiano Vigna [ctb]: the xoshiro256++
    recurrence follows their public-domain reference implementation.
  NumPy Developers, Sun Microsystems and Christopher D. McFarland, already
  listed as [cph], are now also [ctb], as the authors of code the package
  derives from. inst/COPYRIGHTS records each component, its notice and its
  license, and now also covers the Skein and Los Alamos notices.

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  New submission

## Notes for the reviewer

* Possibly misspelled words in DESCRIPTION, if flagged, are names:
  xoshiro, Philox and Threefry are the random number generators the
  package implements, and Blackman, Vigna, Salmon, Moraes, Dror, Marsaglia
  and Tsang are the authors of the cited papers; "substreams" and "rng"
  (in the function name rng_key) are intended.

* Multiple threads: the samplers use OpenMP above 32,768 values when R was
  built with it. The tests cap the package at two threads unless NOT_CRAN
  is set (tests/testthat/setup.R), and the examples draw only
  small vectors.
* Floating point: the package keeps compilers from fusing multiply-adds
  with an empty inline asm barrier rather than a compiler flag, so
  src/Makevars contains no -f flags. It computes the ziggurat's exp() and
  log1p() with its own port of fdlibm (src/zurand_fdlibm.h, Sun's notice
  preserved, credited in DESCRIPTION and inst/COPYRIGHTS) so output does not
  depend on the platform's libm.
* The package bundles or derives from third-party code, all credited in
  Authors@R and described in inst/COPYRIGHTS: Random123 (D. E. Shaw
  Research, with two headers by Los Alamos National Security and Threefry
  code derived from Doug Whiting's Skein), NumPy's ziggurat tables and
  sampler (NumPy Developers; the header is trimmed to the normal-double
  tables the package uses), fdlibm's exp and log1p (Sun Microsystems),
  McFarland's modified ziggurat and the xoshiro256++ recurrence (Blackman
  and Vigna).

## Test environments

GitHub Actions (pedrobtz/r-actions): macOS (arm64), Windows and Ubuntu
R-release, Ubuntu R-oldrel-1, Ubuntu R 4.1 (the declared minimum), Windows
R-devel, Ubuntu arm64 (GCC); the clang23, ubuntu-clang and ubuntu-gcc16
R-devel containers; nosuggests; ASan, UBSan, valgrind, rchk, LTO
and gctorture; the test suite in shuffled order; weekly 32-bit i386 and musl.
