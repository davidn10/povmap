## Resubmission of an archived package

povmap was archived on CRAN after version 1.0.1 because check problems were
not fixed in time. This submission is a new version that fixes those problems.
It also adds the new estimation functions developed since 1.0.1.

DRAFT. The items in brackets must be filled in before submission.

* Maintainer. The maintainer changes from Ifeanyi Edochie, the maintainer of
  version 1.0.1, to David Newhouse. Ifeanyi Edochie remains an author.
  [Ifeanyi Edochie must confirm the change to CRAN by email when CRAN asks.]
* Version. [1.0.8.9001 is a development version. Set a release version such as
  1.1.0, and update the Date field.]

## Changes since the archived version

* All R CMD check errors and warnings are fixed.
* Packages that are only used by optional features are now in Suggests and are
  loaded with requireNamespace().
* 'catboost' is an optional back end for megb(). It is not on CRAN, so it is
  not declared. It is only used when the user installs it and selects
  gbm_engine = "catboost".
* Examples that take more than a few seconds are wrapped in \donttest{}.
* Long-running tests are skipped on CRAN with testthat::skip_on_cran().

## Test environments

* [local Windows Server, R 4.5.3]
* [GitHub Actions: macOS-latest (release), windows-latest (release),
  ubuntu-latest (devel, release, oldrel-1)]
* [win-builder: release, devel]

## R CMD check results

[0 errors | 0 warnings | n notes]

* checking CRAN incoming feasibility ... NOTE
  New submission. Package was archived on CRAN.

## Downstream dependencies

There are no reverse dependencies on CRAN.
