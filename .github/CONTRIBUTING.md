# Development and releases

## Branches and versions

- `main` is the default branch and contains the official stable package.
- `develop` contains the next version. Start feature branches from `develop`
  and target `develop` when opening pull requests for new functionality.
- `v0.0-5` preserves the historical stable baseline. Do not move or delete
  published release tags.
- Development versions use an additional numeric component, starting at
  `0.0.5.9000`. Decide the next release number when its scope is known.

## Working locally

Clone this repository and check out `develop`. Use a separate R library or
project environment for development so that testing does not replace a stable
installation used for existing analyses. `devtools::load_all()` can load the
working package during development without installing it into that library.

Keep changes focused. Update function documentation and `NEWS.md` with each
user-facing change, and add tests that exercise the statistical behavior being
changed. Record intentional changes to arguments, return values, and results,
including migration instructions when existing scripts need adjustment.

Write all package-generated errors, warnings, informational messages, and
default labels in printed output and plots in English.

## Validation before a release

Before a new version is made official:

1. Check statistical results against reference calculations and the stable
   baseline, explaining any intended differences.
2. Run the package tests and examples, including two-way and three-way
   interactions, centering methods, simple slopes, and plots.
3. Build the package and run `R CMD check --as-cran`, or
   `devtools::check(args = "--as-cran")`. Resolve errors and warnings and assess
   all notes. Check supported versions of R on Windows, macOS, and Linux.
4. Review dependencies, documentation, release notes, and compatibility with
   existing user scripts.

These are release criteria, not a claim that automated checks are already
configured or that the current development branch is ready for CRAN.

## Approval and publication

Prepare a pull request from `develop` to `main` with the final changes and
validation results. Merging this pull request, publishing the new official
release, and submitting to CRAN each require Alberto Mirisola's explicit
approval. Do not enable automatic merging or automatic publication.

For an approved release, finalize the version and release notes, update the
README to identify the stable release, merge into `main`, and create a new
tag and GitHub release. Keep all earlier release tags available. Then sync
`develop` with `main`, increment its development version, and restore the
development notice.

CRAN submission is a separate step. Clarify the package name with the CRAN
team before preparing a submission; do not assume that a GitHub release has
been accepted by CRAN.
