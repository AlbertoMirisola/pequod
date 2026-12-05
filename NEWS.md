# pequod (development version)

## Bug fixes

- Preserve full-precision coefficient and overall-model p-values in
  `summary.lmres()`, including nested summaries. Compute overall-model
  p-values from unrounded F statistics, and format p-values only when printing
  so that small values are not prematurely rounded to zero. Model fitting and
  the rounding of other summary columns are unchanged.

## Development setup

- Start the development series at version 0.0.5.9000 on `develop`.
- Preserve the stable 0.0-5 version at the `v0.0-5` tag and GitHub release.
- Document separate installation paths for stable, development, and historical
  versions, and the maintainer's approval process for releases.
- Remove generated metadata from the historical source distribution and add
  the GitHub project and issue URLs.
- No changes to statistical functions or their help pages in this setup.
