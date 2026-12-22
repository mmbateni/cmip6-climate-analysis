# Before publishing on GitHub

- [ ] Confirm the repository description: reconstructed R implementation, unless original scripts are restored and verified.
- [ ] Confirm the bibliographic metadata and English translation of the Persian paper title with the published citation.
- [ ] Check model ensemble IDs, data versions, coordinates, calendars and units against the original downloads.
- [ ] Confirm Kerman baseline and seasonal grouping, KGE definition and test settings, and KDE bandwidth.
- [ ] Confirm AMP window convention, pooled trend ordering, GEV fitting settings and reference year.
- [ ] Run `Rscript tests/test_methods.R` and `Rscript run_analysis.R demo` locally and inspect warnings.
- [ ] Run both workflows on authorized input data. Inspect computed skill metrics, selected models, trend tests, fitted distributions and recurrence changes for numerical validity. Preserve independently computed findings; published values are not acceptance criteria.
- [ ] Inspect `fit_failures.csv`; resolve or document all failed fits.
- [ ] Record R/package versions; optionally use `renv::init()` and `renv::snapshot()` after verifying results. Do not claim an unverified lockfile.
- [ ] Confirm license and coauthor permissions. Do not upload the article PDFs or restricted data without authorization.
- [ ] Create a GitHub repository, upload the contents of this folder (including `.github` and `.gitignore`), and confirm Actions tests succeed.

Suggested repository name: `cmip6-climate-analysis-iran`.

Suggested description: `R workflows for CMIP6 bias correction, precipitation and temperature distribution analysis, and pooled non-stationary IDF curves in Iran.`
