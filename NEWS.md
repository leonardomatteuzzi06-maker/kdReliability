# kdReliability 0.3.0

- Add editable boundaries for all descriptive diagnostic categories and independent minimum-class or custom numeric acceptance requirements.
- Allow exclusion of individual criteria from the overall decision while retaining their diagnostics; reject policies excluding all criteria.
- Preserve the v0.2.0 defaults and provide a strict sigmoidicity preset.
- Reclassify existing fit and batch objects without sampling; Shiny results update immediately using the active policy.
- Export effective rules, policy parameters and convergence cutoffs in CSV and RDS; import/export reusable classification profiles.
- Expose R-hat and ESS thresholds before fitting; do not reclassify a failed fit as assessable.
- Add deterministic boundary, profile, reclassification and mock-server tests.
- The likelihood, priors, posterior computations, default MCMC and fallback logic are unchanged. Runtime testing and scientific validation remain outstanding.

# kdReliability 0.2.0

- Add five Hill-slope classes, three midpoint-identifiability classes and three amplitude-precision classes, with explicit boundaries.
- Show diagnostic values and colour-coded labels in the Shiny results and individual-fit tabs; include classification columns in CSV/RDS/API results.
- Report an overall interpretation while preserving convergence failure status and programmatic pass flags.
- Add per-compound interpretations, experimental considerations and an in-app classification guide.
- Check whether rjags can load and JAGS is accessible before enabling fitting.
- Leave likelihood, priors, initialisation, sampling, fallback and convergence settings unchanged from 0.1.0.
- Add deterministic boundary tests. R/JAGS runtime checks and manuscript comparison remain outstanding.
