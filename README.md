# kdReliability 0.3.0 — development prototype

An installable R package with a local Shiny app and reproducible R API for Bayesian reliability assessment of dose-response midpoints. **Not yet validated against the original manuscript code or experimental data.** Not a CRAN release.

## Install and launch

1. Install R (4.1 or later) and JAGS (the major version required by your installed rjags) for your operating system: https://mcmc-jags.sourceforge.io/ (JAGS is a separate system dependency, not an R package). On Windows use the JAGS installer; on macOS use a compatible JAGS distribution; on Debian/Ubuntu `sudo apt install jags`.
2. In R/RStudio run the following. Replace the archive path with the downloaded file's location; Windows users do not need to extract it first if installing from source succeeds. The package itself has no compiled code.

```r
install.packages(c("shiny", "rjags", "coda", "readxl"))
install.packages("/path/to/kdReliability_0.3.0.tar.gz", repos = NULL, type = "source")
library(kdReliability)
run_app()
```

If installing from the extracted source directory instead, use `install.packages("/path/to/kdReliability", repos=NULL, type="source")`. On systems where source installation requires build tools, follow your R installation's instructions. Verify JAGS with `rjags::jags.version()`.

## Customising classification in Shiny

1. Open the **Classification settings** tab, before or after fitting a dataset.
2. Choose the minimum acceptable classification for each diagnostic. For example, choose **Confidently sigmoidal** to require P(h > 1) > 0.975, or **Leaning sigmoidal or better (moderate)** to require P(h > 1) >= 0.80 under the original boundaries. For the midpoint and plateau, choose well or moderately identified/estimated, as appropriate.
3. For exact acceptance cutoffs, select **Custom probability cutoff** or **Custom CV cutoff**, then enter the number. Probability cutoffs are inclusive (>=); the CV cutoff is exclusive (<). Alternatively, accept any assessable class or exclude an individual diagnostic from the overall decision. At least one diagnostic must be included. All three are still calculated and displayed.
4. Independently edit the eight numerical category boundaries to change the descriptive classifications themselves. Inputs must be ordered; invalid settings block classification and result export until corrected. Requirements based on categories automatically track their edited boundaries.
5. Review the live rules and classification ranges. Results and individual interpretations update without refitting. Posterior draws, EC50 estimates, intervals, and convergence do not change. A failed or nonconverged fit remains unassessable.
6. Reset to the original v0.2.0 settings or use the strict sigmoidicity preset (original boundaries with confidently sigmoidal required). Use **Export classification profile** and **Import classification profile (CSV)** to reuse settings. The result CSV includes the effective rules, all policy values and convergence settings for each compound; the full RDS includes policy and fits.

The distinction between a descriptive category and a user-selected acceptance decision is intentional. For example, P(h > 1) = 0.88 is "Leaning sigmoidal" under the original boundaries regardless of whether the researcher requires that category or confidently sigmoidal. Relaxing requirements is not evidence that the fit becomes scientifically more reliable. Choose and document the policy prospectively where possible.

The original v0.2.0 acceptance setting is preserved for backward compatibility; it is **not** a claim that this is the final manuscript's favourable threshold. Confirm the final manuscript definitions before making research claims. Advanced MCMC settings also expose R-hat and ESS cutoffs: changes to these affect model fallback and convergence and require refitting (unlike classification settings).

## Data format

Use one observation per row, one compound per group, and a consistent concentration unit. The app accepts CSV or XLSX and lets users map arbitrary column names to these fields. The R API requires these names:

| compound (optional) | dose | response | replicate |
|---|---:|---:|---|
| Ligand_01 | 0 | 100.2 | R1 |
| Ligand_01 | 0.01 | 103.1 | R1 |
| Ligand_01 | 0.1 | 121.7 | R1 |
| Ligand_01 | 1 | 202.5 | R1 |
| Ligand_01 | 0 | 98.5 | R2 |
| Ligand_01 | 0.01 | 100.1 | R2 |

Supply the complete dataset, not just these illustrative rows. Replicate IDs must correspond to actual titration series, not individual points. Do not log-transform concentrations. A zero-dose control is optional but recommended. Negative responses are accepted. Missing values and negative concentrations are rejected rather than silently dropped. At least three distinct positive concentrations are required as a provisional input guard. Convert wide layouts (one replicate per column) to long format before importing. The example file contains two synthetic compounds with 3 replicate series each; it is not experimental data. Concentration units in the UI are a label only; no conversion is performed.

## Scriptable API

```r
library(kdReliability)
d <- example_data()
s <- kd_settings(seed = 2026)
res <- fit_kd_batch(d, settings = s)
res$summary
plot_kd(res$fits[[1]], unit = "uM")
write.csv(res$summary, "results.csv", row.names = FALSE)
saveRDS(res, "analysis.rds")

# One titration (do not pass multiple compounds to fit_kd)
f <- fit_kd(subset(d, compound == "Synthetic_A"))
f$estimate             # NULL if unassessable
f$diagnostics          # NULL if unassessable
f$attempts             # both attempted models, chains and convergence diagnostics
```

### Custom policy and reclassification through R

```r
# Require strict slope evidence but accept intermediate midpoint and plateau classes.
policy <- kd_policy(slope_requirement = "confident",
                    midpoint_requirement = "moderate",
                    plateau_requirement = "moderate")
settings <- kd_settings(policy = policy)
fit <- fit_kd_batch(example_data(), settings = settings)

# Reassess the same posterior without resampling.
moderate <- kd_policy(slope_requirement = "leaning",
                      midpoint_requirement = "moderate",
                      plateau_requirement = "moderate")
updated <- reclassify_kd(fit, moderate)
updated$summary

# Change actual class boundaries and use an independent custom CV requirement.
custom <- kd_policy(slope_leaning = 0.75, slope_confident = 0.95,
                    midpoint_moderate = 0.60, midpoint_well = 0.90,
                    cv_well = 0.25, cv_moderate = 0.60,
                    plateau_requirement = "custom", cv_custom = 0.35)
updated <- reclassify_kd(fit, custom)
```

Allowed requirements: slope = confident, leaning, uncertain, leaning_non, any, custom, ignore; midpoint/plateau = well, moderate, any, custom, ignore. "Any" accepts any assessable class; "ignore" excludes the criterion from the decision. Legacy kd_settings(slope_min=..., midpoint_min=..., cv_max=...) arguments still work when no explicit policy is supplied. If a policy is supplied, its rules take precedence; inspect settings$policy for effective settings.

## Statistical specification

For concentration x and replicate j, use y_ij ~ Normal(mu_ij, sigma^2), with mu_ij = E0_j + Emax_j * x^h/(EC50^h + x^h). Model A has random baseline and amplitude; Model B has random baseline and shared population amplitude. Both share positive h and EC50. The program evaluates the Hill fraction as `ilogit(h*(log(x)-logEC50))` for positive x and zero for x=0, mathematically equivalent to the original fraction.

- E0_pop and Emax_pop are normal with means respectively the mean response at the lowest tested dose and the difference of the mean responses at the highest and lowest doses. Both prior SDs are 3*sY+1, where sY is the sample SD of all observed responses for that compound.
- logEC50 ~ Normal(log(median observed dose), variance 16). If the median is zero, the positive-dose median is used instead (implementation safeguard). The prior is data-dependent; sensitivity to this choice should be examined.
- h ~ Normal(1, variance 1) truncated to positive values.
- sigma, sd_E0 and (Model A) sd_Emax have Uniform(0, 10*sY+10) priors. Replicate effects are normal around their population means with corresponding random-effect SDs.
- Default: four chains, 1,000 adaptation iterations (a second block if needed), 3,000 burn-in iterations, 10,000 sampling iterations per chain, thin=2, seed=2026. These settings are provisional until matched to the original experimental scripts.
- Convergence: coda Gelman-Rubin point estimate (not rank-normalised split R-hat), and coda effectiveSize across chains, on all monitored parameters including individual random effects and EC50. Strict max R-hat <1.1 and min ESS >400. Model A first; if fitting or convergence fails, Model B is attempted. Nonconverged fits receive no scientific classification or reported midpoint estimate; traces remain inspectable.
- P(h>1) >= 0.80; P(min positive dose < EC50 < max positive dose) >= 0.95; CV(Emax_pop) = posterior SD / abs(posterior mean) < 0.20. All three must pass. A zero posterior mean produces infinite CV. P(h>1) is an operational slope criterion, not a mathematical definition of log-dose sigmoidicity (h=1 is also sigmoidal). The stronger P(h>1)>0.975 threshold is distinct from the operational reliability cutoff. Descriptive categories are now displayed in the app and returned by the R API. The following are the original default classification boundaries, provisionally pending comparison with the original manuscript and scripts. They can now be edited independently of the chosen acceptance requirements using kd_policy() or Shiny.

| Diagnostic | Range | Classification |
|---|---|---|
| P(h>1) | >0.975 | Confidently sigmoidal |
| P(h>1) | [0.80, 0.975] | Leaning sigmoidal |
| P(h>1) | [0.20, 0.80) | Uncertain |
| P(h>1) | [0.025, 0.20) | Leaning non-sigmoidal |
| P(h>1) | <0.025 | Confidently non-sigmoidal |
| Midpoint probability | >=0.95 | Well identified |
| Midpoint probability | [0.50, 0.95) | Moderately identified |
| Midpoint probability | <0.50 | Largely extrapolated |
| Amplitude CV | <0.20 | Well estimated |
| Amplitude CV | [0.20, 0.50) | Moderately estimated |
| Amplitude CV | >=0.50 | Poorly estimated |

The Shiny interface assigns "Selected requirements met" only when every included diagnostic satisfies the active policy; otherwise it assigns "Interpret with caution". Failed fits and failed diagnostics have no scientific classification ("Unassessable"). Excluded diagnostics retain their descriptive class and have an NA pass flag; the active rule identifies the exclusion.
- Report posterior medians and equal-tailed 95% credible intervals. Plot posterior median of the population mean curve and pointwise 95% credible bands using up to 2,000 evenly spaced posterior draws for display. This is not a predictive interval. EC50 is an apparent Kd only when the binding assay justifies the interpretation.

The package does not claim a mechanistic binding interpretation or a universally valid number of additional replicates. It provides diagnostic-specific suggestions for reviewing the experiment. One-replicate data are flagged because random-effect variances are weakly informed.

## Outputs

The summary CSV includes one row per compound, midpoint estimate and interval, all three diagnostics, descriptive classification columns, individual pass flags, effective rule text and every policy boundary/requirement, overall status, model used, convergence statistics and notes. The RDS contains the data, settings, attempted models, posterior draws, and per-parameter convergence statistics. The app also shows trace plots, downloadable posterior draws, and population-mean curves. Data stay in the R process when the app runs locally; deployment to a server changes that privacy model. Large datasets may take considerable time; this prototype uses serial fits and retains all attempted chains in memory.

## Validation before publication

- Replace the provisional maintainer metadata and confirm author order and licence with collaborators/institution.
- Compare all model priors, initialisation, MCMC settings, monitored parameters, fallback policy, posterior summary conventions, and exact thresholds against the final analysis scripts. In particular confirm the strict CV boundary and which parameters enter convergence checks.
- Run `R CMD build kdReliability` and `R CMD check kdReliability_0.3.0.tar.gz` with JAGS and dependencies installed. Unit tests are in `tests/`, including custom boundaries, exact equality, policy round-trip, reclassification invariants and a mock Shiny server test. These tests are included but runtime verification of v0.3.0 is outstanding. Run the opt-in JAGS smoke test using `Sys.setenv(KD_RUN_JAGS_TESTS="true")` before sourcing `tests/smoke.R` in an installed package session.
- Refit the original raw experimental data, compare compound-by-compound with the final verification workbook (rather than relying only on aggregate counts), rerun simulations, and review discrepant fits. Validate decreasing curves, flat/noisy data, extrapolated midpoint, zero controls and unbalanced replicates.
- Run the app interactively, including real CSV/XLSX uploads, column mapping, exports, and failure handling. Do not cite or distribute the prototype as validated software until these checks pass.

Dependencies: R, JAGS, rjags, coda, shiny and readxl. See `?fit_kd`, `?kd_settings`, and `?run_app`.
