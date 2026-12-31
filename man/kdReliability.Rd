\name{kdReliability}
\alias{kdReliability}
\alias{run_app}
\alias{fit_kd}
\alias{fit_kd_batch}
\alias{kd_settings}
\alias{kd_policy}
\alias{reclassify_kd}
\alias{kd_diagnostics}
\alias{plot_kd}
\alias{example_data}
\title{Bayesian Hill reliability assessment}
\description{Development package for hierarchical Hill curve fitting using JAGS, with an interactive Shiny interface.}
\usage{
run_app(...)
fit_kd(data, settings = kd_settings(), model = c("auto", "A", "B"))
fit_kd_batch(data, settings = kd_settings(), model = c("auto", "A", "B"),
  progress = NULL)
kd_settings(chains = 4L, adapt = 1000L, burn = 3000L,
  iterations = 10000L, thin = 2L, seed = 2026L,
  slope_min = 0.80, midpoint_min = 0.95, cv_max = 0.20,
  rhat_max = 1.1, ess_min = 400, policy = NULL)
kd_policy(slope_low = 0.025, slope_uncertain = 0.20,
  slope_leaning = 0.80, slope_confident = 0.975,
  midpoint_moderate = 0.50, midpoint_well = 0.95,
  cv_well = 0.20, cv_moderate = 0.50,
  slope_requirement = "leaning", midpoint_requirement = "well",
  plateau_requirement = "well", slope_custom = 0.80,
  midpoint_custom = 0.95, cv_custom = 0.20)
reclassify_kd(result, policy = kd_policy())
kd_diagnostics(draws, doses, settings = kd_settings())
plot_kd(fit, log_dose = TRUE, unit = "input units")
example_data()
}
\arguments{
\item{...}{Additional arguments to shiny::runApp.}
\item{data}{Data frame with numeric dose, numeric response and replicate identifiers. Batch fitting optionally accepts a compound column.}
\item{settings}{List returned by kd_settings.}
\item{model}{Automatic Model A then B fallback, or a specific model.}
\item{progress}{Optional function receiving compound index, total and identifier.}
\item{chains,adapt,burn,iterations,thin,seed}{MCMC chain count, adaptation, burn-in, sampling iterations per chain, thinning and seed.}
\item{slope_min,midpoint_min,cv_max}{Legacy numeric acceptance cutoffs, used only when policy is NULL.}
\item{policy}{Classification policy returned by kd_policy. When supplied, it overrides legacy numeric acceptance cutoffs.}
\item{slope_low,slope_uncertain,slope_leaning,slope_confident}{Four strictly increasing Hill slope probability boundaries, between zero and one. The confident class is strictly above slope_confident.}
\item{midpoint_moderate,midpoint_well}{Increasing midpoint probability boundaries between zero and one; lower boundaries are inclusive.}
\item{cv_well,cv_moderate}{Positive, increasing exclusive upper CV boundaries.}
\item{slope_requirement}{One of confident, leaning, uncertain, leaning_non, any, custom or ignore.}
\item{midpoint_requirement,plateau_requirement}{One of well, moderate, any, custom or ignore.}
\item{slope_custom,midpoint_custom,cv_custom}{Numeric cutoffs used when the respective requirement is custom. Probability cutoffs are inclusive; CV is exclusive.}
\item{result}{An existing fit_kd or fit_kd_batch result to reclassify without sampling.}
\item{rhat_max,ess_min}{Strict convergence thresholds.}
\item{draws}{Posterior draw matrix with h, EC50 and Emax_pop columns.}
\item{doses}{Numeric concentration vector.}
\item{fit}{Result from fit_kd.}
\item{log_dose}{Use log-dose display with zero shown separately.}
\item{unit}{Concentration unit label; no conversion.}
}
\value{fit_kd returns a list of model attempts, posterior summaries, diagnostics and status. fit_kd_batch returns a summary data frame and named fits. kd_settings and kd_diagnostics return lists; kd_diagnostics includes numerical diagnostics, descriptive classes and threshold flags. kd_policy returns a validated list of descriptive boundaries and independent acceptance requirements. reclassify_kd returns an updated fit or batch with revised diagnostic classes, rules and flags, without changing model fitting or convergence. Excluded criteria retain descriptive classes and have missing pass flags. example_data returns synthetic long-format data. plot_kd draws a plot; run_app launches Shiny.}
\details{Nonconverged fits are unassessable. The EC50 midpoint is an apparent Kd only if the assay supports that interpretation. This prototype requires validation against the original manuscript analysis before scientific use.}
\examples{
head(example_data())
kd_settings()
kd_policy(slope_requirement = "confident")
}
