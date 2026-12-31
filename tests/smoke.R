# Opt-in integration test; stochastic convergence is deliberately not asserted.
if (identical(Sys.getenv("KD_RUN_JAGS_TESTS"),"true")) {
  library(kdReliability)
  d <- subset(example_data(),compound=="Synthetic_A")
  f <- fit_kd(d, kd_settings(adapt=1000,burn=1000,iterations=2000,thin=1))
  stopifnot(length(f$attempts)>0, any(vapply(f$attempts,function(a) !is.null(a$samples),logical(1))))
  if(!f$converged) stopifnot(is.null(f$diagnostics),is.null(f$estimate))
}
