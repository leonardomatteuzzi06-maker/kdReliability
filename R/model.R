# The same positive-dose Hill fraction is evaluated on the log concentration
# scale for numerical stability. At zero dose it is exactly zero.
model_code <- function(model) {
  amplitude <- if (model == "A") "Emax[rep[i]]" else "Emax_pop"
  effects <- if (model == "A") "Emax[j] ~ dnorm(Emax_pop, tau_Emax)" else ""
  hyper <- if (model == "A") "sd_Emax ~ dunif(0, sd_upper)\n tau_Emax <- pow(sd_Emax, -2)" else ""
  paste0("model {\n for (i in 1:N) {\n",
         "  frac[i] <- positive[i] * ilogit(h * (log_x[i] - logEC50))\n",
         "  mu[i] <- E0[rep[i]] + ", amplitude, " * frac[i]\n",
         "  y[i] ~ dnorm(mu[i], tau)\n }\n",
         " for (j in 1:J) {\n E0[j] ~ dnorm(E0_pop, tau_E0)\n", effects, "\n }\n",
         " E0_pop ~ dnorm(E0_mean, prec_y)\n Emax_pop ~ dnorm(Emax_mean, prec_y)\n",
         " logEC50 ~ dnorm(logEC50_mean, 0.0625)\n EC50 <- exp(logEC50)\n",
         " h ~ dnorm(1, 1) T(0,)\n",
         " sigma ~ dunif(0, sd_upper)\n tau <- pow(sigma, -2)\n",
         " sd_E0 ~ dunif(0, sd_upper)\n tau_E0 <- pow(sd_E0, -2)\n", hyper, "\n}\n")
}

kd_settings <- function(chains = 4L, adapt = 1000L, burn = 3000L,
                        iterations = 10000L, thin = 2L, seed = 2026L,
                        slope_min = 0.80, midpoint_min = 0.95, cv_max = 0.20,
                        rhat_max = 1.1, ess_min = 400, policy = NULL) {
  vals <- list(chains=chains, adapt=adapt, burn=burn, iterations=iterations,
               thin=thin, seed=seed, slope_min=slope_min, midpoint_min=midpoint_min,
               cv_max=cv_max, rhat_max=rhat_max, ess_min=ess_min)
  for (nm in names(vals)) {
    v <- vals[[nm]]
    if (!is.numeric(v) || length(v)!=1L || !is.finite(v)) stop(nm, " must be a finite number.")
  }
  for (nm in c("chains","adapt","burn","iterations","thin","seed")) {
    v <- vals[[nm]]
    if (v != floor(v) || v > 2147483646 || v < 1) stop(nm, " must be a positive integer.")
    vals[[nm]] <- as.integer(v)
  }
  if (chains < 2 || chains > 16 || iterations/thin < 10) stop("Use 2-16 chains and at least 10 saved draws per chain.")
  if (slope_min <= 0 || slope_min >= 1 || midpoint_min <= 0 || midpoint_min >= 1 ||
      cv_max <= 0 || rhat_max <= 1 || ess_min <= 0) stop("Invalid diagnostic thresholds.")
  # Preserve the original numeric API; a supplied policy takes precedence.
  if (is.null(policy)) {
    policy <- kd_policy(
      slope_requirement=if (slope_min==0.80) "leaning" else "custom",
      midpoint_requirement=if (midpoint_min==0.95) "well" else "custom",
      plateau_requirement=if (cv_max==0.20) "well" else "custom",
      slope_custom=slope_min, midpoint_custom=midpoint_min, cv_custom=cv_max)
  }
  vals$policy <- validate_policy(policy)
  vals
}

validate_settings <- function(settings) do.call(kd_settings, settings)

validate_data <- function(data) {
  if (!is.data.frame(data) || !all(c("dose","response","replicate") %in% names(data)))
    stop("Supply a data frame with dose, response and replicate columns.")
  d <- data.frame(dose = suppressWarnings(as.numeric(as.character(data$dose))),
                  response = suppressWarnings(as.numeric(as.character(data$response))),
                  replicate = trimws(as.character(data$replicate)), stringsAsFactors=FALSE)
  if (!nrow(d) || any(!is.finite(d$dose)) || any(!is.finite(d$response)) ||
      anyNA(d$replicate) || any(!nzchar(d$replicate)))
    stop("Missing or non-numeric doses/responses or missing replicate IDs; correct the input first.")
  if (any(d$dose < 0)) stop("Doses must be non-negative, untransformed concentrations.")
  if (length(unique(d$dose[d$dose>0])) < 3L) stop("At least three distinct positive concentrations are required.")
  if (stats::sd(d$response) == 0) stop("Constant responses cannot support this model fit.")
  d
}

jags_data <- function(d) {
  sy <- stats::sd(d$response)
  low <- mean(d$response[d$dose == min(d$dose)])
  high <- mean(d$response[d$dose == max(d$dose)])
  mid <- stats::median(d$dose)
  if (mid <= 0) mid <- stats::median(d$dose[d$dose > 0])
  lev <- unique(d$replicate)
  list(N=nrow(d), J=length(lev), y=d$response, rep=match(d$replicate,lev),
       positive=as.integer(d$dose>0), log_x=log(ifelse(d$dose>0,d$dose,mid)),
       E0_mean=low, Emax_mean=high-low, prec_y=1/(3*sy+1)^2,
       logEC50_mean=log(mid), sd_upper=10*sy+10)
}

convergence <- function(samples, settings) {
  r <- coda::gelman.diag(samples, autoburnin=FALSE, multivariate=FALSE)$psrf[,1]
  e <- coda::effectiveSize(samples)
  out <- data.frame(parameter=names(r), rhat=as.numeric(r), ess=as.numeric(e[names(r)]))
  ok <- all(is.finite(out$rhat)) && all(is.finite(out$ess)) &&
    max(out$rhat) < settings$rhat_max && min(out$ess) > settings$ess_min
  list(table=out, passed=ok, max_rhat=if(all(is.finite(out$rhat))) max(out$rhat) else NA_real_,
       min_ess=if(all(is.finite(out$ess))) min(out$ess) else NA_real_)
}

fit_one_model <- function(d, model, settings) {
  jd <- jags_data(d)
  # Explicit, reproducible and dispersed initial values for independent chains.
  offsets <- seq(-0.8,0.8,length.out=settings$chains)
  inits <- lapply(seq_len(settings$chains), function(i) {
    off <- offsets[i]
    z <- list(.RNG.name="base::Mersenne-Twister",
              .RNG.seed=as.integer((as.double(settings$seed)+104729*i+1009*(model=="B")) %% 2147483646 + 1),
              logEC50=jd$logEC50_mean+off, h=exp(off),
              E0_pop=jd$E0_mean+off*sqrt(1/jd$prec_y)/3,
              Emax_pop=jd$Emax_mean+off*sqrt(1/jd$prec_y)/3,
              sigma=jd$sd_upper*(0.04+0.02*(i-1)/settings$chains),
              sd_E0=jd$sd_upper*(0.04+0.02*(i-1)/settings$chains))
    if(model=="A") z$sd_Emax <- z$sd_E0
    z
  })
  con <- textConnection(model_code(model)); on.exit(close(con), add=TRUE)
  j <- rjags::jags.model(con, data=jd, inits=inits, n.chains=settings$chains, n.adapt=0, quiet=TRUE)
  adapted <- rjags::adapt(j, n.iter=settings$adapt, end.adaptation=FALSE, progress.bar="none")
  # Do not start posterior sampling if adaptation failed.
  if (!adapted) adapted <- rjags::adapt(j, n.iter=settings$adapt, end.adaptation=FALSE, progress.bar="none")
  if (!adapted) stop("JAGS adaptation incomplete after two adaptation blocks.")
  rjags::adapt(j, n.iter=1, end.adaptation=TRUE, progress.bar="none")
  stats::update(j, n.iter=settings$burn, progress.bar="none")
  vars <- c("logEC50","EC50","h","E0_pop","Emax_pop","sigma","sd_E0","E0")
  if(model=="A") vars <- c(vars,"sd_Emax","Emax")
  samples <- rjags::coda.samples(j, variable.names=vars, n.iter=settings$iterations,
                                thin=settings$thin, progress.bar="none")
  diag <- convergence(samples, settings)
  list(samples=samples, convergence=diag, priors=jd[c("E0_mean","Emax_mean","prec_y","logEC50_mean","sd_upper")])
}

kd_diagnostics <- function(draws, doses, settings=kd_settings()) {
  settings <- validate_settings(settings)
  draws <- as.matrix(draws)
  if (!all(c("h","EC50","Emax_pop") %in% colnames(draws)) || !nrow(draws) ||
      any(!is.finite(draws[,c("h","EC50","Emax_pop"),drop=FALSE])) || nrow(draws)<2 ||
      any(draws[,"h"]<=0) || any(draws[,"EC50"]<=0)) stop("Invalid posterior draws.")
  pos <- doses[is.finite(doses) & doses>0]
  if(length(unique(pos))<2) stop("At least two distinct positive doses are needed.")
  ps <- mean(draws[,"h"] > 1)
  pm <- mean(draws[,"EC50"] > min(pos) & draws[,"EC50"] < max(pos))
  m <- mean(draws[,"Emax_pop"])
  cv <- if(m==0) Inf else stats::sd(draws[,"Emax_pop"])/abs(m)
  assess_diagnostics(ps,pm,cv,settings$policy)
}

fit_kd <- function(data, settings=kd_settings(), model=c("auto","A","B")) {
  d <- validate_data(data); settings <- validate_settings(settings); model <- match.arg(model)
  candidates <- if(model=="auto") c("A","B") else model
  attempts <- list(); chosen <- NULL
  for (m in candidates) {
    a <- tryCatch(fit_one_model(d,m,settings), error=function(e) list(error=conditionMessage(e)))
    attempts[[m]] <- a
    if (!is.null(a$convergence)) {
      chosen <- m
      if (a$convergence$passed) break
    }
  }
  nrep <- length(unique(d$replicate))
  result <- list(data=d, settings=settings, attempts=attempts, model=chosen,
                 converged=FALSE, status="Unassessable: model fitting failed", diagnostics=NULL,
                 estimate=NULL, notes=c(if(nrep==1) "Only one replicate series: random-effect variances are weakly informed.",
                   if(!any(d$dose==0)) "No zero-dose control; baseline may be extrapolated.",
                   if(stats::median(d$dose)<=0) "Median dose is zero; positive-dose median used for logEC50 prior."))
  if (!is.null(chosen)) {
    a <- attempts[[chosen]]
    result$converged <- a$convergence$passed
    result$status <- if(result$converged) "Converged" else "Unassessable: convergence criteria not met"
    if(result$converged) {
      draws <- as.matrix(a$samples)
      dg <- tryCatch(kd_diagnostics(draws,d$dose,settings),error=function(e)e)
      if(inherits(dg,"error")) {
        result$status <- paste("Unassessable:", conditionMessage(dg))
      } else {
        result$diagnostics <- dg
        result$estimate <- t(vapply(c("EC50","h","E0_pop","Emax_pop","sigma"), function(v) {
          x <- draws[,v]; c(median=stats::median(x), lower=unname(stats::quantile(x,0.025)), upper=unname(stats::quantile(x,0.975)))
        }, numeric(3)))
        result$status <- assessment_status(dg)
      }
    }
  }
  class(result) <- "kd_fit"; result
}

summary_row <- function(fit, compound) {
  d <- fit$diagnostics; est <- fit$estimate
  a <- if(!is.null(fit$model)) fit$attempts[[fit$model]] else NULL
  get <- function(n) if(is.null(d)) NA else d[[n]]
  p <- validate_settings(fit$settings)$policy
  rules <- policy_rules(p)
  row <- data.frame(compound=compound, model=if(is.null(fit$model)) NA_character_ else fit$model,
             converged=fit$converged, status=fit$status,
             ec50=if(is.null(est)) NA_real_ else est["EC50","median"],
             ec50_lower=if(is.null(est)) NA_real_ else est["EC50","lower"],
             ec50_upper=if(is.null(est)) NA_real_ else est["EC50","upper"],
             p_h_gt_1=get("p_h_gt_1"), p_ec50_in_range=get("p_ec50_in_range"), cv_emax=get("cv_emax"),
             sigmoidicity_class=if(is.null(d)) "Unassessable" else d$sigmoidicity_class,
             identifiability_class=if(is.null(d)) "Unassessable" else d$identifiability_class,
             plateau_class=if(is.null(d)) "Unassessable" else d$plateau_class,
             slope_pass=get("slope_pass"), midpoint_pass=get("midpoint_pass"), plateau_pass=get("plateau_pass"), all_pass=get("all_pass"),
             slope_rule=rule_text(rules$slope), midpoint_rule=rule_text(rules$midpoint), plateau_rule=rule_text(rules$plateau),
             rhat_max=fit$settings$rhat_max, ess_min=fit$settings$ess_min,
             max_rhat=if(is.null(a)) NA_real_ else a$convergence$max_rhat,
             min_ess=if(is.null(a)) NA_real_ else a$convergence$min_ess,
             observations=nrow(fit$data), replicates=length(unique(fit$data$replicate)),
             notes=paste(fit$notes, collapse="; "), stringsAsFactors=FALSE)
  cbind(row,policy_columns(p))
}

fit_kd_batch <- function(data, settings=kd_settings(), model=c("auto","A","B"), progress=NULL) {
  settings <- validate_settings(settings); model <- match.arg(model)
  if(!is.data.frame(data) || !nrow(data)) stop("Upload a non-empty data frame.")
  if(!"compound" %in% names(data)) data$compound <- "Sample 1"
  ids <- trimws(as.character(data$compound))
  if(anyNA(ids)||any(!nzchar(ids))) stop("Compound identifiers cannot be blank.")
  ids_unique <- unique(ids); fits <- stats::setNames(vector("list",length(ids_unique)),ids_unique)
  for(i in seq_along(ids_unique)) {
    id <- ids_unique[i]
    if(is.function(progress)) progress(i,length(ids_unique),id)
    fits[[id]] <- tryCatch(fit_kd(data[ids==id,,drop=FALSE],settings,model),error=function(e) {
      structure(list(data=data[ids==id,,drop=FALSE], settings=settings, attempts=list(), model=NULL,
                     converged=FALSE, status=paste("Unassessable:",conditionMessage(e)),
                     diagnostics=NULL, estimate=NULL, notes=character()),class="kd_fit")
    })
  }
  list(summary=do.call(rbind,Map(summary_row,fits,names(fits))),fits=fits,settings=settings, model=model)
}
