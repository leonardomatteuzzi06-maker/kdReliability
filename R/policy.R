# Classification policy is independent of model fitting and MCMC convergence.
# The defaults reproduce the descriptive and acceptance boundaries of v0.2.0.
kd_policy <- function(slope_low = 0.025, slope_uncertain = 0.20,
                      slope_leaning = 0.80, slope_confident = 0.975,
                      midpoint_moderate = 0.50, midpoint_well = 0.95,
                      cv_well = 0.20, cv_moderate = 0.50,
                      slope_requirement = "leaning", midpoint_requirement = "well",
                      plateau_requirement = "well", slope_custom = 0.80,
                      midpoint_custom = 0.95, cv_custom = 0.20) {
  p <- list(slope_low=slope_low, slope_uncertain=slope_uncertain,
            slope_leaning=slope_leaning, slope_confident=slope_confident,
            midpoint_moderate=midpoint_moderate, midpoint_well=midpoint_well,
            cv_well=cv_well, cv_moderate=cv_moderate,
            slope_requirement=slope_requirement, midpoint_requirement=midpoint_requirement,
            plateau_requirement=plateau_requirement, slope_custom=slope_custom,
            midpoint_custom=midpoint_custom, cv_custom=cv_custom)
  numeric_fields <- c("slope_low","slope_uncertain","slope_leaning","slope_confident",
                      "midpoint_moderate","midpoint_well","cv_well","cv_moderate",
                      "slope_custom","midpoint_custom","cv_custom")
  for (nm in numeric_fields) {
    v <- p[[nm]]
    if (!is.numeric(v) || length(v)!=1L || !is.finite(v))
      stop(nm, " must be a single finite number.")
  }
  sl <- unlist(p[c("slope_low","slope_uncertain","slope_leaning","slope_confident")])
  mi <- unlist(p[c("midpoint_moderate","midpoint_well")])
  if (any(sl<=0 | sl>=1) || any(diff(sl)<=0))
    stop("Hill-slope boundaries must be strictly increasing, between 0 and 1.")
  if (any(mi<=0 | mi>=1) || any(diff(mi)<=0))
    stop("Midpoint probability boundaries must be strictly increasing, between 0 and 1.")
  if (cv_well<=0 || cv_moderate<=cv_well)
    stop("Plateau CV boundaries must satisfy 0 < well < moderate.")
  if (slope_custom<0 || slope_custom>1 || midpoint_custom<0 || midpoint_custom>1 || cv_custom<=0)
    stop("Custom probability requirements must be between 0 and 1; custom CV must be positive.")
  choices <- list(
    slope_requirement=c("confident","leaning","uncertain","leaning_non","any","custom","ignore"),
    midpoint_requirement=c("well","moderate","any","custom","ignore"),
    plateau_requirement=c("well","moderate","any","custom","ignore"))
  for (nm in names(choices)) {
    v <- p[[nm]]
    if (!is.character(v) || length(v)!=1L || is.na(v) || !v %in% choices[[nm]])
      stop("Invalid ",nm,". Choose: ",paste(choices[[nm]],collapse=", "),".")
  }
  if (all(unlist(p[names(choices)])=="ignore"))
    stop("Select at least one diagnostic for the overall assessment.")
  p
}

validate_policy <- function(policy) {
  if (!is.list(policy)) stop("Supply a policy created with kd_policy().")
  do.call(kd_policy, policy)
}

classify_diagnostics <- function(ps, pm, cv, policy=kd_policy()) {
  p <- validate_policy(policy)
  list(
    sigmoidicity_class=if (ps > p$slope_confident) "Confidently sigmoidal" else if (ps >= p$slope_leaning) "Leaning sigmoidal" else if (ps >= p$slope_uncertain) "Uncertain" else if (ps >= p$slope_low) "Leaning non-sigmoidal" else "Confidently non-sigmoidal",
    identifiability_class=if (pm >= p$midpoint_well) "Well identified" else if (pm >= p$midpoint_moderate) "Moderately identified" else "Largely extrapolated",
    plateau_class=if (cv < p$cv_well) "Well estimated" else if (cv < p$cv_moderate) "Moderately estimated" else "Poorly estimated")
}

# Rules use the same inequality as the corresponding descriptive category.
policy_rules <- function(policy) {
  p <- validate_policy(policy)
  r <- function(op, cutoff=NA_real_) list(operator=op, cutoff=cutoff)
  list(
    slope=switch(p$slope_requirement,
      confident=r(">",p$slope_confident), leaning=r(">=",p$slope_leaning),
      uncertain=r(">=",p$slope_uncertain), leaning_non=r(">=",p$slope_low),
      any=r("any"), custom=r(">=",p$slope_custom), ignore=r("ignore")),
    midpoint=switch(p$midpoint_requirement,
      well=r(">=",p$midpoint_well), moderate=r(">=",p$midpoint_moderate),
      any=r("any"), custom=r(">=",p$midpoint_custom), ignore=r("ignore")),
    plateau=switch(p$plateau_requirement,
      well=r("<",p$cv_well), moderate=r("<",p$cv_moderate),
      any=r("any"), custom=r("<",p$cv_custom), ignore=r("ignore")))
}

rule_text <- function(rule) {
  if (rule$operator=="ignore") return("Excluded from overall assessment")
  if (rule$operator=="any") return("Any assessable classification")
  paste(rule$operator,format(rule$cutoff,digits=15,trim=TRUE))
}

assess_diagnostics <- function(ps, pm, cv, policy) {
  p <- validate_policy(policy)
  rules <- policy_rules(p)
  check <- function(x,r) switch(r$operator,
    ">"=x>r$cutoff, ">="=x>=r$cutoff, "<"=x<r$cutoff,
    "any"=TRUE, "ignore"=NA)
  pass <- c(check(ps,rules$slope),check(pm,rules$midpoint),check(cv,rules$plateau))
  c(list(p_h_gt_1=ps, p_ec50_in_range=pm, cv_emax=cv,
         slope_pass=pass[1], midpoint_pass=pass[2], plateau_pass=pass[3],
         all_pass=all(pass[!is.na(pass)]),
         slope_rule=rule_text(rules$slope), midpoint_rule=rule_text(rules$midpoint),
         plateau_rule=rule_text(rules$plateau)),
    classify_diagnostics(ps,pm,cv,p))
}

assessment_status <- function(d) {
  if (isTRUE(d$all_pass)) "Selected requirements met" else "Interpret with caution"
}

policy_columns <- function(policy) {
  p <- validate_policy(policy)
  names(p) <- paste0("policy_",names(p))
  as.data.frame(p,stringsAsFactors=FALSE)
}

# Reassess an already fitted object, never refit or re-evaluate convergence.
reclassify_kd <- function(result, policy=kd_policy()) {
  p <- validate_policy(policy)
  if (inherits(result,"kd_fit")) {
    result$settings <- validate_settings(result$settings)
    result$settings$policy <- p
    if (isTRUE(result$converged) && !is.null(result$diagnostics)) {
      d <- result$diagnostics
      result$diagnostics <- assess_diagnostics(d$p_h_gt_1,d$p_ec50_in_range,d$cv_emax,p)
      result$status <- assessment_status(result$diagnostics)
    }
    return(result)
  }
  if (is.list(result) && is.list(result$fits) && length(result$fits)>0 &&
      all(vapply(result$fits,inherits,logical(1),"kd_fit"))) {
    result$settings <- validate_settings(result$settings)
    result$settings$policy <- p
    old <- result$summary
    result$fits <- lapply(result$fits,reclassify_kd,policy=p)
    result$summary <- do.call(rbind,Map(summary_row,result$fits,names(result$fits)))
    # Preserve extra metadata (e.g. concentration units) on matching compounds.
    if (is.data.frame(old) && "compound" %in% names(old)) {
      idx <- match(result$summary$compound, old$compound)
      for (nm in setdiff(names(old),names(result$summary))) result$summary[[nm]] <- old[[nm]][idx]
    }
    return(result)
  }
  stop("Provide a result from fit_kd() or fit_kd_batch().")
}

# Portable profile: one CSV row, exactly the fields accepted by kd_policy.
read_policy_csv <- function(path) {
  x <- utils::read.csv(path,stringsAsFactors=FALSE,check.names=FALSE)
  if (nrow(x)!=1L || anyDuplicated(names(x)) ||
      !setequal(names(x), names(kd_policy())))
    stop("Choose a one-row classification profile CSV exported by kdReliability.")
  validate_policy(as.list(x[1,,drop=FALSE]))
}
