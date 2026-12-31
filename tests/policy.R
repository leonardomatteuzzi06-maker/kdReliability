library(kdReliability)
check <- kdReliability:::assess_diagnostics
bad <- function(expr) inherits(try(force(expr),silent=TRUE),"try-error")

# The original defaults and strict boundary convention are preserved.
p <- kd_policy()
stopifnot(check(.80,.95,.19,p)$all_pass,
          !check(.7999,.95,.19,p)$all_pass,
          !check(.80,.9499,.19,p)$all_pass,
          !check(.80,.95,.20,p)$all_pass)
strict <- kd_policy(slope_requirement="confident")
stopifnot(!check(.975,.99,.10,strict)$slope_pass,
          check(.9751,.99,.10,strict)$slope_pass)
# Relax only acceptance: classes and numeric diagnostics stay identical.
relaxed <- kd_policy(midpoint_requirement="moderate",plateau_requirement="moderate")
d0 <- check(.88,.75,.35,p)
d1 <- check(.88,.75,.35,relaxed)
stopifnot(!d0$all_pass,d1$all_pass,
          identical(d0$sigmoidicity_class,d1$sigmoidicity_class),
          identical(d0$identifiability_class,d1$identifiability_class),
          identical(d0$plateau_class,d1$plateau_class),
          d1$identifiability_class=="Moderately identified",
          d1$plateau_class=="Moderately estimated")
# Editing class boundaries changes classes and linked acceptance rules.
edit <- kd_policy(slope_leaning=.70,slope_confident=.90,
                  midpoint_well=.70,cv_well=.40)
edited <- check(.88,.75,.35,edit)
stopifnot(edited$all_pass,edited$identifiability_class=="Well identified",
          edited$plateau_class=="Well estimated",
          check(.91,.75,.35,edit)$sigmoidicity_class=="Confidently sigmoidal",
          check(.90,.75,.35,edit)$sigmoidicity_class=="Leaning sigmoidal")
# Custom cutoffs independent of category boundaries; exclusions are explicit.
custom <- kd_policy(slope_requirement="custom",slope_custom=.85,
                  midpoint_requirement="custom",midpoint_custom=.70,
                  plateau_requirement="custom",cv_custom=.40)
stopifnot(check(.85,.70,.3999,custom)$all_pass,
          !check(.85,.70,.40,custom)$all_pass,
          check(.84,.70,.39,custom)$sigmoidicity_class=="Leaning sigmoidal")
excluded <- kd_policy(slope_requirement="ignore",midpoint_requirement="moderate",
                      plateau_requirement="ignore")
dx <- check(.01,.6,Inf,excluded)
stopifnot(is.na(dx$slope_pass),is.na(dx$plateau_pass),dx$all_pass,
          dx$sigmoidicity_class=="Confidently non-sigmoidal",dx$plateau_class=="Poorly estimated")
stopifnot(!check(.1,.4,Inf,excluded)$all_pass)
stopifnot(bad(kd_policy(slope_low=.3)),
          bad(kd_policy(slope_confident=1)),
          bad(kd_policy(midpoint_moderate=.95)),
          bad(kd_policy(cv_well=.6)),
          bad(kd_policy(slope_requirement="unknown")),
          bad(kd_policy(slope_custom=-.1)),
          bad(kd_policy(cv_custom=Inf)),
          bad(kd_policy(slope_requirement="ignore",midpoint_requirement="ignore",plateau_requirement="ignore")))
# Legacy numerical API produces a custom rule.
stopifnot(kd_settings(slope_min=.90)$policy$slope_requirement=="custom",
          kd_settings(slope_min=.90)$policy$slope_custom==.90)
# Profile round-trip.
tmp <- tempfile(fileext=".csv")
write.csv(as.data.frame(relaxed),tmp,row.names=FALSE)
stopifnot(isTRUE(all.equal(kdReliability:::read_policy_csv(tmp),relaxed)))
unlink(tmp)
# Construct deterministic fixtures, with no sampling. Reclassification cannot
# alter posterior estimates, draws, convergence, input data or fit failure.
data <- subset(example_data(),compound=="Synthetic_A")
estimate <- matrix(c(1,.8,1.2),nrow=1,dimnames=list("EC50",c("median","lower","upper")))
draws <- cbind(h=rep(2,100),EC50=rep(1,100),Emax_pop=rep(100,100))
fake <- structure(list(data=data,settings=kd_settings(),attempts=list(A=list(
  samples=draws,convergence=list(passed=TRUE,max_rhat=1.01,min_ess=900))),
  model="A",converged=TRUE,status="Interpret with caution",diagnostics=d0,
  estimate=estimate,notes=character()),class="kd_fit")
revised <- reclassify_kd(fake,relaxed)
stopifnot(revised$diagnostics$all_pass,identical(fake$attempts,revised$attempts),
          identical(fake$data,revised$data),identical(fake$estimate,revised$estimate),
          identical(fake$converged,revised$converged),!fake$diagnostics$all_pass)
failed <- fake
failed$converged <- FALSE
failed$status <- "Unassessable: convergence criteria not met"
failed$diagnostics <- NULL
failed$estimate <- NULL
failed$attempts$A$convergence$passed <- FALSE
batch <- list(fits=list(A=fake,B=failed),settings=kd_settings(),summary=rbind(
  kdReliability:::summary_row(fake,"A"),kdReliability:::summary_row(failed,"B")))
batch$summary$concentration_unit <- "uM"
bnew <- reclassify_kd(batch,relaxed)
stopifnot(bnew$summary$all_pass[1],is.na(bnew$summary$all_pass[2]),
          bnew$summary$plateau_class[2]=="Unassessable",
          all(bnew$summary$policy_plateau_requirement=="moderate"),
          all(bnew$summary$concentration_unit=="uM"),
          identical(bnew$fits$B$status,failed$status),
          identical(bnew$fits$A$attempts,fake$attempts))
stopifnot(grepl("Excluded",kdReliability:::interpret_fit(reclassify_kd(fake,excluded)),fixed=TRUE))
stopifnot(grepl("Classification settings",as.character(kdReliability:::kd_ui()),fixed=TRUE))
stopifnot(grepl("Confidently sigmoidal",as.character(kdReliability:::policy_preview(strict)),fixed=TRUE))
