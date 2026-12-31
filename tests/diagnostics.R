library(kdReliability)
s <- kd_settings()
draws <- cbind(h=rep(2,100),EC50=rep(1,100),Emax_pop=rep(c(99,101),50))
d <- kd_diagnostics(draws,c(0,.1,1,10),s)
stopifnot(d$all_pass, d$p_h_gt_1==1, d$p_ec50_in_range==1)
draws[,"EC50"] <- 20
stopifnot(!kd_diagnostics(draws,c(0,.1,1,10),s)$midpoint_pass)
draws[,"EC50"] <- 1; draws[,"h"] <- 1
stopifnot(!kd_diagnostics(draws,c(0,.1,1,10),s)$slope_pass)
draws[,"h"] <- 2; draws[,"Emax_pop"] <- rep(c(-1,1),50)
stopifnot(is.infinite(kd_diagnostics(draws,c(0,.1,1,10),s)$cv_emax))
# Negative amplitudes must have positive CV.
draws[,"Emax_pop"] <- rep(c(-99,-101),50)
stopifnot(kd_diagnostics(draws,c(0,.1,1,10),s)$all_pass)
stopifnot(nrow(example_data())>0, inherits(try(kd_settings(chains=1),silent=TRUE),"try-error"))
invalid <- data.frame(dose=c(-1,1,2,3),response=1:4,replicate="R1")
stopifnot(inherits(try(fit_kd(invalid),silent=TRUE),"try-error"))
# Batch errors are isolated and not classified.
b <- fit_kd_batch(invalid)
stopifnot(!b$summary$converged, is.na(b$summary$all_pass))

# Exact boundaries and all descriptive categories (no JAGS needed).
cl <- kdReliability:::classify_diagnostics
ps <- c(0, .0249, .025, .1999, .20, .7999, .80, .975, .9751, 1)
expected <- c(rep("Confidently non-sigmoidal",2),rep("Leaning non-sigmoidal",2),rep("Uncertain",2),rep("Leaning sigmoidal",2),rep("Confidently sigmoidal",2))
stopifnot(identical(vapply(ps,function(z) cl(z,.95,.1)$sigmoidicity_class,character(1)),expected))
stopifnot(identical(vapply(c(0,.4999,.5,.9499,.95,1),function(z) cl(.9,z,.1)$identifiability_class,character(1)),rep(c("Largely extrapolated","Moderately identified","Well identified"),each=2)))
stopifnot(identical(vapply(c(0,.1999,.2,.4999,.5,Inf),function(z) cl(.9,.99,z)$plateau_class,character(1)),rep(c("Well estimated","Moderately estimated","Poorly estimated"),each=2)))
stopifnot(b$summary$sigmoidicity_class=="Unassessable", b$summary$identifiability_class=="Unassessable",b$summary$plateau_class=="Unassessable")
d <- kd_diagnostics(draws,c(0,.1,1,10),s)
stopifnot(d$sigmoidicity_class=="Confidently sigmoidal",d$identifiability_class=="Well identified",d$plateau_class=="Well estimated")
# UI rendering uses the same classifications as CSV/API, including failed fits.
html <- as.character(kdReliability:::classification_table(b$summary))
stopifnot(grepl("Unassessable",html,fixed=TRUE),grepl("Not available",html,fixed=TRUE))
stopifnot(grepl("No scientific classification",kdReliability:::interpret_fit(b$fits[[1]]),fixed=TRUE))
