library(kdReliability)
# Requires shiny::testServer (Shiny >= 1.5); old Shiny installations skip.
if ("testServer" %in% getNamespaceExports("shiny")) {
  calls <- 0L
  mock_fit <- function(d,s,model,progress=NULL) {
    calls <<- calls+1L
    dg <- kdReliability:::assess_diagnostics(.90,.80,.30,s$policy)
    f <- structure(list(data=d,settings=s,attempts=list(),model=NULL,converged=TRUE,
                        status=kdReliability:::assessment_status(dg),diagnostics=dg,
                        estimate=NULL,notes=character()),class="kd_fit")
    list(fits=list(A=f),settings=s,summary=kdReliability:::summary_row(f,"A"))
  }
  shiny::testServer(kdReliability:::kd_server(mock_fit,list(ok=TRUE,message="Test")), {
    do.call(session$setInputs,kd_policy())
    session$setInputs(demo=TRUE,dose="dose",response="response",replicate="replicate",
                      id="compound",chains=4,adapt=1000,burn=3000,iter=10000,
                      thin=2,seed=2026,model="auto",unit="uM",rhat_max=1.1,ess_min=400)
    session$setInputs(run=1)
    stopifnot(!res()$summary$all_pass,calls==1L)
    first <- fitted()
    session$setInputs(midpoint_requirement="moderate",plateau_requirement="moderate")
    stopifnot(res()$summary$all_pass,calls==1L,identical(fitted(),first))
    session$setInputs(slope_requirement="confident")
    stopifnot(!res()$summary$all_pass,calls==1L)
    session$setInputs(slope_requirement="leaning",slope_leaning=.91)
    stopifnot(res()$summary$sigmoidicity_class=="Uncertain",calls==1L)
    session$setInputs(slope_leaning=.99)
    stopifnot(inherits(try(res(),silent=TRUE),"try-error"),calls==1L)
    session$setInputs(slope_leaning=.80)
    stopifnot(res()$summary$all_pass,calls==1L)
  })
}
