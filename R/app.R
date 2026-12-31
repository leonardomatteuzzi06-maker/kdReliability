# Descriptive classes are shown with both text and colour for accessibility.
classification_badge <- function(label) {
  green <- c("Confidently sigmoidal", "Leaning sigmoidal", "Well identified", "Well estimated", "All favourable thresholds met", "Selected requirements met", "Accepted")
  amber <- c("Uncertain", "Moderately identified", "Moderately estimated", "Interpret with caution")
  red <- c("Leaning non-sigmoidal", "Confidently non-sigmoidal", "Largely extrapolated", "Poorly estimated", "Not accepted")
  tone <- if (label %in% green) "good" else if (label %in% amber) "caution" else if (label %in% red) "poor" else "unknown"
  shiny::tags$span(class=paste("kd-badge",tone), label)
}

format_diagnostic <- function(x) {
  if (is.na(x)) return("Not available")
  if (is.infinite(x)) return("Inf")
  formatC(x, digits=7, format="g")
}

classification_cell <- function(value, label, passed=NA, rule="") {
  status <- if (label=="Unassessable") "Unassessable" else if (is.na(passed)) "Excluded" else if (passed) "Accepted" else "Not accepted"
  shiny::tags$td(classification_badge(label),
    shiny::tags$div(class="kd-value",format_diagnostic(value)),
    shiny::tags$div(class="kd-value",classification_badge(status)),
    shiny::tags$div(class="kd-value",rule))
}

classification_table <- function(x) {
  head <- c("Compound", "Model", "EC50 (median)", "95% credible interval", "Sigmoidicity / P(h > 1)", "EC50 identifiability / probability", "Plateau precision / CV", "Overall assessment")
  number <- function(v) if (is.na(v)) "Not available" else formatC(v, format="g", digits=6)
  rows <- lapply(seq_len(nrow(x)), function(i) {
    r <- x[i,,drop=FALSE]
    shiny::tags$tr(
      shiny::tags$td(r$compound), shiny::tags$td(if(is.na(r$model)) "None" else r$model),
      shiny::tags$td(number(r$ec50)),
      shiny::tags$td(if(is.na(r$ec50_lower)) "Not available" else paste(number(r$ec50_lower),number(r$ec50_upper),sep=" to ")),
      classification_cell(r$p_h_gt_1,r$sigmoidicity_class,r$slope_pass,r$slope_rule),
      classification_cell(r$p_ec50_in_range,r$identifiability_class,r$midpoint_pass,r$midpoint_rule),
      classification_cell(r$cv_emax,r$plateau_class,r$plateau_pass,r$plateau_rule),
      shiny::tags$td(classification_badge(r$status)))
  })
  shiny::tags$table(class="table table-striped table-bordered kd-results",
    shiny::tags$thead(shiny::tags$tr(lapply(head, function(h) shiny::tags$th(scope="col",h)))),
    shiny::tags$tbody(rows))
}

jags_dependency <- function() {
  tryCatch({
    loadNamespace("rjags")
    list(ok=TRUE, message=paste("JAGS",as.character(rjags::jags.version()),"is available."))
  }, error=function(e) list(ok=FALSE, message=paste0(
    "JAGS/rjags is unavailable. Install the JAGS major version required by your installed rjags package, restart R, and verify with library(rjags). Details: ",conditionMessage(e))))
}

interpret_fit <- function(f) {
  d <- f$diagnostics
  if (is.null(d)) return(paste(c(f$status,"No scientific classification is assigned. Review the Convergence tab and input data.",f$notes),collapse="\n\n"))
  msg <- c(f$status,
    paste0("Sigmoidicity (Hill slope): ",d$sigmoidicity_class,"; P(h > 1) = ",format_diagnostic(d$p_h_gt_1),". This is evidence about the Hill coefficient, not a universal test of log-dose sigmoidicity."),
    paste0("EC50 identifiability: ",d$identifiability_class,"; posterior probability of a midpoint inside the tested positive concentration range = ",format_diagnostic(d$p_ec50_in_range),"."),
    paste0("Plateau precision: ",d$plateau_class,"; posterior CV of response amplitude = ",format_diagnostic(d$cv_emax),"."))
  if (identical(d$slope_pass,FALSE)) msg <- c(msg,"Consider inspecting titration shape, measurement noise and whether the Hill model describes the data. A Hill coefficient of one can also be consistent with binding.")
  if (identical(d$midpoint_pass,FALSE)) msg <- c(msg,"Consider extending or repositioning the concentration range to bracket the midpoint, subject to assay feasibility.")
  if (identical(d$plateau_pass,FALSE)) msg <- c(msg,"Inspect whether the baseline and saturation plateau are sampled. Additional measurements or reduced noise may help constrain the amplitude.")
  flag <- function(pass) if (is.na(pass)) "Excluded" else if (pass) "Accepted" else "Not accepted"
  msg <- c(msg,paste0("Selected requirements: Hill slope ",d$slope_rule," (",flag(d$slope_pass),"); midpoint ",d$midpoint_rule," (",flag(d$midpoint_pass),"); plateau ",d$plateau_rule," (",flag(d$plateau_pass),")."))
  if (isTRUE(d$all_pass)) msg <- c(msg,"All selected requirements are satisfied. This conclusion is conditional on the chosen policy; it does not establish binding specificity or mechanistic validity.")
  else msg <- c(msg,"These suggestions are diagnostic-based, not a guarantee that additional replicates will resolve the uncertainty. No specific replicate count is prescribed.")
  if (d$sigmoidicity_class %in% c("Uncertain","Leaning non-sigmoidal","Confidently non-sigmoidal") ||
      d$identifiability_class=="Largely extrapolated" || d$plateau_class=="Poorly estimated")
    msg <- c(msg,"The descriptive classifications still indicate limitations even if a relaxed policy accepts the fit.")
  paste(c(msg,f$notes),collapse="\n\n")
}

policy_controls <- function() {
  p <- kd_policy()
  num <- function(id,label) shiny::numericInput(id,label,p[[id]],min=0,step=0.001)
  select <- function(id,label,choices) shiny::selectInput(id,label,choices,selected=p[[id]])
  shiny::tagList(
    shiny::h3("Classification settings"),
    shiny::p("Choose the evidence you require. Category labels and acceptance decisions are separate. Changes take effect immediately on any completed fit; posterior estimates and convergence do not change."),
    shiny::div(class="notice",shiny::strong("Presets"),shiny::p("The original v0.2.0 policy accepts a leaning sigmoidal classification. The strict preset requires confidently sigmoidal instead."),
      shiny::actionButton("reset_policy","Reset to v0.2.0 defaults")," ",
      shiny::actionButton("strict_policy","Reset to strict sigmoidicity preset")),
    shiny::h4("1. Minimum acceptable classifications"),
    shiny::fluidRow(
      shiny::column(4,select("slope_requirement","Sigmoidicity",
        c("Confidently sigmoidal"="confident","Leaning sigmoidal or better (moderate)"="leaning","Uncertain or better"="uncertain","Leaning non-sigmoidal or better"="leaning_non","Any assessable class"="any","Custom probability cutoff"="custom","Exclude from overall assessment"="ignore")),
        shiny::conditionalPanel("input.slope_requirement == 'custom'",num("slope_custom","Minimum P(h > 1), inclusive"))),
      shiny::column(4,select("midpoint_requirement","EC50 identifiability",
        c("Well identified"="well","Moderately identified or better"="moderate","Any assessable class"="any","Custom probability cutoff"="custom","Exclude from overall assessment"="ignore")),
        shiny::conditionalPanel("input.midpoint_requirement == 'custom'",num("midpoint_custom","Minimum midpoint probability, inclusive"))),
      shiny::column(4,select("plateau_requirement","Plateau precision",
        c("Well estimated"="well","Moderately estimated or better"="moderate","Any assessable class"="any","Custom CV cutoff"="custom","Exclude from overall assessment"="ignore")),
        shiny::conditionalPanel("input.plateau_requirement == 'custom'",num("cv_custom","Maximum CV, exclusive")))),
    shiny::h4("2. Editable classification boundaries"),
    shiny::p("All probabilities must lie strictly between 0 and 1 in increasing order. CV boundaries must be positive and increasing. Editing a boundary changes both the corresponding class and any requirement based on that class."),
    shiny::fluidRow(
      shiny::column(4,shiny::strong("Hill slope probability"),
        num("slope_low","Leaning non-sigmoidal starts at"),
        num("slope_uncertain","Uncertain starts at"),
        num("slope_leaning","Leaning sigmoidal starts at"),
        num("slope_confident","Confidently sigmoidal above")),
      shiny::column(4,shiny::strong("Midpoint probability"),
        num("midpoint_moderate","Moderately identified starts at"),
        num("midpoint_well","Well identified starts at")),
      shiny::column(4,shiny::strong("Response amplitude CV"),
        num("cv_well","Well estimated below"),
        num("cv_moderate","Moderately estimated below"))),
    shiny::h4("3. Active requirements and classification ranges"),
    shiny::uiOutput("policy_preview"),
    shiny::h4("4. Save and reuse your settings"),
    shiny::downloadButton("policy_csv","Export classification profile"),
    shiny::fileInput("policy_file","Import classification profile (CSV)",accept=".csv"),
    shiny::helpText("Use a profile exported by this package. The summary CSV and full RDS also record all active settings. Classification policies do not change the statistical model or establish the validity of an estimate."))
}

policy_preview <- function(p) {
  fmt <- function(v) format(v,digits=15,trim=TRUE)
  interval <- function(lower,upper,last=")") paste0("[",fmt(lower),", ",fmt(upper),last)
  r <- policy_rules(p)
  rows <- list(
    c("Hill slope",paste0("p > ",fmt(p$slope_confident)),"Confidently sigmoidal"),
    c("Hill slope",interval(p$slope_leaning,p$slope_confident,"]"),"Leaning sigmoidal"),
    c("Hill slope",interval(p$slope_uncertain,p$slope_leaning),"Uncertain"),
    c("Hill slope",interval(p$slope_low,p$slope_uncertain),"Leaning non-sigmoidal"),
    c("Hill slope",paste0("p < ",fmt(p$slope_low)),"Confidently non-sigmoidal"),
    c("Midpoint",paste0("p >= ",fmt(p$midpoint_well)),"Well identified"),
    c("Midpoint",interval(p$midpoint_moderate,p$midpoint_well),"Moderately identified"),
    c("Midpoint",paste0("p < ",fmt(p$midpoint_moderate)),"Largely extrapolated"),
    c("Plateau",paste0("CV < ",fmt(p$cv_well)),"Well estimated"),
    c("Plateau",interval(p$cv_well,p$cv_moderate),"Moderately estimated"),
    c("Plateau",paste0("CV >= ",fmt(p$cv_moderate)),"Poorly estimated"))
  shiny::tagList(
    shiny::div(class="notice",
      shiny::p(shiny::strong("Hill slope: "),rule_text(r$slope)),
      shiny::p(shiny::strong("Midpoint: "),rule_text(r$midpoint)),
      shiny::p(shiny::strong("Plateau CV: "),rule_text(r$plateau))),
    shiny::tags$table(class="table table-bordered",
      shiny::tags$thead(shiny::tags$tr(shiny::tags$th("Diagnostic"),shiny::tags$th("Range"),shiny::tags$th("Classification"))),
      shiny::tags$tbody(lapply(rows,function(z) shiny::tags$tr(
        shiny::tags$td(z[1]),shiny::tags$td(z[2]),shiny::tags$td(classification_badge(z[3])))))))
}

kd_ui <- function() {
  shiny::fluidPage(
    shiny::tags$head(shiny::tags$style(shiny::HTML("body{background:#f4f7fa;color:#17324b;} .well{background:white;border:1px solid #dce5ed;} h2,h3{font-weight:650;} .banner{background:#153e55;color:white;padding:22px 28px;margin:0 0 22px;border-radius:8px;} .notice{background:#edf6f6;padding:12px;border-left:4px solid #287d8e;margin:12px 0;} .shiny-output-error{color:#a03232;} .table{background:white;} .btn-primary{background:#156b7d;border-color:#156b7d;} .kd-badge{display:inline-block;padding:5px 8px;border-radius:5px;font-weight:600;line-height:1.3;} .kd-badge.good{color:#14532d;background:#dcfce7;} .kd-badge.caution{color:#854d0e;background:#fef3c7;} .kd-badge.poor{color:#991b1b;background:#fee2e2;} .kd-badge.unknown{color:#374151;background:#e5e7eb;} .kd-value{font-size:13px;color:#374151;margin-top:5px;} .kd-results td{min-width:100px;vertical-align:top;} .kd-results th{font-size:13px;}"))),
    shiny::div(class="banner",shiny::h2("Kd Reliability | Bayesian Hill analysis v0.3.0"),
               shiny::p("Estimate the apparent binding midpoint and assess posterior reliability for experimental titrations.")),
    shiny::sidebarLayout(
      shiny::sidebarPanel(width=4,
        shiny::fileInput("file","1. Upload data (CSV or XLSX)",accept=c(".csv",".xlsx")),
        shiny::uiOutput("sheet_ui"),
        shiny::checkboxInput("demo","Use synthetic example instead",TRUE),
        shiny::downloadButton("template","Download example CSV"),
        shiny::hr(), shiny::h4("2. Map columns"),shiny::uiOutput("map"),
        shiny::textInput("unit","Concentration units (display only)","uM"),
        shiny::helpText("Use original, non-negative concentrations, not log concentrations. Replicate IDs must identify the same titration series across doses. A compound column is optional."),
        shiny::hr(), shiny::h4("3. Fit model"),
        shiny::selectInput("model","Model",c("Automatic: A then B"="auto","A: random baseline + amplitude"="A","B: random baseline only"="B")),
        shiny::tags$details(shiny::tags$summary("Advanced MCMC settings"),
          shiny::numericInput("chains","Chains",4,min=2,max=16,step=1),
          shiny::numericInput("adapt","Adaptation iterations",1000,min=1,step=100),
          shiny::numericInput("burn","Burn-in iterations",3000,min=1,step=100),
          shiny::numericInput("iter","Sampling iterations per chain",10000,min=20,step=1000),
          shiny::numericInput("thin","Thinning",2,min=1,step=1),
          shiny::numericInput("seed","Random seed",2026,min=1,step=1),
          shiny::numericInput("rhat_max","Maximum R-hat (strict <)",1.1,min=1,step=0.01),
          shiny::numericInput("ess_min","Minimum effective sample size (strict >)",400,min=1,step=50),
          shiny::helpText("Convergence settings affect fitting and model fallback. Rerun analysis after changing them.")),
        shiny::uiOutput("jags_status"),
        shiny::uiOutput("run_control"),
        shiny::helpText("Sampling may take time. Data, model and MCMC changes require a new run; classification settings update completed results immediately.")),
      shiny::mainPanel(width=8,
        shiny::div(class="notice", "Development version. Use for research only. Non-converged fits are unassessable, not evidence of unreliable binding. EC50 is an apparent Kd only when justified by the assay."),
        shiny::tabsetPanel(id="main_tabs",
          shiny::tabPanel("Input",shiny::h3("Data preview"),shiny::verbatimTextOutput("input_info"),shiny::tableOutput("preview")),
          shiny::tabPanel("Results",shiny::h3("Reliability summary"),shiny::verbatimTextOutput("status"),
            shiny::p("Each compound receives three descriptive classifications, with the corresponding posterior diagnostic shown below each label (rounded for display only). Acceptance is evaluated against the active classification settings. Class colours describe the category; acceptance flags are separate."),
            shiny::actionButton("edit_policy","Edit classification settings"),
            shiny::p(classification_badge("Well identified"), " ",classification_badge("Moderately identified")," ",classification_badge("Largely extrapolated")," ",classification_badge("Unassessable")),
            shiny::div(style="overflow-x:auto",shiny::uiOutput("results")),
            shiny::downloadButton("csv","Export summary CSV")," ",shiny::downloadButton("rds","Export full R results")),
          shiny::tabPanel("Classification settings",policy_controls()),
          shiny::tabPanel("Individual fit",shiny::uiOutput("compound_ui"),shiny::checkboxInput("log","Logarithmic dose axis",TRUE),
            shiny::plotOutput("curve",height="430px"),shiny::h4("Posterior estimates (95% credible intervals)"),shiny::tableOutput("parameters"),shiny::h4("Diagnostic classifications"),shiny::uiOutput("individual_diagnostics"),shiny::h4("Interpretation and experimental considerations"),shiny::verbatimTextOutput("interpretation"),
            shiny::downloadButton("draws","Export converged posterior draws")),
          shiny::tabPanel("Convergence",shiny::h3("Model attempts"),shiny::verbatimTextOutput("convergence_rule"),shiny::tableOutput("attempts"),shiny::uiOutput("trace_ui"),shiny::plotOutput("trace",height="350px"),shiny::tableOutput("convergence")),
          shiny::tabPanel("Guide",shiny::h3("How to interpret results"),
            shiny::p("Each compound is fitted independently. Model A allows replicate-specific baseline and amplitude; Model B retains replicate-specific baseline only. Both share EC50 and h across replicates."),
            shiny::p("P(h > 1) measures evidence for a Hill coefficient above one; h = 1 also gives a sigmoidal curve on a log-dose axis. The probability is not a universal test of sigmoidicity."),
            shiny::p("Midpoint identifiability measures posterior mass strictly within the lowest and highest positive concentrations. Plateau precision is the posterior SD of Emax divided by its absolute posterior mean."),
            shiny::p("Open Classification settings to choose the minimum classes, edit category boundaries, enter custom numerical requirements, or exclude a diagnostic from the overall assessment. All three numerical diagnostics and descriptive classes remain visible when a diagnostic is excluded."),
            shiny::p("Convergence is evaluated separately using the settings at the time of fitting (defaults: max R-hat < 1.1 and min ESS > 400). Failed fits are unassessable. Default descriptive thresholds are provisional pending verification against the manuscript."),
            shiny::p("Meeting all thresholds supports reliability under this model, not binding specificity or mechanistic validity. Missing a threshold warrants inspecting titration range, signal-to-noise ratio, and replicates. The app does not prescribe a replicate count."),
            shiny::p("The curve band describes uncertainty in the population mean, not a prediction interval for a future observation. Zero controls are drawn separately on a logarithmic axis."))
        ))))
}

kd_server <- function(fit_batch=fit_kd_batch, dependency=NULL) {
  force(fit_batch)
  force(dependency)
  function(input, output, session) {
    if (is.null(dependency)) dependency <- jags_dependency()
    output$jags_status <- shiny::renderUI({
      if(dependency$ok) shiny::div(class="notice",dependency$message)
      else shiny::div(class="alert alert-danger",dependency$message," ",shiny::tags$a(href="https://sourceforge.net/projects/mcmc-jags/files/",target="_blank",rel="noopener noreferrer","JAGS downloads"))
    })
    output$run_control <- shiny::renderUI({
      if(dependency$ok) shiny::actionButton("run","Run Bayesian analysis",class="btn-primary")
      else shiny::tags$button(type="button",class="btn btn-default",disabled="disabled","Install compatible JAGS first")
    })
    shiny::observeEvent(input$file, shiny::updateCheckboxInput(session,"demo",value=FALSE), ignoreNULL=TRUE)
    output$sheet_ui <- shiny::renderUI({
      shiny::req(input$file,!input$demo)
      if(tolower(tools::file_ext(input$file$name))=="xlsx") shiny::selectInput("sheet","Worksheet",readxl::excel_sheets(input$file$datapath))
    })
    raw <- shiny::reactive({
      if(isTRUE(input$demo)) return(example_data())
      shiny::req(input$file)
      ext <- tolower(tools::file_ext(input$file$name))
      if(ext=="csv") utils::read.csv(input$file$datapath,check.names=FALSE,stringsAsFactors=FALSE)
      else if(ext=="xlsx") {shiny::req(input$sheet); as.data.frame(readxl::read_excel(input$file$datapath,sheet=input$sheet))}
      else stop("Use a CSV or XLSX file.")
    })
    output$map <- shiny::renderUI({
      n <- names(raw()); shiny::validate(shiny::need(length(n)>=3 && !anyDuplicated(n),"Use at least three uniquely named columns."))
      guess <- function(x, fallback) if(x %in% n) x else n[fallback]
      shiny::tagList(shiny::selectInput("dose","Dose",n,selected=guess("dose",1)),
        shiny::selectInput("response","Response",n,selected=guess("response",2)),
        shiny::selectInput("replicate","Replicate",n,selected=guess("replicate",3)),
        shiny::selectInput("id","Compound",c("(single compound)"="",n),selected=if("compound" %in% n) "compound" else ""))
    })
    mapped <- shiny::reactive({
      d <- raw(); shiny::req(input$dose,input$response,input$replicate,!is.null(input$id))
      chosen <- c(input$dose,input$response,input$replicate,if(nzchar(input$id)) input$id)
      shiny::validate(shiny::need(all(chosen %in% names(d)) && !anyDuplicated(chosen),"Map each field to a different column."))
      data.frame(dose=d[[input$dose]],response=d[[input$response]],replicate=d[[input$replicate]],
                 compound=if(nzchar(input$id)) d[[input$id]] else rep("Sample 1",nrow(d)),stringsAsFactors=FALSE)
    })
    output$preview <- shiny::renderTable(utils::head(mapped(),15))
    output$input_info <- shiny::renderText({d<-mapped();paste(nrow(d),"observations |",length(unique(d$compound)),"compound(s)")})
    output$template <- shiny::downloadHandler(filename=function() "kd_example.csv",content=function(file) utils::write.csv(example_data(),file,row.names=FALSE))
    active_policy <- shiny::reactive({
      keys <- names(kd_policy())
      values <- stats::setNames(lapply(keys,function(k) input[[k]]),keys)
      # All controls are static (custom controls are hidden, not removed).
      shiny::req(all(vapply(values,function(v) !is.null(v),logical(1))))
      p <- tryCatch(do.call(kd_policy,values),error=function(e)e)
      shiny::validate(shiny::need(!inherits(p,"error"),if(inherits(p,"error")) conditionMessage(p) else "Invalid settings"))
      p
    })
    apply_inputs <- function(p) {
      for (nm in names(p)) {
        if (is.numeric(p[[nm]])) shiny::updateNumericInput(session,nm,value=p[[nm]])
        else shiny::updateSelectInput(session,nm,selected=p[[nm]])
      }
    }
    shiny::observeEvent(input$edit_policy,shiny::updateTabsetPanel(session,"main_tabs",selected="Classification settings"))
    shiny::observeEvent(input$reset_policy,apply_inputs(kd_policy()))
    shiny::observeEvent(input$strict_policy,apply_inputs(kd_policy(slope_requirement="confident")))
    shiny::observeEvent(input$policy_file,{
      p <- tryCatch(read_policy_csv(input$policy_file$datapath),error=function(e)e)
      if(inherits(p,"error")) shiny::showNotification(conditionMessage(p),type="error")
      else {apply_inputs(p); shiny::showNotification("Classification profile loaded.",type="message")}
    },ignoreNULL=TRUE)
    output$policy_preview <- shiny::renderUI(policy_preview(active_policy()))
    output$policy_csv <- shiny::downloadHandler(filename=function() "kd_classification_profile.csv",
      content=function(file) utils::write.csv(as.data.frame(active_policy()),file,row.names=FALSE))
    fitted <- shiny::eventReactive(input$run,{
      shiny::validate(shiny::need(dependency$ok,dependency$message))
      d <- mapped()
      s <- kd_settings(chains=input$chains,adapt=input$adapt,burn=input$burn,iterations=input$iter,thin=input$thin,seed=input$seed,
                       rhat_max=input$rhat_max,ess_min=input$ess_min,policy=active_policy())
      unit <- input$unit
      out <- shiny::withProgress(message="Fitting Bayesian Hill models",value=0,{
        fit_batch(d,s,input$model,progress=function(i,n,id) shiny::setProgress(value=(i-1)/n,detail=paste(i,"of",n,":",id)))
      })
      out$unit <- unit; out$summary$concentration_unit <- unit; out$timestamp <- Sys.time(); out
    },ignoreNULL=TRUE)
    res <- shiny::reactive(reclassify_kd(fitted(),active_policy()))
    output$status <- shiny::renderText({x<-res();paste0(nrow(x$summary)," compound(s); ",sum(x$summary$converged)," converged; ",sum(x$summary$all_pass %in% TRUE)," met selected requirements; ",sum(is.na(x$summary$all_pass))," unassessable. Units: ",x$unit,".\nFit completed: ",x$timestamp,". Classification reflects the current valid settings.")})
    output$results <- shiny::renderUI(classification_table(res()$summary))
    output$csv <- shiny::downloadHandler(filename=function() "kd_reliability_results.csv",content=function(file) utils::write.csv(res()$summary,file,row.names=FALSE))
    output$rds <- shiny::downloadHandler(filename=function() "kd_full_analysis.rds",content=function(file) saveRDS(res(),file))
    output$compound_ui <- shiny::renderUI({shiny::selectInput("compound","Compound",names(fitted()$fits))})
    selected_fit <- function(x,id) {
      if(is.null(id)||!id %in% names(x$fits)) id<-names(x$fits)[1]
      x$fits[[id]]
    }
    selected <- shiny::reactive(selected_fit(res(),input$compound))
    selected_raw <- shiny::reactive(selected_fit(fitted(),input$compound))
    output$curve <- shiny::renderPlot(plot_kd(selected_raw(),input$log,fitted()$unit))
    output$parameters <- shiny::renderTable({f<-selected_raw();shiny::validate(shiny::need(!is.null(f$estimate),"No assessable posterior estimates."));data.frame(parameter=rownames(f$estimate),as.data.frame(apply(f$estimate,2,function(x) formatC(x,format="e",digits=5))),row.names=NULL)},digits=6)
    output$individual_diagnostics <- shiny::renderUI({
      f <- selected(); d <- f$diagnostics
      if(is.null(d)) return(shiny::p(classification_badge("Unassessable"),f$status))
      shiny::tags$table(class="table table-bordered",
        shiny::tags$thead(shiny::tags$tr(shiny::tags$th("Diagnostic"),shiny::tags$th("Classification and value"))),
        shiny::tags$tbody(
          shiny::tags$tr(shiny::tags$th("Sigmoidicity: P(h > 1)"),classification_cell(d$p_h_gt_1,d$sigmoidicity_class,d$slope_pass,d$slope_rule)),
          shiny::tags$tr(shiny::tags$th("EC50 identifiability"),classification_cell(d$p_ec50_in_range,d$identifiability_class,d$midpoint_pass,d$midpoint_rule)),
          shiny::tags$tr(shiny::tags$th("Plateau precision: CV"),classification_cell(d$cv_emax,d$plateau_class,d$plateau_pass,d$plateau_rule))))
    })
    output$interpretation <- shiny::renderText(interpret_fit(selected()))
    output$convergence_rule <- shiny::renderText({s <- fitted()$settings; paste("Criteria at fitting: max R-hat <",s$rhat_max,"and min ESS >",s$ess_min,". Changing these requires a new run.")})
    output$attempts <- shiny::renderTable({f<-selected_raw();shiny::validate(shiny::need(length(f$attempts)>0,f$status));do.call(rbind,lapply(names(f$attempts),function(m){a<-f$attempts[[m]];data.frame(model=m,passed=if(is.null(a$convergence)) FALSE else a$convergence$passed,max_rhat=if(is.null(a$convergence)) NA else a$convergence$max_rhat,min_ess=if(is.null(a$convergence)) NA else a$convergence$min_ess,message=if(is.null(a$error)) "" else a$error)}))})
    output$convergence <- shiny::renderTable({f<-selected_raw();shiny::req(f$model);f$attempts[[f$model]]$convergence$table},digits=4)
    output$trace_ui <- shiny::renderUI({f<-selected_raw();shiny::req(f$model);shiny::selectInput("parameter","Trace parameter",colnames(as.matrix(f$attempts[[f$model]]$samples)),selected="logEC50")})
    output$trace <- shiny::renderPlot({f<-selected_raw();shiny::req(f$model,input$parameter);s<-f$attempts[[f$model]]$samples;shiny::req(input$parameter %in% colnames(as.matrix(s)));coda::traceplot(s[,input$parameter,drop=FALSE])})
    output$draws <- shiny::downloadHandler(filename=function() "kd_posterior_draws.csv",content=function(file){f<-selected_raw();if(is.null(f$estimate)) stop("No assessable posterior draws.");s<-f$attempts[[f$model]]$samples;d<-do.call(rbind,lapply(seq_along(s),function(i) data.frame(chain=i,iteration=as.numeric(stats::time(s[[i]])),as.matrix(s[[i]]),check.names=FALSE)));utils::write.csv(d,file,row.names=FALSE)})
  }
}

run_app <- function(...) {
  shiny::runApp(shiny::shinyApp(kd_ui(),kd_server()),...)
}
