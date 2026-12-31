example_data <- function() {
  utils::read.csv(system.file("extdata","example.csv",package="kdReliability"), stringsAsFactors=FALSE)
}

plot_kd <- function(fit, log_dose=TRUE, unit="input units") {
  if(!inherits(fit,"kd_fit")) stop("Supply a fit returned by fit_kd().")
  d <- tryCatch(validate_data(fit$data),error=function(e) NULL)
  if(is.null(d)) { graphics::plot.new(); graphics::text(.5,.5,"Invalid input; no curve available."); return(invisible(NULL)) }
  # A zero control has no logarithm. Use a separate, labelled display position.
  positive <- d$dose[d$dose>0]; xmin <- min(positive); xmax <- max(positive)
  if(log_dose) {
    left <- log10(xmin)-max(.35,.12*(log10(xmax)-log10(xmin)))
    xp <- function(x) ifelse(x==0,left,log10(pmax(x,xmin/10)))
    grid <- exp(seq(log(xmin),log(xmax),length.out=160))
  } else {
    xp <- identity; grid <- seq(min(d$dose),xmax,length.out=160)
  }
  if(any(d$dose==0)) grid <- sort(unique(c(0,grid)))
  cols <- grDevices::hcl.colors(length(unique(d$replicate)),"Dark 3")
  reps <- unique(d$replicate); yy <- range(d$response)
  band <- NULL
  if(!is.null(fit$estimate)) {
    s <- as.matrix(fit$attempts[[fit$model]]$samples)
    if(nrow(s)>2000) s <- s[unique(round(seq(1,nrow(s),length.out=2000))),,drop=FALSE]
    band <- vapply(grid,function(x) {
      f <- if(x==0) 0 else stats::plogis(s[,"h"]*(log(x)-s[,"logEC50"]))
      stats::quantile(s[,"E0_pop"]+s[,"Emax_pop"]*f,c(.025,.5,.975),names=FALSE)
    },numeric(3))
    yy <- range(yy,band)
  }
  graphics::plot(xp(d$dose),d$response,type="n",xaxt=if(log_dose) "n" else "s",
                 xlab=paste0("Concentration (",unit,")",if(log_dose) " - log scale" else ""),ylab="Response",ylim=yy)
  if(log_dose) {
    ticks <- pretty(log10(c(xmin,xmax))); ticks <- ticks[ticks>=log10(xmin)&ticks<=log10(xmax)]
    if(!length(ticks)) ticks <- log10(c(xmin,xmax))
    graphics::axis(1,at=c(if(any(d$dose==0)) left,ticks),labels=c(if(any(d$dose==0)) "0",format(10^ticks,scientific=TRUE,digits=2)))
  }
  if(!is.null(band)) {
    # Zero is shown separately on a log axis; no fictitious interpolated segment.
    idx <- if(log_dose) which(grid>0) else seq_along(grid)
    gx <- xp(grid[idx]); b <- band[,idx,drop=FALSE]
    graphics::polygon(c(gx,rev(gx)),c(b[1,],rev(b[3,])),border=NA,col=grDevices::adjustcolor("#287D8E",.22))
    graphics::lines(gx,b[2,],col="#155E75",lwd=2)
    if(log_dose && any(grid==0)) {
      graphics::segments(left,band[1,1],left,band[3,1],col="#155E75",lwd=2)
      graphics::points(left,band[2,1],pch=18,col="#155E75")
    }
    ec <- fit$estimate["EC50","median"]
    if(ec>=xmin && ec<=xmax) graphics::abline(v=xp(ec),lty=2,col="#64748B")
  }
  graphics::points(xp(d$dose),d$response,pch=19,col=cols[match(d$replicate,reps)])
  if(length(reps)<=12) graphics::legend("topleft",legend=reps,col=cols,pch=19,bty="n",cex=.75,title="Replicate")
  graphics::title(main=if(is.null(band)) "Observed data only" else "Population Hill curve",sub=if(is.null(band)) fit$status else "Median and pointwise 95% credible band for mean response")
  invisible(NULL)
}
