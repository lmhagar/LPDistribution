## this code file is used to automate Algorithm 2 under the conditional approach

## load necessary packages (you may require others)
require(foreach)
require(doParallel)
require(doSNOW)

#' Estimate the LP curve under the conditional approach
#'
#' This function takes various inputs and estimates the LP curve
#' under the conditional approach; a table and plot summarizing the LP
#' curve are returned. Progress will be output to the console. 
#'
#' @param logLenFn A function that takes in a sample size `n`, credibility or 
#'                 confidence level `alpha`, parameters `param`, and prior parameters
#'                 `prior` (if applicable; set `prior = NULL` for frequentist analyses);
#'                 The function generates a sample and returns the logarithm of the CI length.
#'                 An example function is provided and used below.
#' @param param A vector of parameters to be passed into `logLenFn`
#' @param prior A vector of prior parameters (`NULL` for frequentist analyses)
#' @param q The target probability between 0 and 1
#' @param l The (positive) target length
#' @param alpha The credibility or confidence level 
#' @param m The number of simulation repetitions per sampling distribution estimate
#' @param packages A vector of packages to be loaded into a parallel environment 
#'                (e.g., `c("MASS", "survival")`); `NULL` if only `"stats"` package is required
#' @param nCores Number of cores used for parallelization; it is maximum number of cores minus 1
#'               if `NULL` is the input
#'
#' @return A table and plot summarizing the LP curve with the recommended `n`
getLPCurveCond <- function(logLenFn, param, prior = NULL, q, l, alpha, m = 10^4, 
                           packages = NULL, nCores = NULL){
  
  ## convert target length to logarithmic scale
  logL <- log(l)
  
  ## generate a single large sample to get initial estimate of mu_l
  n <- 10000
  
  ## get the CI length for a single large sample to get a crude estimate for
  ## Lambda and n0
  L0 <- exp(logLenFn(n, alpha = alpha, param = param, prior = prior))
  Lambda0 <- sqrt(n)*L0/(2*qnorm(1 - alpha/2))
  n0 <- ceiling(4*qnorm(1-alpha/2)^2*Lambda0^2/l^2)
  
  ## make sure the initial sample size is not too small
  n0 <- max(n0, 30)
  
  ## set up parallelization
  cores=detectCores()
  cl <- makeSOCKcluster(min(nCores, cores[1]-1))
  
  registerDoSNOW(cl)
  pb <- txtProgressBar(max = m, style = 3)
  progress <- function(n) setTxtProgressBar(pb, n)
  opts <- list(progress = progress)
  
  ## get the sampling distribution estimate at the first sample size n0
  n <- n0
  print(paste0("Estimating sampling distribution of CI lengths at n0 = ",n0))
  res0 <- foreach(i=1:m, .combine=rbind, .packages = packages,
                     .options.snow=opts) %dopar% {
                       logLenFn(n, alpha = alpha, param = param, prior = prior)
                     }
  
  ## construct a linear approximation for the median with the 
  ## limiting slope of -0.5
  res0.med <- median(res0)
  slope.med <- -0.5
  int.med <- res0.med - slope.med*log(n0)
  
  ## construct a linear approximation for the logarithm of the 
  ## absolute differences with the limiting slope of -0.5
  res0.sort <- sort(res0)
  log.abs.diff0 <- log(abs(res0.sort - res0.med))
  slopes.diff <- rep(-0.5, length(res0.sort))
  ints.diff <- log.abs.diff0 - slopes.diff*log(n0)
  
  ## this helper function is used to estimate the LP curve under the conditional approach
  get.lpc.cond <- function(n, int.med, ints.diff, slope.med, slopes.diff, l){
    med.n <- int.med + slope.med*log(n)
    
    log.abs.diffs <- ints.diff + slopes.diff*log(n)
    
    abs.diffs <- exp(log.abs.diffs)
    mmm <- length(abs.diffs)
    diffs <- c(rep(-1, mmm/2), rep(1, mmm/2))*abs.diffs
    
    lsamps <- med.n + diffs
    
    return(mean(lsamps <= log(l)))
  }
  
  ## initialize guess for the second sample size
  n1 <- 2*n0
  
  ## estimate the LP curve at this initial sample size
  lpc.temp <- get.lpc.cond(n1, int.med, ints.diff, slope.med, slopes.diff, l)
  
  ## increase n1 if needed
  if (lpc.temp >= q){
    upper <- n1
  }
  else {
    n <- ceiling(3*min(n0, n1))
    lpc.temp <- get.lpc.cond(n, int.med, ints.diff, slope.med, slopes.diff, l)
    lpc.temp_final <- lpc.temp
    upper <- n
    
    while(lpc.temp < q){
      n <- ceiling(1.5*n)
      lpc.temp <- get.lpc.cond(n, int.med, ints.diff, slope.med, slopes.diff, l)
      lpc.temp_final <- lpc.temp
      if (lpc.temp >= q){
        upper <- n
      }
    }
  }
  
  ## increase n1 if needed
  if (lpc.temp < q){
    lower <- n
  }
  else{
    n <- floor(0.25*max(n0, n1))
    lpc.temp <- get.lpc.cond(n, int.med, ints.diff, slope.med, slopes.diff, l)
    lower <- n
    
    while(lpc.temp >= q){
      n <- floor(0.5*n)
      lpc.temp <- get.lpc.cond(n, int.med, ints.diff, slope.med, slopes.diff, l)
      if (lpc.temp < q){
        lower <- n
      }
    }
  }
  

  ## implement binary search given these bounds for the sample size
  while ((upper - lower) > 1){
    n <- ceiling(0.5*(upper + lower))
    
    ## use the linear approximations to estimate sampling 
    ## distributions for new sample sizes
    lpc.temp <- get.lpc.cond(n, int.med, ints.diff, slope.med, slopes.diff, l)
    
    if (lpc.temp >= q){
      upper <- n
      H1_final <- lpc.temp
    }
    else{
      lower <- n
    }
  }
  
  ## get the final estimate for n1
  n1 <- upper

  ## make sure the sample sizes are not too close together
  buffer <- ceiling(0.1*max(n0, n1))
  
  ## adjust sample size if needed
  if (abs(n1-n0) < buffer){
    if (n1 <= n0){
      n1 <- n0 - buffer
    } else {
      n1 <- n0 + buffer
    }
  }
  n <- n1
  
  print(paste0("Estimating sampling distribution of CI lengths at n1 = ",n1))
  res1 <- foreach(i=1:m, .combine=rbind, .packages = packages,
                  .options.snow=opts) %dopar% {
                    logLenFn(n, alpha = alpha, param = param, prior = prior)
                  }
  
  ## recalibrate the slopes using the two sampling distribution estimates
  res1.med <- median(res1)
  slope.med <- (res1.med - res0.med)/(log(n1) - log(n0))
  int.med <- res0.med - slope.med*log(n0)
  
  res1.sort <- sort(res1)
  log.abs.diff1 <- log(abs(res1.sort - res1.med))
  slopes.diff <- (log.abs.diff1 - log.abs.diff0)/(log(n1) - log(n0))
  ints.diff <- log.abs.diff0 - slopes.diff*log(n0)
  
  ## find a sequence of n values for which to plot the LP curve
  plot.min <- floor(0.25*min(n0, n1))
  plot.max <- ceiling(4*max(n0, n1))
  plot.n <- seq(plot.min, plot.max, 1)
  
  lp.curve <- sapply(plot.n, get.lpc.cond, int.med = int.med, ints.diff = ints.diff,
                      slope.med = slope.med, slopes.diff = slopes.diff, l = l)
  
  lp.curve <- cbind(plot.n, lp.curve)
  lp.curve <- subset(lp.curve, lp.curve[,2] >= 0.01 & lp.curve[,2] <= 0.99)
  
  ## get the sample size recommendation
  lp.rec <- subset(lp.curve, lp.curve[,2] >= q)
  if (nrow(lp.rec) > 1){
    n.rec <- lp.rec[1,1]
  } else {
    n.rec <- NA
  }
  
  print(paste0("The sample size recommendation is n = ", n.rec))
  
  ## print a plot of the LP curve and denote the target probability
  ## and sample size recommendation
  plot(lp.curve[,1], lp.curve[,2], type = "l", col = "blue",
       ylab = "LP Curve", xlab = bquote(italic(n)))
  abline(h = q, lty = 2)
  abline(v = n.rec, lty = 2)
  
  colnames(lp.curve) <- c("n", "LPcurve")
  
  closeAllConnections()
  
  ## return the table summarizing the LP curve
  return(lp.curve)
  
}

#' Example function to return the logarithm of a CI length
#'
#' This function takes in a sample size, data generating parameters, prior 
#' parameters, and credibility level; it generates a sample using these inputs
#' and returns the logarithm of the CI length. This example function corresponds
#' to the normal mean example in Appendix B.1. This function, but not the previous one,
#' needs to be updated to implement the methods
#'
#' @param n A sample size
#' @param alpha The credibility or confidence level 
#' @param param A vector of parameters used for data generation; for this example,
#'              `param` is the mean and standard deviation of the normal distribution
#'              used for data generation
#' @param prior A vector of prior parameters (`NULL` for frequentist analyses); for
#'              this example, `prior` represents the four parameters for the 
#'              normal-gamma-inverse prior
#'
#' @return A CI length on the logarithmic scale
getLogLen <- function(n, alpha, param, prior){
  ## extract parameters for the normal distribution
  mu <- param[1]
  sigma <- param[2]
  
  ## generate a sample of size n
  y <- rnorm(n,mu,sigma)
  
  ## extract the prior parameters (normal-inverse-gamma)
  mu0 <- prior[1]
  lambda0 <- prior[2]
  a0 <- prior[3]
  b0 <- prior[4]
  
  ## we have a conjugate prior, so the equal-tailed credible interval can be obtained analytically
  ## get the posterior parameters (normal-inverse-gamma)
  mu.star = (lambda0*mu0 + n*mean(y))/(lambda0 + n)
  lambda.star  = lambda0 + n
  a.star  = a0 + n/2
  b.star  = b0 + 0.5*( sum((y - mean(y))^2) + lambda0*n*(mean(y)-mu0)^2/(lambda0 + n) )
  
  nu.star = 2*a.star
  omega.star = (b.star/a.star)/lambda.star
  
  ## get the estimated length of the CI
  l.est <- sqrt(omega.star)*(qt(1- alpha/2, 2*a.star) - qt(alpha/2, 2*a.star))
  
  ## return logarithm of CI length
  log(l.est)
}

## example use of the function to generate the logarithm of the CI length
## for the normal mean example in Appendix B.1 with the diffuse prior
getLogLen(n = 10, alpha = 0.05, param = c(5, sqrt(2)), prior = c(0, 1, 2, 2))

## example use of the function to approximate the LP curve under the 
## conditional approach; these inputs need to be changed to match your example
example.app.b1 <- getLPCurveCond(logLenFn = getLogLen, param = c(5, sqrt(2)), 
                                 prior = c(0, 1, 2, 2), q = 0.8, l = 0.6, 
                                 alpha = 0.05, m = 10000)