## this code file is used to automate Algorithm 2 under the predictive approach

## load necessary packages (you may require others)
require(foreach)
require(doParallel)
require(doSNOW)

#' Estimate the LP curve under the predictive approach
#'
#' This function takes various inputs and estimates the LP curve
#' under the predictive approach; a table and plot summarizing the LP
#' curve are returned. Progress will be output to the console. 
#'
#' @param logLenFn A function that takes in a sample size `n`, credibility or 
#'                 confidence level `alpha`, parameters `param`, and prior parameters
#'                 `prior` (if applicable; set `prior = NULL` for frequentist analyses);
#'                 The function generates a sample and returns the logarithm of the CI length.
#'                 An example function is provided and used below.
#' @param paramFn A function that takes in the number of simulation repetitions `m` and
#'                returns a matrix of parameter values such that each row of the returned
#'                can be input into `logLenFn`; the rows of the returned matrix should be
#'                sorted according to the resulting Lambda_r values (i.e., the rows with
#'                the smallest Lambda_r values should come first). The Lambda_r value is
#'                some function of the model parameters that depends on the context of 
#'                the problem
#' @param hyper A vector of hyperparameters to be passed into paramFn
#' @param prior A vector of prior parameters (`NULL` for frequentist analyses)
#' @param q The target probability between 0 and 1
#' @param l The (positive) target length
#' @param alpha The credibility or confidence level 
#' @param m The number of simulation repetitions per sampling distribution estimate
#' @param bins The number of bins used for the predictive approach
#' @param packages A vector of packages to be loaded into a parallel environment 
#'                (e.g., `c("MASS", "survival")`); `NULL` if only `"stats"` package is required
#' @param nCores Number of cores used for parallelization; it is maximum number of cores minus 1
#'               if `NULL` is the input
#'
#' @return A table and plot summarizing the LP curve with the recommended `n`
getLPCurvePred <- function(logLenFn, paramFn, hyper, prior = NULL, q, l, alpha, m = 10^4, 
                           bins = 10, packages = NULL, nCores = NULL){
  
  ## convert target length to logarithmic scale
  logL <- log(l)
  
  ## generate a single large sample to get initial estimate of mu_l
  n <- 10000
  
  ## get the CI length for a single large sample to get a crude estimate for
  ## Lambda and n0 at several parameter draws
  L0 <- NULL
  Lambda0 <- NULL
  n0 <- NULL
  
  ## get 100 parameter values
  param0 <- paramFn(100, hyper = hyper)
  for (i in 1:100){
    L0[i] <- exp(logLenFn(n, alpha = alpha, param = param0[i,], prior = prior))
    Lambda0[i] <- sqrt(n)*L0[i]/(2*qnorm(1 - alpha/2))
    n0[i] <- ceiling(4*qnorm(1-alpha/2)^2*Lambda0[i]^2/l^2)
  }
  
  ## make sure the initial sample size is not too small
  n0 <- max(round(median(n0)), 30)
  
  ## set up parallelization
  cores=detectCores()
  cl <- makeSOCKcluster(min(nCores, cores[1]-1))
  
  registerDoSNOW(cl)
  pb <- txtProgressBar(max = m, style = 3)
  progress <- function(n) setTxtProgressBar(pb, n)
  opts <- list(progress = progress)
  
  ## get the sampling distribution estimate at the first sample size n0
  n <- n0
  param0 <- paramFn(m, hyper = hyper)
  print(paste0("Estimating sampling distribution of CI lengths at n0 = ",n0))
  res0 <- foreach(i=1:m, .combine=rbind, .packages = packages,
                     .options.snow=opts) %dopar% {
                       logLenFn(n, alpha = alpha, param = param0[i,], prior = prior)
                     }
  
  ## get the number of CI lengths per bin
  m_bin <- rep(floor(m/bins), bins)
  if (m%%bins != 0){
    m_seg[seq(1, m%%bins, 1)] <- rep(ceiling(m/bins), m%%bins)
  }
  bin_start <- c(0,cumsum(m_bin))
  
  slope.meds <- NULL
  int.meds <- NULL
  slope.diffs <- NULL
  int.diffs <- NULL
  for (k in 1:bins){
    res0_temp <- res0[seq(bin_start[k]+1, bin_start[k+1], 1)]
    
    res0_temp.med <- median(res0_temp)
    
    ## use the limiting slope of 0.5
    slope_temp.med <- -0.5
    int_temp.med <- res0_temp.med - slope_temp.med*log(n0)
    
    res0_temp <- sort(res0_temp)
    
    ## again use the limiting slope of 0.5
    log.abs.diff0 <- log(abs(res0_temp - res0_temp.med))
    slope_temp.diff <- rep(-0.5, length(res0_temp))
    int_temp.diff <- log.abs.diff0 - slope_temp.diff*log(n0)
    
    slope.meds <- c(slope.meds, slope_temp.med)
    int.meds <- c(int.meds, int_temp.med)
    
    slope.diffs <- c(slope.diffs, slope_temp.diff)
    int.diffs <- c(int.diffs, int_temp.diff)
  }
  
  # ## construct a linear approximation for the median with the 
  # ## limiting slope of -0.5
  # res0.med <- median(res0)
  # slope.med <- -0.5
  # int.med <- res0.med - slope.med*log(n0)
  # 
  # ## construct a linear approximation for the logarithm of the 
  # ## absolute differences with the limiting slope of -0.5
  # res0.sort <- sort(res0)
  # log.abs.diff0 <- log(abs(res0.sort - res0.med))
  # slopes.diff <- rep(-0.5, length(res0.sort))
  # ints.diff <- log.abs.diff0 - slopes.diff*log(n0)
  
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
  
  ## this function uses the previous helper function to estimate the LP curve
  ## under the predictive approach
  get.lpc.pred <- function(n, int.meds, ints.diffs, slope.meds, slopes.diffs, l){
    
    lpc.vec <- NULL
    for (k in 1:bins){
      lpc.vec[k] <- get.lpc.cond(n, int.meds[k], ints.diffs[seq(bin_start[k]+1, bin_start[k+1], 1)],
                            slope.meds[k], slopes.diffs[seq(bin_start[k]+1, bin_start[k+1], 1)], l)
    }
    
    return(mean(lpc.vec))
  }
  
  ## initialize guess for the second sample size
  n1 <- 2*n0
  
  # return(list(int.meds, int.diffs, slope.meds, slope.diffs))
  
  ## estimate the LP curve at this initial sample size
  lpc.temp <- get.lpc.pred(n1, int.meds, int.diffs, slope.meds, slope.diffs, l)
  
  ## increase n1 if needed
  if (lpc.temp >= q){
    upper <- n1
  }
  else {
    n <- ceiling(3*min(n0, n1))
    lpc.temp <- get.lpc.pred(n, int.meds, int.diffs, slope.meds, slope.diffs, l)
    lpc.temp_final <- lpc.temp
    upper <- n
    
    while(lpc.temp < q){
      n <- ceiling(1.5*n)
      lpc.temp <- get.lpc.pred(n, int.meds, int.diffs, slope.meds, slope.diffs, l)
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
    lpc.temp <- get.lpc.pred(n, int.meds, int.diffs, slope.meds, slope.diffs, l)
    lower <- n
    
    while(lpc.temp >= q){
      n <- floor(0.5*n)
      lpc.temp <- get.lpc.pred(n, int.meds, int.diffs, slope.meds, slope.diffs, l)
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
    lpc.temp <- get.lpc.pred(n, int.meds, int.diffs, slope.meds, slope.diffs, l)
    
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
  
  param1 <- paramFn(m, hyper = hyper)
  print(paste0("Estimating sampling distribution of CI lengths at n1 = ",n1))
  res1 <- foreach(i=1:m, .combine=rbind, .packages = packages,
                  .options.snow=opts) %dopar% {
                    logLenFn(n, alpha = alpha, param = param1[i,], prior = prior)
                  }
  
  ## recalibrate the slopes using the two sampling distribution estimates
  slope.meds <- NULL
  int.meds <- NULL
  slope.diffs <- NULL
  int.diffs <- NULL
  for (k in 1:bins){
    res0_temp <- res0[seq(bin_start[k]+1, bin_start[k+1], 1)]
    res1_temp <- res1[seq(bin_start[k]+1, bin_start[k+1], 1)]
    
    res0_temp.med <- median(res0_temp)
    res1_temp.med <- median(res1_temp)
    
    ## use the limiting slope of 0.5
    slope_temp.med <- (res1_temp.med - res0_temp.med)/(log(n1) - log(n0))
    int_temp.med <- res0_temp.med - slope_temp.med*log(n0)
    
    res0_temp <- sort(res0_temp)
    res1_temp <- sort(res1_temp)
    
    ## again use the limiting slope of 0.5
    log.abs.diff0 <- log(abs(res0_temp - res0_temp.med))
    log.abs.diff1 <- log(abs(res1_temp - res1_temp.med))
    slope_temp.diff <- (log.abs.diff1 - log.abs.diff0)/(log(n1) - log(n0))
    int_temp.diff <- log.abs.diff0 - slope_temp.diff*log(n0)
    
    slope.meds <- c(slope.meds, slope_temp.med)
    int.meds <- c(int.meds, int_temp.med)
    
    slope.diffs <- c(slope.diffs, slope_temp.diff)
    int.diffs <- c(int.diffs, int_temp.diff)
  }
  
  
  # res1.med <- median(res1)
  # slope.med <- (res1.med - res0.med)/(log(n1) - log(n0))
  # int.med <- res0.med - slope.med*log(n0)
  # 
  # res1.sort <- sort(res1)
  # log.abs.diff1 <- log(abs(res1.sort - res1.med))
  # slopes.diff <- (log.abs.diff1 - log.abs.diff0)/(log(n1) - log(n0))
  # ints.diff <- log.abs.diff0 - slopes.diff*log(n0)
  
  ## find a sequence of n values for which to plot the LP curve
  plot.min <- floor(0.25*min(n0, n1))
  plot.max <- ceiling(4*max(n0, n1))
  plot.n <- seq(plot.min, plot.max, 1)
  
  # ints.diffs, slope.meds, slopes.diffs
  lp.curve <- sapply(plot.n, get.lpc.pred, int.meds = int.meds, ints.diffs = int.diffs,
                      slope.meds = slope.meds, slopes.diffs = slope.diffs, l = l)
  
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
#'              used for data generation; `param` is a row of the matrix output by
#'              `paramFn`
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

#' Example function to return a matrix of parameter values
#'
#' This function takes in a number of simulation repetitions and generates a 
#' a sample of parameter values as a matrix; each row corresponds to a draw
#' from the "design" prior. The rows of the matrix should be sorted according to
#' the Lambda_r values. This function also needs to be updated to implement the methods
#'
#' @param m The number of simulation repetitions
#' @param hyper A vector of hyperparameters used to generate the data generating
#'              parameters; for this example, the first hyperparameter is the (constant)
#'              mean for all simulation repetitions. The second and third hyperparameters
#'              represent the bounds for the uniform distribution according to which the
#'              standard deviation is distributed
#'
#' @return A matrix of parameter values
getParams <- function(m, hyper){
  ## extract parameters for the normal distribution
  
  ## mus are the same for all repetitions
  mus <- rep(hyper[1], m)
  
  ## sigmas are uniformly distributed between sigma_l and sigma_u
  sigma_l <- hyper[2]
  sigma_u <- hyper[3]
  
  ## generate a sample of parameters of size m
  sigmas <- runif(m, sigma_l, sigma_u)
  
  ## sort parameters according to Lambda_r values (higher
  ## sigma implies higher Lambda_r)
  sigmas <- sort(sigmas)
  
  ## return matrix of normal parameters 
  cbind(mus, sigmas)
}

## example use of the function to generate parameter values for the 
## predictive approach; this function is tailored to the normal mean
## example in Appendix B.1 and needs to be adapted to your setting
getParams(m = 10, hyper = c(5, 1, 1 + 2*(sqrt(2)-1)))

## example use of the function to approximate the LP curve under the 
## predictive approach; these inputs need to be changed to match your example
example.app.b1 <- getLPCurvePred(logLenFn = getLogLen, paramFn = getParams, 
                                 hyper = c(5, 1, 1 + 2*(sqrt(2)-1)),
                                 prior = c(0, 1, 2, 2), q = 0.8, l = 0.6, 
                                 alpha = 0.05, m = 10000)