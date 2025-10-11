## this code file is used to reproduce the results from Section 6.2

## load necessary packages
require(foreach)
require(doParallel)
require(doSNOW)
require(numDeriv)
require(ggplot2)
require(ggpubr)
require(cowplot)
require(qrng)
require(rjags)
require(coda)

expit <- function(x){1/(1 + exp(-x))}
logit <- function(x){log(x) - log(1-x)}

## this helper function is used to approximate the Fisher information
## by simulating data using quasi-Monte Carlo methods; the inputs
## are described as follows:
## n: the sample size
## cutpoints: a vector of cut points for the time intervals
## hazards: a vector of constant hazards for each section
## beta: value for the regression coefficient
## x: covariate values drawn using qMC
## u: realizations drawn from [0,1] drawn using qMC
dat.sim.x <- function(n, cutpoints, hazards, beta, x, u) {
  
  ## Compute interval widths
  intervals <- c(0, cutpoints)
  widths <- diff(intervals)
  
  ## Initialize results and generate pseudorandom sequence for
  ## CDF inversion
  y <- rep(0, n)
  event <- rep(0, n)
  
  incremental_hazards <- NULL
  for (k in 1:length(hazards)){
    incremental_hazards <- rbind(incremental_hazards, widths[k]*hazards[k]*exp(beta*x))
  }
  
  cumulative_hazards <- apply(incremental_hazards, 2, cumsum)
  
  which.done <- NULL
  for (k in 1:length(hazards)){
    which.above <- which(u > exp(-cumulative_hazards[k,]))
    which.current <- subset(which.above, !(which.above %in% which.done))
    which.done <- c(which.done, which.current)
    
    if (length(which.current) > 0){
      y[which.current] <- intervals[k] - (log(u[which.current]) + cumulative_hazards[k, which.current]
                                          - incremental_hazards[k, which.current])/(hazards[k]*exp(beta*x[which.current]))
      event[which.current] <- 1
    }
  }
  
  which.admin <- which(event == 0)
  if (length(which.admin) > 0){
    y[which.admin] <- max(intervals)
  }
  
  return(data.frame(t = y, delta = event, x = x))
}

## this helper function is used to calculate the median resolution
## time (when the covariate x = 0) for a given set of parameter inputs; 
## the inputs are described as follows:
## x: the logarithm of the baseline hazards (not the covariate x,
##    but called x due to numDeriv usage)
calc.med.grad <- function(x) {
  
  ## exponentiate baseline hazards
  h <- exp(x) 
  cutpoints <- c(7, 14, 21, 28)
  
  ## cumulative hazard and median time
  cum_hazard <- 0
  median_time <- 0
  log_2 <- log(2)

  cutpoints <- c(0, cutpoints)
  
  ## iterate through intervals
  for (k in seq_along(h)) {
    ## get incremental hazard from the interval
    interval_length <- cutpoints[k + 1] - cutpoints[k]
    hazard_rate <- h[k] 
    interval_hazard <- hazard_rate * interval_length
    
    ## check whether cumulative hazard is greater than log2
    if (cum_hazard + interval_hazard >= log_2) {
      ## median falls within this interval
      remaining_hazard <- log_2 - cum_hazard
      median_time <- cutpoints[k] + remaining_hazard / hazard_rate
      break
    } else {
      ## else update the cumulative hazard
      cum_hazard <- cum_hazard + interval_hazard
    }
  }
  
  return(median_time)
}

## this function is used to analytically approximate the LP distribution
## for the proportional hazards model; the inputs are given below:
## l: criteria for length of CI
## alpha: the credibility level of the CI
## beta, h: parameter inputs defined in paper
## sigCt: parameter sigma_x from the paper
## m: number of simulation repetitions to estimate the Fisher information
##    using quasi-Monte carlo
get.lpd <- function(l = 2, alpha = 0.05, h = c(0.045, 0.095, 0.0325, 0.01),
                    beta = 0.5, sigCt = 0.25, m = 2^16){
  
  ## take derivatives for Fisher info on the logarithmic scale, so 
  ## we must convert; initialize cut points
  logh <- log(h)
  cutpoints <- c(7, 14, 21, 28)
  intervals <- c(0, cutpoints)
  widths <- diff(intervals)
  
  ## compute sqrt lambda for given parameter values using qMC
  get.sqrt.lambda <- function(xx){
    
    ## take inputs from vector (must be a vector for numDeriv)
    logh <- xx[1:4]
    beta <- xx[5]
    
    ## get sobol sequence to generate covariates and u realizations
    sob <- sobol(m, 2, randomize = "digital.shift", seed = 1)
    
    x <- qnorm(sob[,1], 0, sigCt)
    ## generate data using qMC
    dat.sob <- dat.sim.x(m, cutpoints, hazards = exp(logh), beta = beta, x = x,
                         u = sob[,2])
    
    ## numerically compute the derivatives required for g
    grad.g <- grad(calc.med.grad, x = logh)
    
    ## get observed Fisher info
    
    ## diagonal components for log hazards
    R <- mean(pmin(dat.sob$t, cutpoints[1])*exp(beta*dat.sob$x))
    for (k in 2:length(cutpoints)){
      R <- c(R, mean(pmin(pmax(dat.sob$t - cutpoints[k-1], 0), widths[k])*exp(beta*dat.sob$x)))
    }
    
    ## off diagonal components
    S1 <- mean(pmin(dat.sob$t, cutpoints[1])*exp(beta*dat.sob$x)*dat.sob$x)
    for (k in 2:length(cutpoints)){
      S1 <- c(S1, mean(pmin(pmax(dat.sob$t - cutpoints[k-1], 0), widths[k])*exp(beta*dat.sob$x)*dat.sob$x))
    }
    
    ## component for regression coefficient
    S2 <- mean(pmin(dat.sob$t, cutpoints[1])*exp(beta*dat.sob$x)*dat.sob$x^2)
    for (k in 2:length(cutpoints)){
      S2 <- c(S2, mean(pmin(pmax(dat.sob$t - cutpoints[k-1], 0), widths[k])*exp(beta*dat.sob$x)*dat.sob$x^2))
    }
    
    h <- exp(logh)
    
    ## construct observed Fisher info and invert
    D1 <- diag(R*h)
    D2 <- S1*h
    D3 <- sum(S2*h)
    
    obs.Fish <- rbind(cbind(D1, D2), c(D2, D3))
    inv.Fish <- solve(obs.Fish)[1:4, 1:4]
    
    lambda <- t(grad.g)%*%inv.Fish%*%grad.g
    
    return(sqrt(lambda))
  }
  
  ## get mean of LP distribution
  sqrt.lambda <- get.sqrt.lambda(c(log(h), beta))
  mu_l <- 4*qnorm(1-alpha/2)^2*sqrt.lambda^2/l^2
  
  ## now get sigma_l
  grad.tau <- grad(get.sqrt.lambda, x = c(log(h), beta))
  
  ## we need to estimate the Fisher information outside the inner function
  sob <- sobol(m, 2, randomize = "digital.shift", seed = 1)
  
  x <- qnorm(sob[,1], 0, sigCt)
  dat.sob <- dat.sim.x(m, cutpoints, hazards = h, beta = beta, x = x,
                       u = sob[,2])
  
  ## numerically compute the derivatives required for g
  grad.g <- grad(calc.med.grad, x = logh)
  
  ## repeat steps from earlier
  R <- mean(pmin(dat.sob$t, cutpoints[1])*exp(beta*dat.sob$x))
  for (k in 2:length(cutpoints)){
    R <- c(R, mean(pmin(pmax(dat.sob$t - cutpoints[k-1], 0), widths[k])*exp(beta*dat.sob$x)))
  }
  
  S1 <- mean(pmin(dat.sob$t, cutpoints[1])*exp(beta*dat.sob$x)*dat.sob$x)
  for (k in 2:length(cutpoints)){
    S1 <- c(S1, mean(pmin(pmax(dat.sob$t - cutpoints[k-1], 0), widths[k])*exp(beta*dat.sob$x)*dat.sob$x))
  }
  
  S2 <- mean(pmin(dat.sob$t, cutpoints[1])*exp(beta*dat.sob$x)*dat.sob$x^2)
  for (k in 2:length(cutpoints)){
    S2 <- c(S2, mean(pmin(pmax(dat.sob$t - cutpoints[k-1], 0), widths[k])*exp(beta*dat.sob$x)*dat.sob$x^2))
  }
  
  D1 <- diag(R*h)
  D2 <- S1*h
  D3 <- sum(S2*h)
  
  obs.Fish <- rbind(cbind(D1, D2), c(D2, D3))
  inv.Fish <- solve(obs.Fish)
  
  tau <- as.numeric(t(grad.tau)%*%inv.Fish%*%grad.tau)
  sigma_l <- 4*qnorm(1 - alpha/2)*sqrt(tau)/l
  
  ## return mean and standard deviation
  return(c(mu_l, sigma_l))
}

## this is the inner function from the previous one; 
## we need this to bin the CI lengths using simulation later
get.sqrt.lambda <- function(xx){
  
  logh <- xx[1:4]
  beta <- xx[5]
  
  cutpoints <- c(7, 14, 21, 28)
  intervals <- c(0, cutpoints)
  widths <- diff(intervals)
  
  sob <- sobol(m, 2, randomize = "digital.shift", seed = 1)
  
  x <- qnorm(sob[,1], 0, 0.25)
  dat.sob <- dat.sim.x(m, cutpoints, hazards = exp(logh), beta = beta, x = x,
                       u = sob[,2])
  
  ## numerically compute the derivatives required for g
  grad.g <- grad(calc.med.grad, x = logh)
  
  ## get observed Fisher info
  R <- mean(pmin(dat.sob$t, cutpoints[1])*exp(beta*dat.sob$x))
  for (k in 2:length(cutpoints)){
    R <- c(R, mean(pmin(pmax(dat.sob$t - cutpoints[k-1], 0), widths[k])*exp(beta*dat.sob$x)))
  }
  
  S1 <- mean(pmin(dat.sob$t, cutpoints[1])*exp(beta*dat.sob$x)*dat.sob$x)
  for (k in 2:length(cutpoints)){
    S1 <- c(S1, mean(pmin(pmax(dat.sob$t - cutpoints[k-1], 0), widths[k])*exp(beta*dat.sob$x)*dat.sob$x))
  }
  
  S2 <- mean(pmin(dat.sob$t, cutpoints[1])*exp(beta*dat.sob$x)*dat.sob$x^2)
  for (k in 2:length(cutpoints)){
    S2 <- c(S2, mean(pmin(pmax(dat.sob$t - cutpoints[k-1], 0), widths[k])*exp(beta*dat.sob$x)*dat.sob$x^2))
  }
  
  h <- exp(logh)
  
  D1 <- diag(R*h)
  D2 <- S1*h
  D3 <- sum(S2*h)
  
  obs.Fish <- rbind(cbind(D1, D2), c(D2, D3))
  inv.Fish <- solve(obs.Fish)[1:4, 1:4]
  
  lambda <- t(grad.g)%*%inv.Fish%*%grad.g
  
  return(sqrt(lambda))
}

tic <- Sys.time()
lpd.cond <- get.lpd(l = 2, alpha = 0.05, beta = 0.5)
toc <- Sys.time()
toc - tic

## the parameters are 329.45 and 72.72

## now we estimate the LP distribution under the predictive approach

## generate 1000 parameter values from a design prior
mm <- 1000
set.seed(1)
logh1 <- rnorm(mm, log(0.045), 0.07)
logh2 <- rnorm(mm, log(0.095), 0.07)
logh3 <- rnorm(mm, log(0.0325), 0.07)
logh4 <- rnorm(mm, log(0.01), 0.07)
betas <- rnorm(mm, 0.5, 0.07)

## save parameter values to .csv file
params.df <- data.frame(logh1 = logh1, logh2 = logh2, 
                        logh3 = logh3, logh4 = logh4,
                        beta = betas)
write.csv(params.df, "params_pred.csv", row.names = FALSE)

## get the normal parameters for each set of parameters from the design prior
lpds <- foreach(i=1:mm, .packages=c('qrng', 'numDeriv'), .combine=rbind,
                   .options.snow=opts) %dopar% {
                     
                     get.lpd(l = 2, alpha = 0.05, beta = betas[i],
                             h = exp(c(logh1[i], logh2[i], logh3[i], logh4[i])))
                     
                   }

## save results
write.csv(lpds, "lpd_params.csv", row.names = FALSE)

## this function is used later to plot the estimate LP curve
## under the predictive at a particular value of n given 
## a vector of means and standard deviations
lp.pred <- function(n, mu_ls, sigma_ls){
  mean(pnorm(n, mu_ls, sigma_ls))
}

## this is the function used to simulate data for Algorithm 2 with
## pseudorandom sequences, not quasi-MC;
## the inputs and functionality are otherwise the same as data.sim.x()
dat.sim <- function(n, cutpoints = c(7,14,21,28), 
                    hazards = c(0.045, 0.095, 0.0325, 0.01), 
                    beta = 0.25, sigCt = 0.25) {
  
  ## Generate covariate x
  x <- rnorm(n, 0, sigCt)
  
  ## Compute interval widths
  intervals <- c(0, cutpoints)
  widths <- diff(intervals)
  
  ## Initialize results and generate pseudorandom sequence for
  ## CDF inversion
  y <- rep(0, n)
  event <- rep(0, n)
  u <- runif(n)
  
  incremental_hazards <- NULL
  for (k in 1:length(hazards)){
    incremental_hazards <- rbind(incremental_hazards, widths[k]*hazards[k]*exp(beta*x))
  }
  
  cumulative_hazards <- apply(incremental_hazards, 2, cumsum)
  
  which.done <- NULL
  for (k in 1:length(hazards)){
    which.above <- which(u > exp(-cumulative_hazards[k,]))
    which.current <- subset(which.above, !(which.above %in% which.done))
    which.done <- c(which.done, which.current)
    
    if (length(which.current) > 0){
      y[which.current] <- intervals[k] - (log(u[which.current]) + cumulative_hazards[k, which.current]
                                          - incremental_hazards[k, which.current])/(hazards[k]*exp(beta*x[which.current]))
      event[which.current] <- 1
    }
  }
  
  which.admin <- which(event == 0)
  if (length(which.admin) > 0){
    y[which.admin] <- max(intervals)
  }
  
  return(data.frame(t = y, delta = event, x = x))
}

## function to process data for the expedited JAGS model;
## the inputs are as follows:
## dat: data frame generated using dat.sim() function
## cutpoints: a vector of cutpoints for the piecewise intervals
dat.proc <- function(dat, cutpoints = c(7,14,21,28)){
  
  ## obtain summary statistics for the data
  ## compute interval widths
  intervals <- c(0, cutpoints)
  widths <- diff(intervals)
  
  ## get the total number of events by interval segment
  ev <- dat$delta
  tm <- dat$t
  e_seg <- sum((tm<=cutpoints[1])*ev)
  for (k in 2:length(cutpoints)){
    e_seg <- c(e_seg, sum((tm > cutpoints[k-1] & tm<=cutpoints[k])*ev))
  }
  
  ## get the total product of events and covariates
  e_x <- sum((dat$x)*ev)
  
  ## get the total time at risk multiplied by covariates
  e_tr <- pmin(tm, cutpoints[1])
  for (k in 2:length(cutpoints)){
    e_tr <- cbind(e_tr, pmin(pmax(tm - cutpoints[k-1], 0), widths[k]))
  }
  
  ## return the pre-processed statistics to expedite JAGS processing
  return(list(e_seg = e_seg, e_x = e_x, exp_x = exp(dat$x), e_t1 = e_tr[,1],
              e_t2 = e_tr[,2], e_t3 = e_tr[,3], e_t4 = e_tr[,4]))
}

## function to get the posterior distribution; 
## we later need to convert to get the median resolution time;
## the inputs are as follows:
## jags_model: the name of the JAGS file (must be in the working directory)
## dat_list: processed statistics from dat.proc() function
## prec_beta: the prior precision for the regression coefficient
## prec_logh: the prior precisions for the log hazards
## burnin: the number of burnin iterations for MCMC
## nchains: the number of MCMC chains
## nthin: the thinning parameter for MCMC
## ndraws: the number of MCMC draws that should be retained
## mu_beta: the prior mean for the regression coefficient
## mu_logh: the prior means for the log hazards
get.post <- function(jags_model, dat_list, prec_beta = 0.01, 
                     prec_logh = rep(0.01, 4), burnin = 1000,
                     nchains = 1, nthin = 1, ndraws = 5000, mu_beta = 0,
                     mu_logh = rep(0, 4)){
  
  ## initialize model
  model.fit <- jags.model(file=jags_model,
                          data=list(e_seg = dat_list[[1]], e_x = dat_list[[2]], 
                                    exp_x = dat_list[[3]], e_t1 = dat_list[[4]],
                                    e_t2 = dat_list[[5]], e_t3 = dat_list[[6]],
                                    e_t4 = dat_list[[7]], K = length(dat_list[[1]]), 
                                    prec_beta = prec_beta, prec_logh = prec_logh, zero = 0,
                                    mu_beta = mu_beta, mu_logh = mu_logh), 
                          n.chains = nchains, quiet = TRUE)
  
  ## update models and extract posterior draws
  update(model.fit, burnin, progress.bar = "none")
  model.samples <- coda.samples(model.fit, c("log_h"), 
                                n.iter=ndraws, thin=nthin, progress.bar = "none")
  
  as.matrix(model.samples)
}

## this function takes posterior draws and computes a posterior draw for the 
## median resolution time when x = 0; the inputs are as follows:
## h: a vector of baseline hazards
## cutpoints: a vector of cutpoints

calculate_median <- function(h, cutpoints) {
  
  ## cumulative hazard and median time
  cum_hazard <- 0
  median_time <- 0
  log_2 <- log(2)
  
  cutpoints <- c(0, cutpoints)
  
  ## iterate through intervals
  for (k in seq_along(h)) {
    ## get incremental hazard from the interval
    interval_length <- cutpoints[k + 1] - cutpoints[k]
    hazard_rate <- h[k] 
    interval_hazard <- hazard_rate * interval_length
    
    ## check whether cumulative hazard is greater than log2
    if (cum_hazard + interval_hazard >= log_2) {
      ## median falls within this interval
      remaining_hazard <- log_2 - cum_hazard
      median_time <- cutpoints[k] + remaining_hazard / hazard_rate
      break
    } else {
      ## update the cumulative hazard
      cum_hazard <- cum_hazard + interval_hazard
    }
  }
  
  return(median_time)
}

## set up parallelization to estimate LP curve with naive simulation
cores=detectCores()
cl <- makeSOCKcluster(cores[1]-1)

m <- 10000
registerDoSNOW(cl)
pb <- txtProgressBar(max = m, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)

## first conduct simulations under conditional approach with 
## the diffuse prior
## set array of sample sizes
n_vals <- seq(150, 500, 10)
for (j in 1:length(n_vals)){
  n <- n_vals[j]
  sim.res <- foreach(i=1:m, .packages=c('rjags', 'coda'), .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       ## simulate data
                       dat.temp <- dat.sim(n)
                       proc.temp <- dat.proc(dat.temp)
                       post.temp <- get.post("jags_surv.txt", proc.temp)
                       
                       med.temp <- apply(exp(post.temp), 1, calculate_median, cutpoints = c(7, 14, 21, 28))
                       
                       ## get length of this CI
                       ## helper function to optimize to find HDI length
                       intervalLength <- function(data, base, alpha)
                       {
                         quantile(data, base + (1 - alpha)) - quantile(data, base)
                       }
                       
                       alpha <- 0.05
                       optInfo <- optimize(intervalLength, c(0, alpha),
                                           data = med.temp, alpha = alpha)
                       l1 <- unname(optInfo$objective)
                       l1
                       
                     }
  
  write.csv(sim.res, paste0("lmed_uninf_cond_n_", n, ".csv"), row.names = FALSE)   
}

## repeat results for the conditional approach with an 
## informative prior
n_vals <- seq(150, 500, 10)
for (j in 1:length(n_vals)){
  n <- n_vals[j]
  sim.res <- foreach(i=1:m, .packages=c('rjags', 'coda'), .combine=rbind,
                     .options.snow=opts) %dopar% {

                       set.seed(j*m + i + 10000)

                       ## simulate data
                       dat.temp <- dat.sim(n)
                       proc.temp <- dat.proc(dat.temp)
                       post.temp <- get.post("jags_surv.txt", proc.temp, mu_beta = 0.5,
                                             mu_logh = log(c(0.045, 0.095, 0.0325, 0.01)),
                                             prec_beta = 1/0.09, prec_logh = rep(1/0.09, 4))
                       
                       med.temp <- apply(exp(post.temp), 1, calculate_median, cutpoints = c(7, 14, 21, 28))
                       
                       ## get length of this CI
                       ## helper function to optimize to find HDI length
                       intervalLength <- function(data, base, alpha)
                       {
                         quantile(data, base + (1 - alpha)) - quantile(data, base)
                       }
                       
                       alpha <- 0.05
                       optInfo <- optimize(intervalLength, c(0, alpha),
                                           data = med.temp, alpha = alpha)
                       l1 <- unname(optInfo$objective)
                       l1

                     }

  write.csv(sim.res, paste0("lmed_inf_cond_n_", n, ".csv"), row.names = FALSE)
}

# ## we now repeat this process for the predictive approach with diffuse priors
# ## set array of sample sizes
# sig.all <- 0.07
# n_vals <- seq(100, 600, 10)
# for (j in 1:length(n_vals)){
#   n <- n_vals[j]
#   ## simulate the parameter values according to a design prior
#   logh1.temp <- rnorm(m, log(0.045), sig.all)
#   logh2.temp <- rnorm(m, log(0.095), sig.all)
#   logh3.temp <- rnorm(m, log(0.0325), sig.all)
#   logh4.temp <- rnorm(m, log(0.01), sig.all)
#   betas.temp <- rnorm(m, 0.5, sig.all)
#   
#   sim.res <- foreach(i=1:m, .packages=c('rjags', 'coda', 'qrng', 'numDeriv'), .combine=rbind,
#                      .options.snow=opts) %dopar% {
#                        
#                        set.seed(j*m + i + 30000)
#                        
#                        ## simulate data
#                        dat.temp <- dat.sim(n, h = exp(c(logh1.temp[i], logh2.temp[i], 
#                                                  logh3.temp[i], logh4.temp[i])), beta = betas.temp[i])
#                        proc.temp <- dat.proc(dat.temp)
#                        post.temp <- get.post("jags_surv.txt", proc.temp)
#                        
#                        med.temp <- apply(exp(post.temp), 1, calculate_median, cutpoints = c(7, 14, 21, 28))
#                        
#                        ## get length of this CI
#                        ## helper function to optimize to find HDI length
#                        intervalLength <- function(data, base, alpha)
#                        {
#                          quantile(data, base + (1 - alpha)) - quantile(data, base)
#                        }
#                        
#                        alpha <- 0.05
#                        optInfo <- optimize(intervalLength, c(0, alpha),
#                                            data = med.temp, alpha = alpha)
#                        l1 <- unname(optInfo$objective)
#                        
#                        ## return CI length and sqrt lambda value (later used for sorting)
#                        c(l1, get.sqrt.lambda(c(logh1.temp[i], logh2.temp[i], 
#                                                    logh3.temp[i], logh4.temp[i], betas.temp[i])))
#                        
#                      }
#   
#   ## reorder based on (sqrt) lambda values to later construct linear approximations
#   sim.res <- sim.res[order(sim.res[,2]), ]
#   
#   write.csv(sim.res, paste0("lmed_uninf_pred_n_", n, ".csv"), row.names = FALSE)   
# }

## repeat with predictive approach and the informative prior
sig.all <- 0.07
n_vals <- seq(100, 600, 10)
for (j in 1:length(n_vals)){
  n <- n_vals[j]
  logh1.temp <- rnorm(m, log(0.045), sig.all)
  logh2.temp <- rnorm(m, log(0.095), sig.all)
  logh3.temp <- rnorm(m, log(0.0325), sig.all)
  logh4.temp <- rnorm(m, log(0.01), sig.all)
  betas.temp <- rnorm(m, 0.5, sig.all)
  
  sim.res <- foreach(i=1:m, .packages=c('rjags', 'coda', 'qrng', 'numDeriv'), .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i + 40000)
                       
                       ## simulate data
                       ## simulate data
                       dat.temp <- dat.sim(n,
                                           h = exp(c(logh1.temp[i], logh2.temp[i], 
                                                     logh3.temp[i], logh4.temp[i])), beta = betas.temp[i])
                       proc.temp <- dat.proc(dat.temp)
                       post.temp <- get.post("jags_surv.txt", proc.temp, mu_beta = 0.5,
                                             mu_logh = log(c(0.045, 0.095, 0.0325, 0.01)),
                                             prec_beta = 1/0.09, prec_logh = rep(1/0.09, 4))
                       
                       med.temp <- apply(exp(post.temp), 1, calculate_median, cutpoints = c(7, 14, 21, 28))
                       
                       ## get length of this CI
                       ## helper function to optimize to find HDI length
                       intervalLength <- function(data, base, alpha)
                       {
                         quantile(data, base + (1 - alpha)) - quantile(data, base)
                       }
                       
                       alpha <- 0.05
                       optInfo <- optimize(intervalLength, c(0, alpha),
                                           data = med.temp, alpha = alpha)
                       l1 <- unname(optInfo$objective)
                       
                       ## return CI length and sqrt lambda value (later used for sorting)
                       c(l1, get.sqrt.lambda(c(logh1.temp[i], logh2.temp[i], 
                                               logh3.temp[i], logh4.temp[i], betas.temp[i])))
                       
                     }
  
  ## reorder based on (sqrt) lambda values to later construct linear approximations
  sim.res <- sim.res[order(sim.res[,2]), ]
  
  write.csv(sim.res, paste0("lmed_inf_pred_n_", n, ".csv"), row.names = FALSE)   
}

## this function approximates the LP curve under the conditional
## approach; see file for Section 6.1 for more details
find.lpc.cond <- function(samp0, samp1, n0, n1, l, plot.n){
  
  ## take the logarithm of the CI lengths
  lsamp0 <- log(samp0)
  lsamp1 <- log(samp1)
  
  ## get absolute differences with respect to the median of the sampling dist
  lsamp0.med <- median(lsamp0)
  lsamp1.med <- median(lsamp1)
  
  ## get slopes and intercepts for linear approximations (median of sampling dist)
  slope.med <- (lsamp1.med - lsamp0.med)/(log(n1) - log(n0))
  int.med <- lsamp0.med - slope.med*log(n0)
  
  ## get linear approximations for the absolute difference wrt the median
  m <- length(samp0)
  lsamp0 <- sort(lsamp0)
  lsamp1 <- sort(lsamp1)
  
  log.abs.diff0 <- log(abs(lsamp0 - lsamp0.med))
  log.abs.diff1 <- log(abs(lsamp1 - lsamp1.med))
  slopes.diff <- (log.abs.diff1 - log.abs.diff0)/(log(n1) - log(n0))
  ints.diff <- log.abs.diff0 - slopes.diff*log(n0)
  
  ## this function takes the linear approximations and estimates the LP curve 
  ## for a particular value of n
  get.lpc <- function(n, int.med, ints.diff, slope.med, slopes.diff, l){
    med.n <- int.med + slope.med*log(n)
    
    log.abs.diffs <- ints.diff + slopes.diff*log(n)
    
    abs.diffs <- exp(log.abs.diffs)
    diffs <- c(rep(-1, m/2), rep(1, m/2))*abs.diffs
    
    lsamps <- med.n + diffs
    
    return(mean(lsamps <= log(l)))
  }
  
  ## get the estimated value of the LP curve across the grid of n values
  lpc.curve <- sapply(plot.n, get.lpc, int.med = int.med, ints.diff = ints.diff,
                      slope.med = slope.med, slopes.diff = slopes.diff, l = l)
  
  return(cbind(plot.n, lpc.curve))
  
}

## this function approximates the LP curve using Algorithm 2 under the
## predictive approach; the inputs are the same as the function find.lpc.cond().
## the only additional input is M (the number of bins used as described in Section 5)
find.lpc.pred <- function(samp0, samp1, n0, n1, l, plot.n, M = 10){
  samp0.full <- samp0
  samp1.full <- samp1
  m <- length(samp0)/M
  
  ## get a separate LP curve for each set of bins
  lpc.curve <- NULL
  for (i in 1:M){
    samp0 <- samp0.full[seq((i-1)*m + 1, i*m, 1)]
    samp1 <- samp1.full[seq((i-1)*m + 1, i*m, 1)]
    lsamp0 <- log(samp0)
    lsamp1 <- log(samp1)
    
    lsamp0.med <- median(lsamp0)
    lsamp1.med <- median(lsamp1)
    slope.med <- (lsamp1.med - lsamp0.med)/(log(n1) - log(n0))
    int.med <- lsamp0.med - slope.med*log(n0)
    
    lsamp0 <- sort(lsamp0)
    lsamp1 <- sort(lsamp1)
    
    log.abs.diff0 <- log(abs(lsamp0 - lsamp0.med))
    log.abs.diff1 <- log(abs(lsamp1 - lsamp1.med))
    slopes.diff <- (log.abs.diff1 - log.abs.diff0)/(log(n1) - log(n0))
    ints.diff <- log.abs.diff0 - slopes.diff*log(n0)
    
    get.lpc <- function(n, int.med, ints.diff, slope.med, slopes.diff, l){
      med.n <- int.med + slope.med*log(n)
      
      log.abs.diffs <- ints.diff + slopes.diff*log(n)
      
      abs.diffs <- exp(log.abs.diffs)
      diffs <- c(rep(-1, m/2), rep(1, m/2))*abs.diffs
      
      lsamps <- med.n + diffs
      
      return(mean(lsamps <= log(l)))
    }
    
    lpc.curve <- cbind(lpc.curve, sapply(plot.n, get.lpc, int.med = int.med, ints.diff = ints.diff,
                                         slope.med = slope.med, slopes.diff = slopes.diff, l = l))
  }
  
  ## average the results across bins to return the overall LP curve estimate
  lpc.curve <- rowMeans(lpc.curve)
  
  return(cbind(plot.n, lpc.curve))
  
}

## recreate the plot from Section 6.2

## load in colour palette
cbb <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

files <- c("lmed_uninf_cond", "lmed_inf_cond", "lmed_uninf_pred", "lmed_inf_pred")
titles <- c("Conditional (Diffuse Prior)", "Conditional (Informative Prior)", 
            "Predictive (Diffuse Prior)", "Predictive (Informative Prior)")
low <- c(150, 150, 100, 100)
up <- c(500, 500, 600, 600)
n0s <- c(330, 330, 380, 380)
n1s <- c(390, 390, 450, 450)
for (ii in 1:4){
  LPC <- NULL
  n_vals <- seq(low[ii], up[ii], 10)
  for (j in 1:length(n_vals)){
    n <- n_vals[j]
    temp <- read.csv(paste0(files[ii],"_n_", n, ".csv"))$V1
    LPC[j] <- mean(temp <= l)
  }
  
  if (ii < 3){
    temp.df <- find.lpc.cond(read.csv(paste0(files[ii],"_n_", n0s[ii], ".csv"))$V1,
                             read.csv(paste0(files[ii],"_n_", n1s[ii], ".csv"))$V1,
                             n0s[ii], n1s[ii], l, seq(low[ii], up[ii],1))
    p.analytical <- pnorm(seq(low[ii], up[ii],1), 330.05,  72.87) 
  } else {
    temp.df <- find.lpc.pred(read.csv(paste0(files[ii],"_n_", n0s[ii], ".csv"))$V1,
                             read.csv(paste0(files[ii],"_n_", n1s[ii], ".csv"))$V1,
                             n0s[ii], n1s[ii], l, seq(low[ii], up[ii],1))
    p.analytical <- sapply(seq(low[ii], up[ii],1), lp.pred, mu_ls = lpds[,1], sigma_ls = lpds[,2])
  }
  
  
  ## combine different LP curve estimates into one data frame
  assign(paste0("df", ii + 1, "2"), data.frame(n = c(seq(low[ii], up[ii], 10), seq(low[ii], up[ii], 1), seq(low[ii], up[ii], 1)),
                                               lc = c(LPC, p.analytical, temp.df[,2]),
                                               curve = c(rep("C_Simulation", length(seq(low[ii], up[ii], 10))),
                                                         rep("A_Theorem 1", length(seq(low[ii], up[ii], 1))),
                                                         rep("B_Algorithm 2", length(seq(low[ii], up[ii], 1))))))
  
  assign(paste0("plot", ii + 1, "2"), ggplot(get(paste0("df", ii + 1, "2")), aes(x=n)) + theme_bw() +
           geom_line(aes(y = lc, color=as.factor(curve), linetype = as.factor(curve)), 
                     alpha = 0.9, size = 1) +
           labs(title=titles[ii]) +
           labs(x= bquote(italic(n)), y= bquote('LP Curve')) +
           theme(plot.title = element_text(size=20,face="bold", hjust =  0.5,
                                           margin = margin(t = 0, 0, 5, 0))) +
           theme(axis.text=element_text(size=16),
                 axis.title=element_text(size=18)) +
           theme(legend.position="none") +
           scale_color_manual(name = " ", 
                              labels = c("Theorem 1  ", "Algorithm 2  ", "Simulation"),
                              values = c(cbb[7], cbb[3], cbb[1])) +
           scale_linetype_manual(name = " ", 
                                 labels = c("Theorem 1  ", "Algorithm 2  ", "Simulation"),
                                 values = c(4, 1, 2)) +
           theme(legend.text=element_text(size=18)) +
           theme(legend.key.size = unit(1, "cm")) +
           ylim(0,1) + 
           theme(axis.title.y = element_text(margin = margin(t = 0, r = 10, b = 0, l = 0))) +
           theme(axis.title.x = element_text(margin = margin(t = 10, r = 0, b = 0, l = 0))) +
           geom_hline(yintercept=0.8, lty = 2))
}

ii <- 4
assign(paste0("plot", ii + 1, "2.legend"), ggplot(get(paste0("df", ii + 1, "2")), aes(x=n)) + theme_bw() +
         geom_line(aes(y = lc, color=as.factor(curve), linetype = as.factor(curve)), 
                   alpha = 0.9, size = 1) +
         labs(title=titles[ii]) +
         labs(x= bquote(italic(n)), y= bquote('LP Curve')) +
         theme(plot.title = element_text(size=20,face="bold", hjust =  0.5,
                                         margin = margin(t = 0, 0, 5, 0))) +
         theme(axis.text=element_text(size=16),
               axis.title=element_text(size=18)) +
         theme(legend.position="bottom") +
         scale_color_manual(name = " ", 
                            labels = c("Theorem 1  ", "Algorithm 2  ", "Simulation"),
                            values = c(cbb[7], cbb[3], cbb[1])) +
         scale_linetype_manual(name = " ", 
                               labels = c("Theorem 1  ", "Algorithm 2  ", "Simulation"),
                               values = c(4, 1, 2)) +
         theme(legend.text=element_text(size=18)) +
         theme(legend.key.size = unit(1.25, "cm")) +
         ylim(0,1) + 
         theme(axis.title.y = element_text(margin = margin(t = 0, r = 10, b = 0, l = 0))) +
         theme(axis.title.x = element_text(margin = margin(t = 10, r = 0, b = 0, l = 0))))

## create composite plot
figp2.row1 <- plot_grid(plot22 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")), 
                        plot32 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")),
                        rel_widths = c(1, 1))
figp2.row2 <- plot_grid(plot42 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")), 
                        plot52 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")),
                        rel_widths = c(1, 1))
figp2 <- plot_grid(figp2.row1, figp2.row2, nrow = 2)

## add legend to bottom of the plot
fig_final2 <- plot_grid(figp2, ggpubr::get_legend(plot52.legend), ncol = 1, rel_heights = c(1.5, .1))

# output as .pdf file for the article
pdf(file = "Fig_Semi.pdf",   # The directory you want to save the file in
    width = 10.5, # The width of the plot in inches
    height = 6.5) # The height of the plot in inches

fig_final2

dev.off()