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

## this function obtains an analytical approximation to the 
## LP curve under the conditional approach; the inputs are 
## described as follows:
## l: criteria for length of CI
## alpha: the credibility level of the CI
## gamma, beta, xi, rho: parameter inputs defined in paper
## sigCt: parameter sigma_x from the paper
## m: number of simulation repetitions to estimate the Fisher information
##    using quasi-Monte carlo

get.lpd <- function(l = 5, alpha = 0.01, gamma = log(log(10)/22), 
                    beta = 0.5, xi = -log(66),
                    rho = 1, sigCt = 0.25, m = 2^16){
  
  ## compute sqrt lambda for given parameter values using qMC
  get.sqrt.lambda <- function(xx){
    
    gamma <- xx[1]
    beta <- xx[2]
    
    x <- qnorm(sobol(m, 1, randomize = "digital.shift", seed = 1), 0, sigCt)
    factor <- exp(gamma + beta*x)/(exp(gamma + beta*x) + exp(xi + rho*x))
    a <- mean(factor)
    b <- mean(factor*x)
    d <- mean(factor*x^2)
    
    A <- d/(a*d - b^2)
    
    return(log(10)*exp(-gamma)*sqrt(A))
  }
  
  sqrt.lambda <- get.sqrt.lambda(c(gamma, beta))
  
  mu_l <- 4*qnorm(1-alpha/2)^2*sqrt.lambda^2/l^2
  
  ## numerically compute the derivatives required for tau
  grad.tau <- grad(get.sqrt.lambda, x = c(gamma, beta))
  
  ## get the Fisher information matrix
  x <- qnorm(sobol(m, 1, randomize = "digital.shift", seed = 1), 0, sigCt)
  factor <- exp(gamma + beta*x)/(exp(gamma + beta*x) + exp(xi + rho*x))
  a <- mean(factor)
  b <- mean(factor*x)
  d <- mean(factor*x^2)
  
  A <- d/(a*d - b^2)
  B <- -b/(a*d - b^2)
  D <- a/(a*d - b^2)
  
  iFish <- matrix(c(A, B, B, D), nrow = 2)
  
  tau <- as.numeric(t(grad.tau)%*%iFish%*%grad.tau)
  
  sigma_l <- 4*qnorm(1 - alpha/2)*sqrt(tau)/l
  
  return(c(mu_l, sigma_l))
}

## this function is used to simulate lesion resolution
## times and censoring times; n is the sample size;
## all other inputs are shared with the previous function
dat.sim <- function(n, gamma = log(log(10)/18), 
                    beta = 0.5, xi = -log(32),
                    rho = 1, sigCt = 0.25){
  
  x <- rnorm(n, 0, sigCt)
  lambdat <- exp(gamma + beta*x)
  lambdac <- exp(xi + rho*x)
  t <- rexp(n, lambdat)
  c <- rexp(n, lambdac)
  
  delta <- ifelse(t <= c, 1, 0)
  ## get observed time (called y in the paper)
  t <- pmin(t, c)
  
  return(data.frame(t = t, delta = delta, x = x))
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
n_vals <- seq(300, 550, 10)
for (j in 1:length(n_vals)){
  n <- n_vals[j]
  sim.res <- foreach(i=1:m, .packages=c('rjags', 'coda'), .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       ## simulate data
                       dat.temp <- dat.sim(n)
                       
                       ## fit jags model
                       ## initialize model
                       model.fit <- jags.model(file="jags_surv.txt",
                                               data=list(x = dat.temp$x, delta = dat.temp$delta, t = dat.temp$t,
                                                         n = length(dat.temp$x), prec_gamma = 0.01, 
                                                         C = 100000, mu_gamma = 0,
                                                         prec_beta = 0.01, zeros = rep(0, length(dat.temp$x))), 
                                               n.chains = 1, quiet = TRUE)
                       
                       ## update model and extract posterior draws
                       update(model.fit, 1000, progress.bar = "none")
                       model.samples <- coda.samples(model.fit, c("gamma"), 
                                                     n.iter=5000, thin=1)
                       q90s <- as.numeric(log(10)/exp(as.matrix(model.samples)))
                       
                       ## get length of this CI
                       ## helper function to optimize to find HDI length
                       intervalLength <- function(data, base, alpha)
                       {
                         quantile(data, base + (1 - alpha)) - quantile(data, base)
                       }
                       
                       alpha <- 0.01
                       optInfo <- optimize(intervalLength, c(0, alpha),
                                           data =q90s, alpha = alpha)
                       l1 <- unname(optInfo$objective)
                       l1
                       
                     }
  
  write.csv(sim.res, paste0("l90_uninf_cond_n_", n, ".csv"), row.names = FALSE)   
}

## repeat results for the conditional approach with an 
## informative prior
n_vals <- seq(300, 550, 10)
for (j in 1:length(n_vals)){
  n <- n_vals[j]
  sim.res <- foreach(i=1:m, .packages=c('rjags', 'coda'), .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i + 10000)
                       
                       ## simulate data
                       dat.temp <- dat.sim(n)
                       
                       ## fit jags model
                       ## initialize model
                       model.fit <- jags.model(file="jags_surv.txt",
                                               data=list(x = dat.temp$x, delta = dat.temp$delta, t = dat.temp$t,
                                                         n = length(dat.temp$x), prec_gamma = 1/0.09, 
                                                         C = 100000, mu_gamma = -2,
                                                         prec_beta = 0.01, zeros = rep(0, length(dat.temp$x))), 
                                               n.chains = 1, quiet = TRUE)
                       
                       ## update model and extract posterior draws
                       update(model.fit, 1000, progress.bar = "none")
                       model.samples <- coda.samples(model.fit, c("gamma"), 
                                                     n.iter=5000, thin=1)
                       q90s <- as.numeric(log(10)/exp(as.matrix(model.samples)))
                       
                       ## get length of this CI
                       ## helper function to optimize to find HDI length
                       intervalLength <- function(data, base, alpha)
                       {
                         quantile(data, base + (1 - alpha)) - quantile(data, base)
                       }
                       
                       alpha <- 0.01
                       optInfo <- optimize(intervalLength, c(0, alpha),
                                           data =q90s, alpha = alpha)
                       l1 <- unname(optInfo$objective)
                       l1
                       
                     }
  
  write.csv(sim.res, paste0("l90_inf_cond_n_", n, ".csv"), row.names = FALSE)   
}

## we now repeat this process for the predictive approach with diffuse priors
## set array of sample sizes
sig.all <- 0.07
n_vals <- seq(200, 650, 10)
for (j in 1:length(n_vals)){
  n <- n_vals[j]
  ## simulate the parameter values according to a design prior
  gammas.temp <- rnorm(m, log(log(10)/18), sig.all)
  betas.temp <- rnorm(m, 0.5, sig.all)
  xis.temp <- rnorm(m, -log(32), sig.all)
  rhos.temp <- rnorm(m, 1, sig.all)
  
  sim.res <- foreach(i=1:m, .packages=c('rjags', 'coda', 'qrng'), .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i + 30000)
                       
                       ## simulate data
                       dat.temp <- dat.sim(n, gamma = gammas.temp[i], beta = betas.temp[i],
                                           xi = xis.temp[i], rho = rhos.temp[i])
                       
                       ## fit jags model
                       ## initialize model
                       model.fit <- jags.model(file="jags_surv.txt",
                                               data=list(x = dat.temp$x, delta = dat.temp$delta, t = dat.temp$t,
                                                         n = length(dat.temp$x), prec_gamma = 0.01, 
                                                         C = 100000, mu_gamma = 0,
                                                         prec_beta = 0.01, zeros = rep(0, length(dat.temp$x))), 
                                               n.chains = 1, quiet = TRUE)
                       
                       ## update model and extract posterior draws
                       update(model.fit, 1000, progress.bar = "none")
                       model.samples <- coda.samples(model.fit, c("gamma"), 
                                                     n.iter=5000, thin=1)
                       q90s <- as.numeric(log(10)/exp(as.matrix(model.samples)))
                       
                       ## get length of this CI
                       ## helper function to optimize to find HDI length
                       intervalLength <- function(data, base, alpha)
                       {
                         quantile(data, base + (1 - alpha)) - quantile(data, base)
                       }
                       
                       alpha <- 0.01
                       optInfo <- optimize(intervalLength, c(0, alpha),
                                           data =q90s, alpha = alpha)
                       l1 <- unname(optInfo$objective)
                       
                       get.sqrt.lambda <- function(gamma, beta, xi, rho, sigCt = 0.25){
                         
                         x <- qnorm(sobol(m, 1, randomize = "digital.shift", seed = 1), 0, sigCt)
                         factor <- exp(gamma + beta*x)/(exp(gamma + beta*x) + exp(xi + rho*x))
                         a <- mean(factor)
                         b <- mean(factor*x)
                         d <- mean(factor*x^2)
                         
                         A <- d/(a*d - b^2)
                         
                         return(as.numeric(log(10)*exp(-gamma)*sqrt(A)))
                       }
                       
                       ## return CI length and sqrt lambda value (later used for sorting)
                       c(l1, get.sqrt.lambda(gamma = gammas.temp[i], beta = betas.temp[i],
                                             xi = xis.temp[i], rho = rhos.temp[i]))
                       
                     }
  
  ## reorder based on (sqrt) lambda values to later construct linear approximations
  sim.res <- sim.res[order(sim.res[,2]), ]
  
  write.csv(sim.res, paste0("l90_uninf_pred_n_", n, ".csv"), row.names = FALSE)   
}

## repeat with predictive approach and the informative prior
sig.all <- 0.07
n_vals <- seq(200, 650, 10)
for (j in 1:length(n_vals)){
  n <- n_vals[j]
  gammas.temp <- rnorm(m, log(log(10)/18), sig.all)
  betas.temp <- rnorm(m, 0.5, sig.all)
  xis.temp <- rnorm(m, -log(32), sig.all)
  rhos.temp <- rnorm(m, 1, sig.all)
  
  sim.res <- foreach(i=1:m, .packages=c('rjags', 'coda', 'qrng'), .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i + 40000)
                       
                       ## simulate data
                       dat.temp <- dat.sim(n, gamma = gammas.temp[i], beta = betas.temp[i],
                                           xi = xis.temp[i], rho = rhos.temp[i])
                       
                       ## fit jags model
                       ## initialize model
                       model.fit <- jags.model(file="jags_surv.txt",
                                               data=list(x = dat.temp$x, delta = dat.temp$delta, t = dat.temp$t,
                                                         n = length(dat.temp$x), prec_gamma = 1/0.09, 
                                                         C = 100000, mu_gamma = -2,
                                                         prec_beta = 0.01, zeros = rep(0, length(dat.temp$x))), 
                                               n.chains = 1, quiet = TRUE)
                       
                       ## update model and extract posterior draws
                       update(model.fit, 1000, progress.bar = "none")
                       model.samples <- coda.samples(model.fit, c("gamma"), 
                                                     n.iter=5000, thin=1)
                       q90s <- as.numeric(log(10)/exp(as.matrix(model.samples)))
                       
                       ## get length of this CI
                       ## helper function to optimize to find HDI length
                       intervalLength <- function(data, base, alpha)
                       {
                         quantile(data, base + (1 - alpha)) - quantile(data, base)
                       }
                       
                       alpha <- 0.01
                       optInfo <- optimize(intervalLength, c(0, alpha),
                                           data =q90s, alpha = alpha)
                       l1 <- unname(optInfo$objective)
                       
                       get.sqrt.lambda <- function(gamma, beta, xi, rho, sigCt = 0.25){
                         
                         x <- qnorm(sobol(m, 1, randomize = "digital.shift", seed = 1), 0, sigCt)
                         factor <- exp(gamma + beta*x)/(exp(gamma + beta*x) + exp(xi + rho*x))
                         a <- mean(factor)
                         b <- mean(factor*x)
                         d <- mean(factor*x^2)
                         
                         A <- d/(a*d - b^2)
                         
                         return(as.numeric(log(10)*exp(-gamma)*sqrt(A)))
                       }
                       
                       c(l1, get.sqrt.lambda(gamma = gammas.temp[i], beta = betas.temp[i],
                                             xi = xis.temp[i], rho = rhos.temp[i]))
                       
                     }
  
  ## reorder based on (sqrt) lambda values to later construct linear approximations
  sim.res <- sim.res[order(sim.res[,2]), ]
  
  write.csv(sim.res, paste0("l90_inf_pred_n_", n, ".csv"), row.names = FALSE)   
}

## next we obtain the analytical approximations to the LP curve

## first for the conditional approach
get.lpd(l = 5, alpha = 0.01, gamma = log(log(10)/18), 
        beta = 0.5, xi = -log(32),
        rho = 1, sigCt = 0.25, m = 2^16)
## parameters are 428.63  50.81

## now we must obtain the approximation for the predictive approach

## generate parameter values used to approximate LP curve
set.seed(1)
gammas <- rnorm(1000, log(log(10)/18), sig.all)
betas <- rnorm(1000, 0.5, sig.all)
xis <- rnorm(1000, -log(32), sig.all)
rhos <- rnorm(1000, 1, sig.all)
write.csv(data.frame(gamma = gammas, beta = betas, 
                     xi = xis, rhos = rhos), "params_pred.csv", row.names = FALSE)

lpds <- foreach(i=1:m, .packages=c('qrng', 'numDeriv'), .combine=rbind,
                   .options.snow=opts) %dopar% {
                     
                     get.lpd(5, alpha = 0.01, gamma = gammas[i],
                             beta = betas[i], xi = xis[i], rho = rhos[i])
                     
                   }

## this function is used to estimate the LP curve under the predictive
## approach given a set of parameters for the mixture distribution
lp.pred <- function(n, mu_ls, sigma_ls){
  mean(pnorm(n, mu_ls, sigma_ls))
}

## get x and y axis for LP curve
pred.ns <- seq(200, 650, 1)
pred.ps <- sapply(seq(200, 650, 1), lp.pred, 
                  mu_ls = lpds[,1], sigma_ls = lpds[,2])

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

files <- c("l90_uninf_cond", "l90_inf_cond", "l90_uninf_pred", "l90_uninf_pred")
titles <- c("Conditional (Diffuse Prior)", "Conditional (Informative Prior)", 
            "Predictive (Diffuse Prior)", "Predictive (Informative Prior)")
low <- c(300, 300, 200, 200)
up <- c(550, 550, 650, 650)
n0s <- c(430, 430, 430, 430)
n1s <- c(480, 480, 510, 510)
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
    p.analytical <- pnorm(seq(low[ii], up[ii],1), 428.63,  50.81) 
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
pdf(file = "Fig_Mpox.pdf",   # The directory you want to save the file in
    width = 10.5, # The width of the plot in inches
    height = 6.5) # The height of the plot in inches

fig_final2

dev.off()