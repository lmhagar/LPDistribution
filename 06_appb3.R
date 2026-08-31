## this code file is used to reproduce the results from Appendix B.3

## load necessary packages
library(prodlim)
library(dfoptim)
library(numDeriv)
library(survival)
library(simsurv)
library(coxed)
library(R.utils)
require(foreach)
require(doParallel)
require(doSNOW)
require(ggplot2)
require(ggpubr)
require(cowplot)

w <- 1 ## learning parameter
Tmax <- 40 # Median survival time (without censoring) is half of this
xknots <- c(0.00, 0.25, 0.50, 0.75, 1.00) ## splines for baseline hazard (data generation)
yknots <- c(0.1,0.25,0.3,0.035,0.05)
max_follow <- 30 ## maximum follow up time

prior_mu_super <- 0 ## prior distribution on beta in generalized posterior
prior_sd_super <- 10

## precompute summary statistics for logpl
## inputs are survival times (surv.time) and
## indicator of whether censored (surv.event)
precompute_logpl <- function(surv.time, surv.event) {
  
  ## reorder the data so that the earliest events come first
  ord <- order(surv.time, decreasing = TRUE)
  time  <- surv.time[ord]
  event <- surv.event[ord]
  
  r <- rle(time) ## computes runs of identical times
  ends <- cumsum(r$lengths) ## note when runs start and end
  starts <- c(1, head(ends, -1) + 1)
  
  list(ord = ord, starts = starts, ends = ends,
       event = event)
}

## faster function to compute log partial likelihood of
## a Cox model (O(nlogn) instead of O(n^2))
## pred: linear predictor in Cox model
## pre: preprocessed summary statistics
logpl_fast_precomp <- function(pred, pre) {
  eta   <- pred[pre$ord] ## extract predictors in decreasing order
  event <- pre$event
  
  max_eta <- max(eta) ## log-sum-exp stabilization (if all predictors are large/small)
  exp_eta <- exp(eta - max_eta)
  cum_risk <- cumsum(exp_eta)
  
  loglik <- 0
  
  starts <- pre$starts
  ends   <- pre$ends
  
  for (k in seq_along(starts)) {
    idx <- starts[k]:ends[k] ## get all obs at that time
    d_t <- sum(event[idx]) ## how many events at this time
    
    if (d_t > 0) {
      ## log denominator with correction
      log_denom <- log(cum_risk[starts[k]]) + max_eta
      
      loglik <- loglik + sum(eta[idx]*event[idx]) - d_t*log_denom
    }
  }
  
  loglik
}

## function to compute loss function based on faster 
## helper functions; inputs are as follows:
## beta: coefficient in partial likelihood
## d: treatment assignment
## pre: pre-processed data summaries
laplace_loss_fast <- function(beta, d, pre) {
  
  eta <- beta*d ## linear predictor
  
  log_prior <- sum(dnorm(beta, prior_mu_super, prior_sd_super, log = TRUE)) ## log-prior
  
  ## fast log partial likelihood
  logpl_val <- logpl_fast_precomp(pred = eta, pre = pre)[1]
  
  loss_fun <- -logpl_val ## self-information loss
  
  log_loss <- -w*loss_fun
  
  -(log_prior + log_loss)
}

# Function to get spline for baseline hazard (data generation)
ihaz <- smooth.spline(x=xknots, y=yknots, df=3)
ihaz_fun <- function(t){
  predict(ihaz,x = t/Tmax)$y
}

## simulate survival data for all stages; the inputs are
## all_x: treatment assignments
## ihaz_fun: function for the baseline hazard
sim_surv <- function(all_x, ihaz_fun){
  
  ## simulate data for both treatments separately
  all_data <- rep(-1, length(all_x))
  all_data[which(all_x==0)] <- sim.survdata_fast(sum(all_x == 0), Tmax, 
                                                 ihaz_fun, x = 0, beta = prior_mu)
  all_data[which(all_x==1)] <- sim.survdata_fast(sum(all_x == 1), Tmax, 
                                                 ihaz_fun, x = 1, beta = prior_mu)
  
  as.numeric(all_data)
  
}

## this is a faster alternative to sim.surv_data()
## the inputs are as follows:
## N: number of observations
## Tmax: maximum follow up time
## hazard.fun: function for baseline hazard
## x: value for trt assignment (scalar)
## beta: regression coefficient value in partial likelihood
sim.survdata_fast <- function(N, Tmax, hazard.fun, x, beta) {
  ## Compute linear predictor for all individuals
  eta <- if (x == 1) beta else 0
  
  ## Baseline hazards
  h0 <- hazard.fun(1:Tmax)
  
  ## Adjust for proportional hazards
  H <- 1 - (1 - h0)^exp(eta)
  
  ## Simulate uniform random numbers for each individual
  U <- matrix(runif(N*Tmax), nrow = N, ncol = Tmax)
  
  ## Event occurs at first time interval where U < H
  events <- U < matrix(H, nrow = N, ncol = Tmax, byrow = TRUE)
  event_time <- max.col(events, ties.method = "first")  # vectorized
  
  ## If no event occurred (all FALSE), set to Tmax
  event_time[!rowSums(events)] <- Tmax
  
  event_time
}

## set up parallelization with 10000 simulation repetitions
cores=detectCores()
cl <- makeSOCKcluster(71)

R <- 10000
registerDoSNOW(cl)
pb <- txtProgressBar(max = R, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)

prior_mu <- -0.2 ## prior for general Bayes
prior_sd <- 10
ns <- seq(100, 500, 40) ## first interim sample sizes considered
logit <- function(x){log(x) - log(1-x)}

## simulation results under the conditional approach
for (j in 1:length(ns)){
  n <- ns[j]
  
  ## simulate data for all trials
  mat_x <- matrix(round(runif(R*n)), nrow = R, ncol = n)
  mat_y <- t(apply(mat_x, 1, sim_surv, ihaz_fun = ihaz_fun))
  
  res_fin <- foreach(k=1:R, .packages=c('prodlim', 'dfoptim', 'numDeriv', 'survival',
                                        'simsurv', 'coxed', 'R.utils'), .combine=rbind,
                     .errorhandling = "remove", .options.snow=opts) %dopar% {
                       
                       all_x <- mat_x[k,]
                       all_y <- mat_y[k,]
                       
                       x <- all_x
                       y <- all_y
                       
                       current_y <- pmin(y, max_follow)
                       cen <- ifelse(y <= max_follow, 1, 0)
                       
                       ## get posterior for the final analysis (Laplace approximation)
                       pre <- precompute_logpl(surv.time = current_y+runif(length(current_y),0,1e-7), surv.event = cen)
                       
                       out_loss <- optim(par=prior_mu,fn = laplace_loss_fast, d=x,pre=pre,
                                         hessian=TRUE,method="L-BFGS-B",lower=-10,upper=10)
                       mu0_loss <- out_loss$par
                       hess_loss <- out_loss$hessian
                       sigma0_loss <- sqrt(1/hess_loss)
                       
                       ## exponentiate the endpoints of the CI
                       exp(qnorm(0.975, mu0_loss, sigma0_loss)) - exp(qnorm(0.025, mu0_loss, sigma0_loss))
                       
                     }
  
  ## record the results
  write.csv(res_fin, paste0("pl_cond_n_", n,".csv"), row.names = FALSE)
  
}  

## now consider the predictive approach
for (j in 1:length(ns)){
  n <- ns[j]
  
  ## simulate data for all trials
  mat_x <- matrix(round(runif(R*n)), nrow = R, ncol = n)
  ## the true logHR is uncertain
  betas <- sort(runif(R, -0.4, 0))
  
  res_fin <- foreach(k=1:R, .packages=c('prodlim', 'dfoptim', 'numDeriv', 'survival',
                                        'simsurv', 'coxed', 'R.utils'), .combine=rbind,
                     .errorhandling = "remove", .options.snow=opts) %dopar% {
                       
                       x <- mat_x[k,]
                       
                       y <- sim_surv_pred(x, ihaz_fun = ihaz_fun, prior_mu = betas[k])
                       
                       current_y <- pmin(y, max_follow)
                       cen <- ifelse(y <= max_follow, 1, 0)
                       
                       ## get posterior for the final analysis
                       pre <- precompute_logpl(surv.time = current_y+runif(length(current_y),0,1e-7), surv.event = cen)
                       
                       out_loss <- optim(par=prior_mu,fn = laplace_loss_fast, d=x,pre=pre,
                                         hessian=TRUE,method="L-BFGS-B",lower=-10,upper=10)
                       mu0_loss <- out_loss$par
                       hess_loss <- out_loss$hessian
                       sigma0_loss <- sqrt(1/hess_loss)
                       
                       ## exponentiate the CI
                       exp(qnorm(0.975, mu0_loss, sigma0_loss)) - exp(qnorm(0.025, mu0_loss, sigma0_loss))
                       
                     }
  
  ## record the results
  write.csv(res_fin, paste0("pl_pred_n_", n,".csv"), row.names = FALSE)
  
}  

## estimate the LP distributions for various log-HRs to get approximation via Thm 1 under predictive approach
n <- 260
tempFixed <- foreach(i=1:1000, .combine='rbind', .packages = c("copula"),
                     .options.snow=opts, .errorhandling = "remove") %dopar% {
                       
                       beta.temp <- runif(1, -0.4, 0)
                       tempp <- NULL
                       varr <- NULL
                       ## use 100 simulation repetitions per data generation process
                       for (kk in 1:100){
                         x <- round(runif(n))
                         
                         y <- sim_surv_pred(x, ihaz_fun = ihaz_fun, prior_mu = beta.temp)
                         
                         current_y <- pmin(y, max_follow)
                         cen <- ifelse(y <= max_follow, 1, 0)
                         
                         ## get posterior for the final analysis
                         pre <- precompute_logpl(surv.time = current_y+runif(length(current_y),0,1e-7), surv.event = cen)
                         
                         out_loss <- optim(par=prior_mu,fn = laplace_loss_fast, d=x,pre=pre,
                                           hessian=TRUE,method="L-BFGS-B",lower=-10,upper=10)
                         mu0_loss <- out_loss$par
                         hess_loss <- out_loss$hessian
                         sigma0_loss <- sqrt(1/hess_loss)
                         
                         ## record CI lengths
                         tempp[kk] <- exp(qnorm(0.975, mu0_loss, sigma0_loss)) - exp(qnorm(0.025, mu0_loss, sigma0_loss))
                       }
                       
                       ## use formulas from Theorem 1 to get an estimate for mu_l and sigma_l
                       mu_l.kk <- 4*qnorm(0.975)^2*mean(sqrt(n)*tempp/(2*qnorm(0.975)))^2/0.4^2
                       sigma_l.kk <- n*2*sd(tempp)/0.4
                       
                       ## return this estimate
                       c(mu_l.kk, sigma_l.kk)
                     }

write.csv(tempFixed, paste0("thm1_inf_pred_n_", n, ".csv"), row.names = FALSE)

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

## this function approximates the LP curve analytically;
## the inputs are as follows:
## n: a vector of sample sizes at which to estimate the LP curve
## mu_ls: a vector of mus for Theorem 1 corresponding to G_r
## sigma_ls: a vector of sigmas for Theorem 1 corresponding to G_r
lp.pred <- function(n, mu_ls, sigma_ls){
  mean(pnorm(n, mu_ls, sigma_ls))
}

## recreate the plot from Appendix B.3

## load in colour palette
cbb <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

files <- c("pl_cond", "pl_pred")
titles <- c("Conditional", "Predictive")

## load in analytical approximations to the LP distribution
mu_l <- 4*qnorm(0.975)^2*mean(sqrt(300)*read.csv(paste0("pl_cond_n_",300, ".csv")
                                                 )$V1[1:1000]/(2*qnorm(0.975)))^2/0.4^2
sigma_l <- 300*2*sd(read.csv(paste0("pl_cond_n_", 300, ".csv"))$V1[1:1000])/0.4

lpds <- read.csv(paste0("thm1_inf_pred_n_", 260, ".csv")) ## predictive

thm1.params <- c(mu_l, sigma_l) ## conditional

l <- 0.4
low <- c(100, 100)
up <- c(500, 500)
n0s <- c(260, 260)
n1s <- c(340, 380)
for (ii in 1:2){
  LPC <- NULL
  n_vals <- seq(low[ii], up[ii], 40)
  for (j in 1:length(n_vals)){
    n <- n_vals[j]
    temp <- read.csv(paste0(files[ii],"_n_", n, ".csv"))$V1
    LPC[j] <- mean(temp <= l)
  }
  
  if (ii < 2){
    temp.df <- find.lpc.cond(read.csv(paste0(files[ii],"_n_", n0s[ii], ".csv"))$V1,
                             read.csv(paste0(files[ii],"_n_", n1s[ii], ".csv"))$V1,
                             n0s[ii], n1s[ii], l, seq(low[ii], up[ii],1))
    p.analytical <- pnorm(seq(low[ii], up[ii],1), thm1.params[1],  thm1.params[2]) 
  } else {
    temp.df <- find.lpc.pred(read.csv(paste0(files[ii],"_n_", n0s[ii], ".csv"))$V1,
                             read.csv(paste0(files[ii],"_n_", n1s[ii], ".csv"))$V1,
                             n0s[ii], n1s[ii], l, seq(low[ii], up[ii],1))
    p.analytical <- sapply(seq(low[ii], up[ii],1), lp.pred, mu_ls = lpds[,1], sigma_ls = lpds[,2])
  }
  
  
  ## combine different LP curve estimates into one data frame
  assign(paste0("df", ii + 1, "2"), data.frame(n = c(seq(low[ii], up[ii], 40), seq(low[ii], up[ii], 1), seq(low[ii], up[ii], 1)),
                                               lc = c(LPC, p.analytical, temp.df[,2]),
                                               curve = c(rep("C_Simulation", length(seq(low[ii], up[ii], 40))),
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

ii <- 2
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

## add legend to bottom of the plot
fig_final2 <- plot_grid(figp2.row1, ggpubr::get_legend(plot32.legend), ncol = 1, rel_heights = c(0.75, .1))

# output as .pdf file for the article
pdf(file = "Fig_PL_Final.pdf",   # The directory you want to save the file in
    width = 10.5, # The width of the plot in inches
    height = 3.5) # The height of the plot in inches

fig_final2

dev.off()