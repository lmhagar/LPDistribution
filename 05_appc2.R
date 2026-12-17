## this code file is used to reproduce the results from Appendix C.2

## load necessary packages
require(foreach)
require(doParallel)
require(doSNOW)
require(geepack)
require(MASS)
require(ggplot2)
require(ggpubr)
require(cowplot)

expit <- function(x){1/(1 + exp(-x))}
logit <- function(x){log(x) - log(1-x)}

## set up parallelization
cores=detectCores()
cl <- makeSOCKcluster(cores[1]-1)

m <- 10000
registerDoSNOW(cl)
pb <- txtProgressBar(max = m, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)

## this function generates data with a Poisson mean model, overdispersion, and
## potential latent correlation; the inputs are described below
## n: sample size (both groups combined)
## c: the number of observations per cluster
## beta: the regression coefficients for the Poisson mean model
## trt_prob: the probability of being assigned to the new treatment
## nb_size: overdispersion parameter for count data
## corr_struct: latent correlation structure (independent, exchangeable, ar1, or unstructured)
## corr_param: parameter(s) for correlation structure
## diagnostics: boolean to check induced marginal dependence structure and overdispersion
gen_cluster <- function(n, c = 5, beta = c(1.42, 0, -0.1, 0), trt_prob = 0.5, nb_size = 15, 
                        corr_struct = "independent", corr_param = 0.2,
                        diagnostics = FALSE){
  
  ## generate covariates
  id <- rep(1:n, each = c)
  x1 <- rep(rbinom(n, 1, trt_prob), each = c)
  x2 <- rep(c(0, 1, 1, 1, 1), n)
  x1x2 <- x1*x2
  t <- rep(c(8, 2, 2, 2, 2), n)
  
  ## create the marginal mean for each observation
  eta <- beta[1] + beta[2]*x1 + beta[3]*x2 + beta[4]*x1*x2
  mu_vec <- as.numeric(t*exp(eta))
  
  ## helper function to create correlation matrix
  make_R <- function(c, struct, param, distances = NULL) {
    if (struct == "independent"){
      return(diag(c))
    }
    else if (struct == "exchangeable") {
      rho <- param
      R <- matrix(rho, nrow = c, ncol = c)
      diag(R) <- 1
      return(R)
    }
    else if (struct == "ar1") {
      rho <- param
      idx <- 1:c
      R <- outer(idx, idx, function(i,j) rho^(abs(i-j)))
      return(R)
    }
    else if (struct == "unstructured") {
      R <- diag(c)
      R[lower.tri(R)] <- param
      R[upper.tri(R)] <- t(R)[upper.tri(R)]
      return(R)
    }
  }
  
  ## generate vectors for response and copula models
  Y <- numeric(n*c)
  Lambda <- numeric(n*c)
  Uvals <- numeric(n*c)
  R <- make_R(c, corr_struct, corr_param)
  for (i in 1:n) {
    idx <- ((i-1)*c + 1):(i*c)
    mu_block <- mu_vec[idx]
    ## draw multivariate normal with mean 0 and covariance R
    Z <- MASS::mvrnorm(1, mu = rep(0, c), Sigma = R)
    U <- pnorm(Z)  ## convert to Gaussian copula
    ## transform to NB marginal via the quantile function
    Ys <- qnbinom(U, size = nb_size, mu = mu_block)
    Y[idx] <- Ys
    Lambda[idx] <- mu_block
    Uvals[idx] <- U
  }
  
  ## create data frame
  df <- data.frame(id = id, x1 = x1, x2 = x2, x1x2 = x1x2, t = t, mu = mu_vec, y = Y)
  
  ## if diagnostics is TRUE, return information to calibrate parameters
  if (diagnostics){
    ## empirical overdispersion
    emp_mean <- mean(df$y)
    emp_var  <- var(df$y)
    emp_phi  <- emp_var/emp_mean
    
    ## construct wide cluster-by-position matrix
    Ymat <- matrix(df$y, nrow = n, ncol = c, byrow = TRUE)
    
    ## variable-by-variable correlation (across clusters)
    cm <- cor(Ymat)
    emp_within_rho <- mean(cm[lower.tri(cm)]) ## average correlation across pairwise components
    
    ## return empirical dispersion summaries
    return(list(emp_mean = emp_mean, emp_var = emp_var, emp_phi = emp_phi,
                cm = cm, emp_within_rho = emp_within_rho))
  }
  
  ## return data frame
  if (diagnostics == FALSE){
    return(df)
  }
  
}

## define sample sizes for naive approach
ns <- seq(20, 110, 5)

## simulations for latent independence structure
for (j in 1:length(ns)){
  n <- ns[j]
  
  sim.res <- foreach(k=1:10000, .combine=rbind, .packages=c('geepack', 'MASS'),
                     .options.snow=opts) %dopar% {
                       
                       set.seed(m*(j-1) + k)
                       
                       ## generate data
                       temp.dat <- gen_cluster(n)
                       
                       fit <- geese(y~x1*x2+offset(log(t)), id=id, corstr="independence",
                                    family="poisson", data=temp.dat)
                       
                       ## p-values for each one-sided hypothesis
                       eff.temp <- as.numeric(fit$beta[4])
                       se.temp <- sqrt(fit$vbeta[4,4])
                       
                       exp(qnorm(0.975, eff.temp, se.temp)) - exp(qnorm(0.025, eff.temp, se.temp))
                       
                     }
  
  ## save results as a .csv file
  write.csv(sim.res, paste0("gee_ind_n_", n, ".csv"), row.names = FALSE)
}

## simulations for latent exchangeable structure
for (j in 1:length(ns)){
  n <- ns[j]
  
  sim.res <- foreach(k=1:10000, .combine=rbind, .packages=c('geepack', 'MASS'),
                     .options.snow=opts) %dopar% {
                       
                       set.seed(m*(j-1) + k + 130000)
                       
                       ## generate data
                       temp.dat <- gen_cluster(n, corr_struct = "exchangeable",
                                               corr_param = 0.25)
                       
                       fit <- geese(y~x1*x2+offset(log(t)), id=id, corstr="independence",
                                    family="poisson", data=temp.dat)
                       
                       ## p-values for each one-sided hypothesis
                       eff.temp <- as.numeric(fit$beta[4])
                       se.temp <- sqrt(fit$vbeta[4,4])
                       
                       exp(qnorm(0.975, eff.temp, se.temp)) - exp(qnorm(0.025, eff.temp, se.temp))
                       
                     }
  
  ## save results as a .csv file
  write.csv(sim.res, paste0("gee_exc_n_", n, ".csv"), row.names = FALSE)
}

## simulations for latent AR(1) structure
for (j in 1:length(ns)){
  n <- ns[j]
  
  sim.res <- foreach(k=1:10000, .combine=rbind, .packages=c('geepack', 'MASS'),
                     .options.snow=opts) %dopar% {
                       
                       set.seed(m*(j-1) + k + 260000)
                       
                       ## generate data
                       temp.dat <- gen_cluster(n, corr_struct = "ar1",
                                               corr_param = 0.5)
                       
                       fit <- geese(y~x1*x2+offset(log(t)), id=id, corstr="independence",
                                    family="poisson", data=temp.dat)
                       
                       ## p-values for each one-sided hypothesis
                       eff.temp <- as.numeric(fit$beta[4])
                       se.temp <- sqrt(fit$vbeta[4,4])
                       
                       exp(qnorm(0.975, eff.temp, se.temp)) - exp(qnorm(0.025, eff.temp, se.temp))
                       
                     }
  
  ## save results as a .csv file
  write.csv(sim.res, paste0("gee_ar1_n_", n, ".csv"), row.names = FALSE)
}

## simulations for latent unstructured correlation
for (j in 1:length(ns)){
  n <- ns[j]
  
  sim.res <- foreach(k=1:10000, .combine=rbind, .packages=c('geepack', 'MASS'),
                     .options.snow=opts) %dopar% {
                       
                       set.seed(m*(j-1) + k + 390000)
                       
                       ## generate data
                       temp.dat <- gen_cluster(n, corr_struct = "unstructured",
                                               corr_param = c(0.05, 0.05, 0.05, 0.05, 0.3, 0.2, 0.1, 0.3,0.2,0.3))
                       
                       fit <- geese(y~x1*x2+offset(log(t)), id=id, corstr="independence",
                                    family="poisson", data=temp.dat)
                       
                       ## p-values for each one-sided hypothesis
                       eff.temp <- as.numeric(fit$beta[4])
                       se.temp <- sqrt(fit$vbeta[4,4])
                       
                       exp(qnorm(0.975, eff.temp, se.temp)) - exp(qnorm(0.025, eff.temp, se.temp))
                       
                     }
  
  ## save results as a .csv file
  write.csv(sim.res, paste0("gee_uns_n_", n, ".csv"), row.names = FALSE)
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

## produce the figure in Appendix B.2

## load in colour palette
cbb <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

files <- c("gee_ind", "gee_exc", "gee_ar1", "gee_uns")
titles <- c("Independence", "Exchangeable", 
            "AR(1)", "Unstructured")

## load in analytical approximations to the LP distribution
mu_l <- 4*qnorm(0.975)^2*mean(sqrt(55)*read.csv(paste0("gee_ind_n_", 55, ".csv")
                                                )$V1[1:1000]/(2*qnorm(0.975)))^2/0.4^2
sigma_l <- 55*2*sd(read.csv(paste0("gee_ind_n_", 55, ".csv"))$V1[1:1000])/0.4

mu_l2 <- 4*qnorm(0.975)^2*mean(sqrt(50)*read.csv(paste0("gee_exc_n_", 50, ".csv")
                                                 )$V1[1:1000]/(2*qnorm(0.975)))^2/0.4^2
sigma_l2 <- 50*2*sd(read.csv(paste0("gee_exc_n_", 50, ".csv"))$V1[1:1000])/0.4

mu_l3 <- 4*qnorm(0.975)^2*mean(sqrt(50)*read.csv(paste0("gee_ar1_n_", 50, ".csv")
                                                 )$V1[1:1000]/(2*qnorm(0.975)))^2/0.4^2
sigma_l3 <- 50*2*sd(read.csv(paste0("gee_ar1_n_", 50, ".csv"))$V1[1:1000])/0.4

mu_l4 <- 4*qnorm(0.975)^2*mean(sqrt(55)*read.csv(paste0("gee_uns_n_", 55, ".csv")
                                                 )$V1[1:1000]/(2*qnorm(0.975)))^2/0.4^2
sigma_l4 <- 55*2*sd(read.csv(paste0("gee_uns_n_", 55, ".csv"))$V1[1:1000])/0.4

thm1.params <- rbind(c(mu_l, sigma_l), c(mu_l2, sigma_l2),
                     c(mu_l3, sigma_l3), c(mu_l4, sigma_l4))

l <- 0.4
low <- c(20, 20, 20, 20)
up <- c(110, 110, 110, 110)
n0s <- c(50, 50, 50, 55)
n1s <- c(65, 60, 60, 65)
for (ii in 1:4){
  LPC <- NULL
  n_vals <- seq(low[ii], up[ii], 5)
  for (j in 1:length(n_vals)){
    n <- n_vals[j]
    temp <- read.csv(paste0(files[ii],"_n_", n, ".csv"))$V1
    LPC[j] <- mean(temp <= l)
  }
  
  temp.df <- find.lpc.cond(read.csv(paste0(files[ii],"_n_", n0s[ii], ".csv"))$V1,
                          read.csv(paste0(files[ii],"_n_", n1s[ii], ".csv"))$V1,
                          n0s[ii], n1s[ii], l, seq(low[ii], up[ii],1))
  p.analytical <- pnorm(seq(low[ii], up[ii],1), thm1.params[ii,1],  thm1.params[ii,2]) 
  
  ## combine different LP curve estimates into one data frame
  assign(paste0("df", ii + 1, "2"), data.frame(n = c(seq(low[ii], up[ii], 5), seq(low[ii], up[ii], 1), seq(low[ii], up[ii], 1)),
                                               lc = c(LPC, p.analytical, temp.df[,2]),
                                               curve = c(rep("C_Simulation", length(seq(low[ii], up[ii], 5))),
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
           geom_hline(yintercept=0.9, lty = 2))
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
pdf(file = "Fig_GEE_Final.pdf",   # The directory you want to save the file in
    width = 10.5, # The width of the plot in inches
    height = 6.5) # The height of the plot in inches

fig_final2

dev.off()