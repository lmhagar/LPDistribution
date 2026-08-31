## this code file is used to reproduce the results from Appendix B.1

## load necessary packages
require(foreach)
require(doParallel)
require(doSNOW)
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

## find the normal approximation to the LP distribution under the 
## conditional approach
sigma <- sqrt(2)
mu <- 5

## set criteria
alpha <- 0.05
l <- 0.6

## find parameters
mu_l <- 4*qnorm(1-alpha/2)^2*sigma^2/l^2
mu_l

sigma_l <- 4*qnorm(1-alpha/2)*sigma/(l*sqrt(2))
sigma_l

## uninformative prior
m <- 10000
n_vals <- seq(50, 130, 5)
for (j in 1:length(n_vals)){
  n <- n_vals[j]
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       y1 = rnorm(n,mu,sigma)
                       n1 = length(y1)
                       
                       # define hyperparameters
                       a1 = 2
                       b1 = 2
                       mu.1 = 0
                       lambda.1 = 1
                       
                       ## we have a conjugate prior, so the equal-tailed credible interval can be obtained analytically
                       mu.star1 = (lambda.1*mu.1 + n1*mean(y1))/(lambda.1 + n1)
                       lambda.star1  = lambda.1 + n1
                       a.star1  = a1 + n1/2
                       b.star1  = b1 + 0.5*( sum((y1 - mean(y1))^2) + lambda.1*n1*(mean(y1)-mu.1)^2/(lambda.1 + n1) )
                       
                       nu.star1 = 2*a.star1
                       omega1 = (b.star1/a.star1)/lambda.star1
                       
                       ## get the length of the CI
                       l1 <- sqrt(omega1)*(qt(1- alpha/2, 2*a.star1) - qt(alpha/2, 2*a.star1))
                       l1
                      
                     }
  
  write.csv(sim.res, paste0("set1_l_cond_uninf_n_", n, ".csv"), row.names = FALSE)   
}

## harmful prior
m <- 10000
n_vals <- seq(110, 190, 5)
for (j in 1:length(n_vals)){
  n <- n_vals[j]
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       y1 = rnorm(n,mu,sigma)
                       n1 = length(y1)
                       
                       # define hyperparameters
                       a1 = 2
                       b1 = 2
                       mu.1 = 0
                       lambda.1 = 10
                       
                       mu.star1 = (lambda.1*mu.1 + n1*mean(y1))/(lambda.1 + n1)
                       lambda.star1  = lambda.1 + n1
                       a.star1  = a1 + n1/2
                       b.star1  = b1 + 0.5*( sum((y1 - mean(y1))^2) + lambda.1*n1*(mean(y1)-mu.1)^2/(lambda.1 + n1) )
                       
                       nu.star1 = 2*a.star1
                       omega1 = (b.star1/a.star1)/lambda.star1
                       
                       l1 <- sqrt(omega1)*(qt(1- alpha/2, 2*a.star1) - qt(alpha/2, 2*a.star1))
                       l1
                       
                     }
  
  write.csv(sim.res, paste0("set2_l_cond_uninf_n_", n, ".csv"), row.names = FALSE)   
}

## repeat process with helpful prior
m <- 10000
n_vals <- seq(30, 120, 5)
for (j in 1:length(n_vals)){
  n <- n_vals[j]
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       y1 = rnorm(n,mu,sigma)
                       n1 = length(y1)
                       
                       # define hyperparameters
                       a1 = 2
                       b1 = 2
                       mu.1 = 5
                       lambda.1 = 10
                       
                       mu.star1 = (lambda.1*mu.1 + n1*mean(y1))/(lambda.1 + n1)
                       lambda.star1  = lambda.1 + n1
                       a.star1  = a1 + n1/2
                       b.star1  = b1 + 0.5*( sum((y1 - mean(y1))^2) + lambda.1*n1*(mean(y1)-mu.1)^2/(lambda.1 + n1) )
                       
                       nu.star1 = 2*a.star1
                       omega1 = (b.star1/a.star1)/lambda.star1
                       
                       l1 <- sqrt(omega1)*(qt(1- alpha/2, 2*a.star1) - qt(alpha/2, 2*a.star1))
                       l1
                       
                     }
  
  write.csv(sim.res, paste0("set3b_l_cond_uninf_n_", n, ".csv"), row.names = FALSE)   
}

## repeat process with frequentist CIs
m <- 10000
n_vals <- seq(50, 130, 5)
for (j in 1:length(n_vals)){
  n <- n_vals[j]
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       y1 = rnorm(n,mu,sigma)
                       n1 = length(y1)
                       
                       l1 <- sd(y1)*(qt(1- alpha/2, n1-1) - qt(alpha/2, n1-1))/sqrt(n)
                       l1
                       
                     }
  
  write.csv(sim.res, paste0("set4_l_cond_uninf_n_", n, ".csv"), row.names = FALSE)   
}

## use function to approximate the LP curve using Algorithm 2
## see file "01_sec6p1.R" for more detail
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

## load in colour palette
cbb <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

## create figure for the conditional approach
files <- c("1", "2", "3b", "4")
titles <- c("Diffuse Prior", "Mispecified Prior", "Correctly Specified Prior", "Frequentist")
low <- c(50, 110, 30, 50)
up <- c(130, 190, 120, 130)
n0s <- c(85, 110, 85, 85)
n1s <- c(100, 150, 55, 100)
for (ii in 1:4){
  LPC <- NULL
  n_vals <- seq(low[ii], up[ii], 5)
  for (j in 1:length(n_vals)){
    n <- n_vals[j]
    temp <- read.csv(paste0("set",files[ii],"_l_cond_uninf_n_", n, ".csv"))
    LPC[j] <- mean(temp <= l)
  }
  
  temp.df <- find.lpc.cond(read.csv(paste0("set",files[ii],"_l_cond_uninf_n_", n0s[ii], ".csv"))$V1,
                            read.csv(paste0("set",files[ii],"_l_cond_uninf_n_", n1s[ii], ".csv"))$V1,
                           n0s[ii], n1s[ii], l, seq(low[ii], up[ii],1))
  
  ## combine different LP curve estimates into one data frame
  assign(paste0("df", ii + 1, "1"), data.frame(n = c(seq(low[ii], up[ii], 5), seq(low[ii], up[ii], 1), seq(low[ii], up[ii], 1)),
                    lc = c(LPC, pnorm(seq(low[ii], up[ii],1), mu_l,  sigma_l), temp.df[,2]),
                    curve = c(rep("C_Simulation", length(seq(low[ii], up[ii], 5))),
                              rep("A_Theorem 1", length(seq(low[ii], up[ii], 1))),
                              rep("B_Algorithm 2", length(seq(low[ii], up[ii], 1))))))
  
  assign(paste0("plot", ii + 1, "1"), ggplot(get(paste0("df", ii + 1, "1")), aes(x=n)) + theme_bw() +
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
    theme(axis.title.x = element_text(margin = margin(t = 10, r = 0, b = 0, l = 0))))
}

## get legend for the plot
ii <- 4
assign(paste0("plot", ii + 1, "1.legend"), ggplot(get(paste0("df", ii + 1, "1")), aes(x=n)) + theme_bw() +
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

## update the plot range for plot3
ii <- 2
LPC <- NULL
n_vals <- seq(50, 190, 5)
for (j in 1:length(n_vals)){
  n <- n_vals[j]
  if (n < 110){
    LPC[j] <- 0
  } else {
    temp <- read.csv(paste0("set",files[ii],"_l_cond_uninf_n_", n, ".csv"))
    LPC[j] <- mean(temp <= l)
  }
  
}

temp.df <- find.lpc.cond(read.csv(paste0("set",files[ii],"_l_cond_uninf_n_", n0s[ii], ".csv"))$V1,
                         read.csv(paste0("set",files[ii],"_l_cond_uninf_n_", n1s[ii], ".csv"))$V1,
                         n0s[ii], n1s[ii], l, seq(50, 190,1))

## combine different LP curve estimates into one data frame
assign(paste0("df", ii + 1, "1"), data.frame(n = c(seq(50, 190, 5), seq(50, 190, 1), seq(50, 190, 1)),
                                             lc = c(LPC, pnorm(seq(50, 190,1), mu_l,  sigma_l), temp.df[,2]),
                                             curve = c(rep("C_Simulation", length(seq(50, 190, 5))),
                                                       rep("A_Theorem 1", length(seq(50, 190, 1))),
                                                       rep("B_Algorithm 2", length(seq(50, 190, 1))))))

assign(paste0("plot", ii + 1, "1"), ggplot(get(paste0("df", ii + 1, "1")), aes(x=n)) + theme_bw() +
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
         theme(axis.title.x = element_text(margin = margin(t = 10, r = 0, b = 0, l = 0))))

## create composite plot
figp1.row1 <- plot_grid(plot21 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")), 
                       plot31 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")) + xlim(50, 190),
                       rel_widths = c(1, 1))
figp1.row2 <- plot_grid(plot41 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")), 
                       plot51 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")),
                       rel_widths = c(1, 1))
figp1 <- plot_grid(figp1.row1, figp1.row2, nrow = 2)

## add legend to bottom of the plot
fig_final1 <- plot_grid(figp1, get_legend(plot51.legend), ncol = 1, rel_heights = c(1.5, .1))

# output as .pdf file for the article
pdf(file = "Fig_Cond.pdf",   # The directory you want to save the file in
    width = 10.5, # The width of the plot in inches
    height = 6.5) # The height of the plot in inches

fig_final1

dev.off()

## now we consider the predictive approach

## use 1000 replicates to analytically approximate the LP distribution under the predictive approach
set.seed(1)
sigs <- runif(1000, 1, 1 + 2*(sqrt(2)-1))

## set the criteria
mu <- 5

alpha <- 0.05
l <- 0.6

## get the LP distribution mean and standard deviations for each set of parameters
mu_ls <- 4*qnorm(1-alpha/2)^2*sigs^2/l^2
sigma_ls <- 4*qnorm(1-alpha/2)*sigs/(l*sqrt(2))

## save the parameters
write.csv(mu_ls, "pred_mu_ls.csv", row.names = FALSE)
write.csv(sigma_ls, "pred_sigma_ls.csv", row.names = FALSE)

## this simple function uses the mixture of normal
## distributions to approximate the LP curve
lp.pred <- function(n, mu_ls, sigma_ls){
  mean(pnorm(n, mu_ls, sigma_ls))
}

## estimate LP curve with naive simulation for uninformative prior
m <- 10000
n_valsp1 <- seq(10, 200, 10)
for (j in 1:length(n_valsp1)){
  n <- n_valsp1[j]
  sigs.temp <- sort(runif(m, 1, 1 + 2*(sqrt(2)-1)))
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       y1 = rnorm(n,mu,sigs.temp[i])
                       n1 = length(y1)
                       
                       # define hyperparameters
                       a1 = 2
                       b1 = 2
                       mu.1 = 0
                       lambda.1 = 1
                       
                       mu.star1 = (lambda.1*mu.1 + n1*mean(y1))/(lambda.1 + n1)
                       lambda.star1  = lambda.1 + n1
                       a.star1  = a1 + n1/2
                       b.star1  = b1 + 0.5*( sum((y1 - mean(y1))^2) + lambda.1*n1*(mean(y1)-mu.1)^2/(lambda.1 + n1) )
                       
                       nu.star1 = 2*a.star1
                       omega1 = (b.star1/a.star1)/lambda.star1
                       
                       l1 <- sqrt(omega1)*(qt(1- alpha/2, 2*a.star1) - qt(alpha/2, 2*a.star1))
                       l1
                       
                     }
  
  write.csv(sim.res, paste0("set1_l_pred_uninf_n_", n, ".csv"), row.names = FALSE)   
}

## repeat process for the harmful prior
m <- 10000
n_valsp2 <- seq(80, 250, 10)
for (j in 1:length(n_valsp2)){
  n <- n_valsp2[j]
  sigs.temp <- sort(runif(m, 1, 1 + 2*(sqrt(2)-1)))
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       y1 = rnorm(n,mu,sigs.temp[i])
                       n1 = length(y1)
                       
                       # define hyperparameters
                       a1 = 2
                       b1 = 2
                       mu.1 = 0
                       lambda.1 = 10
                       
                       mu.star1 = (lambda.1*mu.1 + n1*mean(y1))/(lambda.1 + n1)
                       lambda.star1  = lambda.1 + n1
                       a.star1  = a1 + n1/2
                       b.star1  = b1 + 0.5*( sum((y1 - mean(y1))^2) + lambda.1*n1*(mean(y1)-mu.1)^2/(lambda.1 + n1) )
                       
                       nu.star1 = 2*a.star1
                       omega1 = (b.star1/a.star1)/lambda.star1
                       
                       l1 <- sqrt(omega1)*(qt(1- alpha/2, 2*a.star1) - qt(alpha/2, 2*a.star1))
                       l1
                       
                     }
  
  write.csv(sim.res, paste0("set2_l_pred_uninf_n_", n, ".csv"), row.names = FALSE)   
}

## repeat process with the helpful prior
m <- 10000
n_valsp3 <- seq(10, 180, 10)
for (j in 1:length(n_valsp3)){
  n <- n_valsp3[j]
  sigs.temp <- sort(runif(m, 1, 1 + 2*(sqrt(2)-1)))
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       y1 = rnorm(n,mu,sigs.temp[i])
                       n1 = length(y1)
                       
                       # define hyperparameters
                       a1 = 2
                       b1 = 2
                       mu.1 = 5
                       lambda.1 = 10
                       
                       mu.star1 = (lambda.1*mu.1 + n1*mean(y1))/(lambda.1 + n1)
                       lambda.star1  = lambda.1 + n1
                       a.star1  = a1 + n1/2
                       b.star1  = b1 + 0.5*( sum((y1 - mean(y1))^2) + lambda.1*n1*(mean(y1)-mu.1)^2/(lambda.1 + n1) )
                       
                       nu.star1 = 2*a.star1
                       omega1 = (b.star1/a.star1)/lambda.star1
                       
                       l1 <- sqrt(omega1)*(qt(1- alpha/2, 2*a.star1) - qt(alpha/2, 2*a.star1))
                       l1
                       
                     }
  
  write.csv(sim.res, paste0("set3_l_pred_uninf_n_", n, ".csv"), row.names = FALSE)   
}

## repeat process with frequentist CIs
m <- 10000
n_valsp4 <- seq(10,170,10)
for (j in 1:length(n_vals)){
  sigs.temp <- sort(runif(m, 1, 1 + 2*(sqrt(2)-1)))
  n <- n_vals[j]
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       y1 = rnorm(n,mu,sigs.temp[i])
                       n1 = length(y1)
                       
                       l1 <- sd(y1)*(qt(1- alpha/2, n1-1) - qt(alpha/2, n1-1))/sqrt(n)
                       l1
                       
                     }
  
  write.csv(sim.res, paste0("set4_l_pred_uninf_n_", n, ".csv"), row.names = FALSE)   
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

## create figure for the predictive approach
files <- c("1", "2", "3", "4")
titles <- c("Diffuse Prior", "Mispecified Prior", "Correctly Specified Prior", "Frequentist")
low <- c(10, 80, 10, 10)
up <- c(200, 250, 180, 170)
n0s <- c(80, 120, 80, 80)
n1s <- c(140, 180, 130, 140)
for (ii in 1:4){
  LPC <- NULL
  n_vals <- seq(low[ii], up[ii], 10)
  for (j in 1:length(n_vals)){
    n <- n_vals[j]
    temp <- read.csv(paste0("set",files[ii],"_l_pred_uninf_n_", n, ".csv"))
    LPC[j] <- mean(temp <= l)
  }
  
  temp.df <- find.lpc.pred(read.csv(paste0("set",files[ii],"_l_pred_uninf_n_", n0s[ii], ".csv"))$V1,
                           read.csv(paste0("set",files[ii],"_l_pred_uninf_n_", n1s[ii], ".csv"))$V1,
                           n0s[ii], n1s[ii], l, seq(low[ii], up[ii],1))
  
  ## combine different LP curve estimates into one data frame
  assign(paste0("df", ii + 1, "2"), data.frame(n = c(seq(low[ii], up[ii], 10), seq(low[ii], up[ii], 1), seq(low[ii], up[ii], 1)),
                                               lc = c(LPC, sapply(seq(low[ii], up[ii],1), lp.pred, mu_ls = mu_ls, sigma_ls = sigma_ls), temp.df[,2]),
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
           theme(axis.title.x = element_text(margin = margin(t = 10, r = 0, b = 0, l = 0))))
}

## update the plot range for plot3
ii <- 2
LPC <- NULL
n_vals <- seq(10, 190, 10)
for (j in 1:length(n_vals)){
  n <- n_vals[j]
  if (n < 90){
    LPC[j] <- 0
  } else {
    temp <- read.csv(paste0("set",files[ii],"_l_pred_uninf_n_", n, ".csv"))
    LPC[j] <- mean(temp <= l)
  }
  
}

temp.df <- find.lpc.cond(read.csv(paste0("set",files[ii],"_l_pred_uninf_n_", n0s[ii], ".csv"))$V1,
                         read.csv(paste0("set",files[ii],"_l_pred_uninf_n_", n1s[ii], ".csv"))$V1,
                         n0s[ii], n1s[ii], l, seq(10, 190,1))

## combine different LP curve estimates into one data frame
assign(paste0("df", ii + 1, "2"), data.frame(n = c(seq(10, 190, 10), seq(10, 190, 1), seq(10, 190, 1)),
                                             lc = c(LPC, sapply(seq(10, 190, 1), lp.pred, mu_ls = mu_ls, sigma_ls = sigma_ls), temp.df[,2]),
                                             curve = c(rep("C_Simulation", length(seq(10, 190, 10))),
                                                       rep("A_Theorem 1", length(seq(10, 190, 1))),
                                                       rep("B_Algorithm 2", length(seq(10, 190, 1))))))

assign(paste0("plot", ii + 1, "2"), ggplot(get(paste0("df", ii + 1, "1")), aes(x=n)) + theme_bw() +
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
fig_final2 <- plot_grid(figp2, get_legend(plot51.legend), ncol = 1, rel_heights = c(1.5, .1))

# output as .pdf file for the article
pdf(file = "Fig_Pred.pdf",   # The directory you want to save the file in
    width = 10.5, # The width of the plot in inches
    height = 6.5) # The height of the plot in inches

fig_final2

dev.off()

## now consider scenarios where the standard deviation is the target of inference

## get normal approximation to the LP distribution
l <- 0.4
mu_l <- 2*qnorm(1-alpha/2)^2*sigma^2/l^2
mu_l

sigma_l <- 2*qnorm(1-alpha/2)*sigma/l
sigma_l

## estimate LP curve using naive simulation with equal-tailed CI
m <- 10000
n_valsp1 <- seq(50, 150, 5)
for (j in 1:length(n_valsp1)){
  n <- n_valsp1[j]
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       y1 = rnorm(n,mu, sigma)
                       n1 = length(y1)
                       
                       # define hyperparameters
                       a1 = 2
                       b1 = 2
                       mu.1 = 0
                       lambda.1 = 1
                       
                       mu.star1 = (lambda.1*mu.1 + n1*mean(y1))/(lambda.1 + n1)
                       lambda.star1  = lambda.1 + n1
                       a.star1  = a1 + n1/2
                       b.star1  = b1 + 0.5*( sum((y1 - mean(y1))^2) + lambda.1*n1*(mean(y1)-mu.1)^2/(lambda.1 + n1) )
                       
                       sig <- sqrt(1/rgamma(10000, a.star1, b.star1))
                       
                       ## helper function to optimize to find equal-tailed CI length
                       intervalLength <- function(data, base, alpha)
                       {
                         quantile(data, base + (1 - alpha)) - quantile(data, base)
                       }
                       
                       l1 <- intervalLength(data = sig, base = alpha/2, alpha = alpha)
                       l1
                       
                     }
  
  write.csv(sim.res, paste0("set1b_l_sd_uninf_n_", n, ".csv"), row.names = FALSE)   
}

## repeat process with posterior HDI
m <- 10000
n_valsp1 <- seq(50, 150, 5)
for (j in 1:length(n_valsp1)){
  n <- n_valsp1[j]
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       y1 = rnorm(n,mu, sigma)
                       n1 = length(y1)
                       
                       # define hyperparameters
                       a1 = 2
                       b1 = 2
                       mu.1 = 0
                       lambda.1 = 1
                       
                       mu.star1 = (lambda.1*mu.1 + n1*mean(y1))/(lambda.1 + n1)
                       lambda.star1  = lambda.1 + n1
                       a.star1  = a1 + n1/2
                       b.star1  = b1 + 0.5*( sum((y1 - mean(y1))^2) + lambda.1*n1*(mean(y1)-mu.1)^2/(lambda.1 + n1) )
                       
                       sig <- sqrt(1/rgamma(10000, a.star1, b.star1))
                       
                       ## helper function to optimize to find HDI length
                       intervalLength <- function(data, base, alpha)
                       {
                         quantile(data, base + (1 - alpha)) - quantile(data, base)
                       }
                       
                       optInfo <- optimize(intervalLength, c(0, alpha),
                                           data =sig, alpha = alpha)
                       l1 <- unname(optInfo$objective)
                       l1
                       
                     }
  
  write.csv(sim.res, paste0("set1_l_sd_uninf_n_", n, ".csv"), row.names = FALSE)   
}

## repeat process with frequentist chi-square test statistic
m <- 10000
n_valsp1 <- seq(50, 150, 5)
for (j in 1:length(n_valsp1)){
  n <- n_valsp1[j]
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       y1 = rnorm(n,mu, sigma)
                       n1 = length(y1)
                       
                       CI <- (n1-1)*var(y1)/qchisq(c(1-alpha/2, alpha/2), n-1)
                       
                       
                       l1 <- sqrt(CI[2]) - sqrt(CI[1])
                       l1
                       
                     }
  
  write.csv(sim.res, paste0("set4a_l_sd_uninf_n_", n, ".csv"), row.names = FALSE)   
}

## repeat process with frequentist Wald-based CIs
m <- 10000
n_valsp1 <- seq(50, 150, 5)
for (j in 1:length(n_valsp1)){
  n <- n_valsp1[j]
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       y1 = rnorm(n,mu, sigma)
                       n1 = length(y1)
                       
                       CI <- sd(y1) + c(-1,1)*qnorm(1-alpha/2)*sd(y1)/sqrt(2*n1)
                       
                       
                       c(CI[1], CI[2], CI[2]-CI[1])
                       
                     }
  
  write.csv(sim.res, paste0("set4b_l_sd_uninf_n_", n, ".csv"), row.names = FALSE)   
}

## create figure for the standard deviation
files <- c("1", "1b", "4a", "4b")
titles <- c("Diffuse Prior (Posterior HDI)", "Diffuse Prior (Equal-Tailed CI)", "Frequentist (Chi-Square CI)", "Frequentist (Wald CI)")
low <- c(50, 50, 50, 50)
up <- c(150, 150, 150, 150)
n0s <- c(95, 95, 95, 95)
n1s <- c(120, 120, 120, 120)
for (ii in 1:4){
  
  if (ii < 4){
    LPC <- NULL
    n_vals <- seq(low[ii], up[ii], 5)
    for (j in 1:length(n_vals)){
      n <- n_vals[j]
      temp <- read.csv(paste0("set",files[ii],"_l_sd_uninf_n_", n, ".csv"))
      LPC[j] <- mean(temp <= l)
    }
    
    temp.df <- find.lpc.cond(read.csv(paste0("set",files[ii],"_l_sd_uninf_n_", n0s[ii], ".csv"))$V1,
                             read.csv(paste0("set",files[ii],"_l_sd_uninf_n_", n1s[ii], ".csv"))$V1,
                             n0s[ii], n1s[ii], l, seq(low[ii], up[ii],1))
  } else {
    LPC <- NULL
    n_vals <- seq(low[ii], up[ii], 5)
    for (j in 1:length(n_vals)){
      n <- n_vals[j]
      temp <- read.csv(paste0("set",files[ii],"_l_sd_uninf_n_", n, ".csv"))$V3
      LPC[j] <- mean(temp <= l)
    }
    
    temp.df <- find.lpc.cond(read.csv(paste0("set",files[ii],"_l_sd_uninf_n_", n0s[ii], ".csv"))$V3,
                             read.csv(paste0("set",files[ii],"_l_sd_uninf_n_", n1s[ii], ".csv"))$V3,
                             n0s[ii], n1s[ii], l, seq(low[ii], up[ii],1))
  }
  
  
  ## combine different LP curve estimates into one data frame
  assign(paste0("df", ii + 1, "3"), data.frame(n = c(seq(low[ii], up[ii], 5), seq(low[ii], up[ii], 1), seq(low[ii], up[ii], 1)),
                                               lc = c(LPC, pnorm(seq(low[ii], up[ii],1), mu_l,  sigma_l), temp.df[,2]),
                                               curve = c(rep("C_Simulation", length(seq(low[ii], up[ii], 5))),
                                                         rep("A_Theorem 1", length(seq(low[ii], up[ii], 1))),
                                                         rep("B_Algorithm 2", length(seq(low[ii], up[ii], 1))))))
  
  assign(paste0("plot", ii + 1, "3"), ggplot(get(paste0("df", ii + 1, "3")), aes(x=n)) + theme_bw() +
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
           theme(axis.title.x = element_text(margin = margin(t = 10, r = 0, b = 0, l = 0))))
}

## create composite plot
figp3.row1 <- plot_grid(plot23 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")), 
                        plot33 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")),
                        rel_widths = c(1, 1))
figp3.row2 <- plot_grid(plot43 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")), 
                        plot53 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")),
                        rel_widths = c(1, 1))
figp3 <- plot_grid(figp3.row1, figp3.row2, nrow = 2)

## add legend to bottom of the plot
fig_final3 <- plot_grid(figp3, get_legend(plot51.legend), ncol = 1, rel_heights = c(1.5, .1))

# output as .pdf file for the article
pdf(file = "Fig_SD.pdf",   # The directory you want to save the file in
    width = 10.5, # The width of the plot in inches
    height = 6.5) # The height of the plot in inches

fig_final3

dev.off()