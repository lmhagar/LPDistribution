## this code file is used to reproduce the results from Appendix B.2

## load necessary packages
require(qrng)
require(foreach)
require(doParallel)
require(doSNOW)
library(survival)
require(ggplot2)
require(ggpubr)
require(cowplot)

## load the data from Nelson (2009)
toaster <- read.csv("toaster.csv")
## triple the data to fit the initial model
toaster <- rbind(toaster, toaster, toaster)

## get KM estimate of the survival curve
fit <- survfit(Surv(time, cens) ~1, data = toaster)
ff = summary(fit)

## fit a spline to the KM curve
xx = c(0, 50, ff$time, 1100, 1200, 1500)
yy = c(0, 0.01, 1 - ff$surv, 0.8, 0.9, 0.95)
fit.spline <- spline(xx, yy, n = 10)

## ensure the y-values are increasing
xxx <- c(fit.spline$x, 1600)
yyy <- c(fit.spline$y[1:9], 0.985, 1)
yyy[8] <- yyy[8] - 0.04

## save the results
write.csv(data.frame(x = xxx, y = yyy), "km_spline.csv", row.names = FALSE)

## this helper function is used to generate survival data;
## the inputs are as follows;
## n: the sample size
## fn: the inverse CDF
genData <- function(n, fn){
  uu <- runif(n)
  round(fn(uu))
}

## load in the spline
km.spline <- read.csv("km_spline.csv")
xxx <- km.spline$x
yyy <- km.spline$y

## get the inverse CDF (fff) and the inverse CDF
## for censoring (ggg)
fff <- approxfun(yyy, xxx)
ggg <- approxfun(yyy, 0.8*xxx)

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

## set up parallelization with 10000 simulation repetitions
cores=detectCores()
cl <- makeSOCKcluster(cores[1]-1)

m <- 10000
registerDoSNOW(cl)
pb <- txtProgressBar(max = m, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)

## run the simulations for heavier censoring
ns <- seq(50, 800, 50)
for (j in 1:length(ns)){
  n <- ns[j]
  
  tempFixed <- foreach(i=1:m, .combine='rbind', .packages = c("survival"),
                       .options.snow=opts, .errorhandling = "remove") %dopar% {
                         set.seed((j-1)*m + i)
                         
                         ## simulate event and censoring times
                         event.samp <- genData(n, fff)
                         cens.samp <- genData(n, ggg)

                         ## get observed times and censoring indicators 
                         time.samp <- ifelse(event.samp <= cens.samp, event.samp, cens.samp)
                         status.samp <- ifelse(event.samp <= cens.samp, 1, 0)

                         ## fit a KM curve and get the CI
                         fit.test <- survfit(Surv(time.samp, status.samp) ~1, conf.type = "log-log")
                         qq <- quantile(fit.test, 0.25)
                         res.init <- qq$upper - qq$lower
                         
                         ## if the upper limit of the CI is not finite; put a large number
                         ## only relevant for the smallest sample size
                         if (is.na(res.init)) { res.init <- 2000}
                         as.numeric(res.init)
                       }
  
  write.csv(tempFixed, paste0("km_heavy_n_", n, ".csv"), row.names = FALSE)
  
}

## run the simulations for lighter censoring
ns <- seq(50, 800, 50)
for (j in 1:length(ns)){
  n <- ns[j]
  
  tempFixed <- foreach(i=1:m, .combine='rbind', .packages = c("survival"),
                       .options.snow=opts, .errorhandling = "remove") %dopar% {
                         set.seed((j-1)*m + i + 300000)
                         
                         ## simulate event and censoring times (now same process)
                         event.samp <- genData(n, fff)
                         cens.samp <- genData(n, fff)
                         
                         ## get observed times and censoring indicators 
                         time.samp <- ifelse(event.samp <= cens.samp, event.samp, cens.samp)
                         status.samp <- ifelse(event.samp <= cens.samp, 1, 0)
                         
                         ## fit a KM curve and get the CI
                         fit.test <- survfit(Surv(time.samp, status.samp) ~1, conf.type = "log-log")
                         qq <- quantile(fit.test, 0.25)
                         res.init <- qq$upper - qq$lower
                         
                         ## if the upper limit of the CI is not finite; put a large number
                         ## only relevant for the smallest sample size
                         if (is.na(res.init)) { res.init <- 2000}
                         as.numeric(res.init)
                       }
  
  write.csv(tempFixed, paste0("km_light_n_", n, ".csv"), row.names = FALSE)
  
}

## implement the substitution to Theorem 1 to get the LP curve
ns1 <- 250
ns2 <- 400
## let's get the new Theorem 1 approximations for the conditional approach
Y_vec <- c(mean(read.csv(paste0("km_heavy_n_",ns1,".csv"))$V1[1:500]),
           mean(read.csv(paste0("km_heavy_n_",ns2,".csv"))$V1[1:500]))
Y_mat <- rbind(c(1/sqrt(ns1), 1/ns1^(0.75)),c(1/sqrt(ns2), 1/ns2^(0.75)))
A1 <- solve(Y_mat, Y_vec)[1]
C1 <- solve(Y_mat, Y_vec)[2]

D1 <- var(read.csv(paste0("km_heavy_n_",ns1,".csv"))$V1[1:500])*ns1^(1.5)

ns1 <- 250
ns2 <- 350
## let's get the new Theorem 1 approximations for the conditional approach
Y_vec <- c(mean(read.csv(paste0("km_light_n_",ns1,".csv"))$V1[1:500]),
           mean(read.csv(paste0("km_light_n_",ns2,".csv"))$V1[1:500]))
Y_mat <- rbind(c(1/sqrt(ns1), 1/ns1^(0.75)),c(1/sqrt(ns2), 1/ns2^(0.75)))
A2 <- solve(Y_mat, Y_vec)[1]
C2 <- solve(Y_mat, Y_vec)[2]

D2 <- var(read.csv(paste0("km_light_n_",ns1,".csv"))$V1[1:500])*ns1^(1.5)

Avec <- c(A1, A2)
Cvec <- c(C1, C2)
Dvec <- c(D1, D2)

## function to estimate the LP curve given A, C, D, and x (the sample size)
get.lpd.km <- function(x, A, C, D)
{pnorm(150, A/sqrt(x) + C/x^(0.75), sqrt(D)/x^(0.75), lower.tail = TRUE)}

## recreate the plot from Appendix B.2

## load in colour palette
cbb <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

files <- c("km_heavy", "km_light")
titles <- c("Heavier Censoring", "Lighter Censoring")

l <- 150
low <- c(50, 50)
up <- c(600, 600)
n0s <- c(250, 250)
n1s <- c(400, 350)
for (ii in 1:2){
  LPC <- NULL
  n_vals <- seq(low[ii], up[ii], 50)
  for (j in 1:length(n_vals)){
    n <- n_vals[j]
    temp <- read.csv(paste0(files[ii],"_n_", n, ".csv"))$V1
    LPC[j] <- mean(temp <= l)
  }
  
  temp.df <- find.lpc.cond(read.csv(paste0(files[ii],"_n_", n0s[ii], ".csv"))$V1 + rnorm(10000,0,0.25),
                           read.csv(paste0(files[ii],"_n_", n1s[ii], ".csv"))$V1 + rnorm(10000,0,0.25),
                           n0s[ii], n1s[ii], l, seq(low[ii], up[ii],1))
  p.analytical <- as.numeric(lapply(seq(low[ii], up[ii],1), get.lpd.km, A = Avec[ii], C = Cvec[ii], D = Dvec[ii])) 
  
  
  ## combine different LP curve estimates into one data frame
  assign(paste0("df", ii + 1, "2"), data.frame(n = c(seq(low[ii], up[ii], 50), seq(low[ii], up[ii], 1), seq(low[ii], up[ii], 1)),
                                               lc = c(LPC, p.analytical, temp.df[,2]),
                                               curve = c(rep("C_Simulation", length(seq(low[ii], up[ii], 50))),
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
pdf(file = "Fig_KM_Nov26.pdf",   # The directory you want to save the file in
    width = 10.5, # The width of the plot in inches
    height = 3.5) # The height of the plot in inches

fig_final2

dev.off()