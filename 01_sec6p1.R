## this code file is used to reproduce the results from Section 6.1

## load necessary packages
require(foreach)
require(doParallel)
require(doSNOW)
require(numDeriv)
require(ggplot2)
require(ggpubr)
require(cowplot)

expit <- function(x){1/(1 + exp(-x))}
logit <- function(x){log(x) - log(1-x)}

cores=detectCores()
cl <- makeSOCKcluster(cores[1]-1)

homosced.prob.agree <- function(n, r, delta, param = NULL, data1 = NULL, data2 = NULL){
  ## This function conducts the probability of agreement analysis for the 
  ## comparison of two homoscedastic measurement systems. It does this for 
  ## either passed data, or generated data.
  
  ## Sample call: prob.agree(n = 100, r = 5, delta = 0.5, param = c(10, 2, 0.1, 0.2, 0, 1), data1 = NULL, data2 = NULL)
  
  ## Inputs:
  # n = the number of parts/subjects being measured by each system
  # r = the number of replicate measurements made on each part/subject by each system
  # delta = the the maximum allowable difference between measurement by two systems
  # param = c(mu, sp, s1, s2, alpha, beta)
  #   mu = average part size
  #   sp = SD of true part dimensions
  #   s1 = SD of measurement error in MS1
  #   s2 = SD of measurement error in MS2
  #   alpha = fixed bias of MS2 relative to MS1
  #   beta = proportional bias of MS2 relative to MS1
  # data1 = a column vector of measurements made by MS1 ordered by part/subject
  # data2 = a column vector of measurements made by MS2 ordered by part/subject
  
  # Make sure the correct inputs are inputted
  if(is.null(n) == TRUE){
    print("You must enter the number of parts, n.")
  }else if(is.null(r) == TRUE){
    print("You must enter the number of replicate measurements, r.")
  }else if(is.null(delta) == TRUE){
    print("You must define the practically acceptable difference by inputting delta.")
  }else if(is.null(param) == TRUE & is.null(data1) == TRUE & is.null(data2) == TRUE){
    print("You must either pass in data, or parameters to generate data.")
  }else if(is.null(param) == FALSE & is.null(data1) == FALSE & is.null(data2) == FALSE){
    print("You must either pass in data, or parameters to generate data. Not both.")
  }else if(is.null(data1) == TRUE & is.null(data2) == FALSE){
    print("You must enter data for both measurement systems.")
  }else if(is.null(data1) == FALSE & is.null(data2) == TRUE){
    print("You must enter data for both measurement systems.")
  }else{ 
    # Function inputs are correct, therefore we can proceed
    if(is.null(param) == TRUE){
      # Data has been passed in (because param = NULL)
      Y1 <- data1
      Y2 <- data2
    }else if(is.null(param) == FALSE){
      # Data needs to be generated (because data1 & data2 = NULL)
      mu <- param[1]
      sp <- param[2]
      s1 <- param[3]
      s2 <- param[4]
      alpha <- param[5]
      beta <- param[6]
      Y1 <- NULL
      Y2 <- NULL
      for(i in 1:n){
        # Working with just part i
        Pi <- rnorm(1, mean = mu, sd = sp) # true part values
        M1 <- rnorm(r, mean = 0, sd = s1) # MS1 error term
        M2 <- rnorm(r, mean = 0, sd = s2) # MS2 error term
        Yi1 <- Pi + M1 # observed data for MS1's part i measurements
        Yi2 <- alpha + beta*Pi + M2 # observed data for MS1's part i measurements
        Y1 <- c(Y1, Yi1)
        Y2 <- c(Y2, Yi2)
      }
    }
    
    # Get initial guesses for parameters (needed for likelihood maximization)
    muinit <- mean(c(Y1,Y2)) # overall mean for both MS observations
    alphainit <- mean(Y2) - mean(Y1)
    betainit <- 1;
    Y1mat <- matrix(Y1, nrow = r, ncol = n, byrow = T) # matrix whose columns represent parts, and rows are repeated measurements on those parts (MS1)
    Y2mat <- matrix(Y2, nrow = r, ncol = n, byrow = T) # matrix whose columns represent parts, and rows are repeated measurements on those parts (MS2)
    s1init <- sqrt(mean(var(Y1mat))) # repeatability for MS1 (pooled across parts)
    s2init <- sqrt(mean(var(Y2mat))) # repeatability for MS2 (pooled across parts)
    spinit <- mean(c(sqrt(var(Y1) - s1init^2), sqrt(var(Y2) - s2init^2)))
    
    # Saving initial parameters in matrix
    init.param <- t(as.matrix(c(muinit,alphainit,betainit,spinit,s1init,s2init)))
    
    # Maximize the Likelihood
    options(warn = -1)
    
    maximize <- optim(init.param, fn = homosced.log.likelihood, gr = homosced.gradient, n, r, Y1, Y2, method = "Nelder-Mead")
    
    # Get MLEs and standard errors 
    param.hat <- as.matrix(t(maximize$par)) # save parameters estimates in matrix
    muhat <- param.hat[1]
    alphahat <- param.hat[2]
    betahat <- param.hat[3]
    sphat <- param.hat[4]
    s1hat <- param.hat[5]
    s2hat <- param.hat[6]
    
    #Get Inverse of Fisher Information to get Assymptotic Variances
    inverseI <- solve(homosced.fisher.info(param.hat, n, r)) 
    
    # Square root of diagonal of Inverse Fisher information matrix: find Standard Errors
    standard.errors <- as.matrix(sqrt(diag(inverseI)))  
  }
  # Order of return: (mu, alpha, beta, sp, s1, s2)
  return(list("Estimates" = param.hat, "St.Errors" = standard.errors, "inverseI" = inverseI, "Analysis" = "Homoscedastic"))
}

homosced.log.likelihood <- function(param, n, r, Y1, Y2){
  # Calculate the sums of squares needed for the log-likelihood function
  # Manipulate data vector to ease calculation of SSs
  mu <- param[1]
  alpha <- param[2]
  beta <- param[3]
  sp <- param[4]
  s1 <- param[5]
  s2 <- param[6]
  mu1 <- mu*rep(1,n*r) # mean vector for system 1   
  mu2 <- (alpha+beta*mu)*rep(1,n*r) # mean vector for system 1   
  Y1res <- Y1 - mu1 # residual vector for system 1   
  Y2res <- Y2 - mu2 # residual vector for system 2
  #A:
  A <- sum(Y1res^2)
  #B:
  Y1resmat <- matrix(Y1res, nrow = n, ncol = r, byrow = T) # matrix rows represent parts and columns represent repeated measurements (system 1)
  temp1 <- rowSums(Y1resmat) 
  temp1 <- temp1^2
  B <- sum(temp1)
  #C:
  C <- sum(Y2res^2)
  #D:
  Y2resmat <- data.matrix(matrix(Y2res, nrow = n, ncol = r, byrow = T)) # matrix rows represent parts and columns represent repeated measurements (system 2)
  temp2 <- rowSums(Y2resmat)
  temp2 <- temp2^2
  D <- sum(temp2)
  #E:
  E <- t(rowSums(Y1resmat)) %*% rowSums(Y2resmat)
  # E <- as.numeric(t(Y1res) %*% Y2res)
  
  # The log-likelihood function:
  l <- -r * n * log(2 * pi) - r * n * (log(s1) + log(s2)) - 0.5e0 * n * log1p(r * sp ^ 2 * (0.1e1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) - 0.5e0 / s1 ^ 2 * A + 0.5e0 * sp ^ 2 / (1 + r * sp ^ 2 * (0.1e1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) / s1 ^ 4 * B - 0.5e0 / s2 ^ 2 * C + 0.5e0 * sp ^ 2 / (1 + r * sp ^ 2 * (0.1e1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s2 ^ 4 * D + sp ^ 2 / (1 + r * sp ^ 2 * (0.1e1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 2 * E
  return(-l)
}

homosced.gradient <- function(param, n, r, Y1, Y2){
  # Calculate the sums of squares needed for the gradients
  # Manipulate data vector to ease calculation of SSs
  mu <- param[1]
  alpha <- param[2]
  beta <- param[3]
  sp <- param[4]
  s1 <- param[5]
  s2 <- param[6]
  mu1 <- mu*rep(1,n*r) # mean vector for system 1   
  mu2 <- (alpha+beta*mu)*rep(1,n*r) # mean vector for system 1   
  Y1res <- Y1 - mu1 # residual vector for system 1   
  Y2res <- Y2 - mu2 # residual vector for system 2
  #A:
  A <- sum(Y1res^2)
  #B:
  Y1resmat <- matrix(Y1res, nrow = n, ncol = r, byrow = T) # matrix rows represent parts and columns represent repeated measurements (system 1)
  temp1 <- rowSums(Y1resmat) 
  temp1 <- temp1^2
  B <- sum(temp1)
  #C:
  C <- sum(Y2res^2)
  #D:
  Y2resmat <- data.matrix(matrix(Y2res, nrow = n, ncol = r, byrow = T)) # matrix rows represent parts and columns represent repeated measurements (system 2)
  temp2 <- rowSums(Y2resmat)
  temp2 <- temp2^2
  D <- sum(temp2)
  #E:
  E <- t(rowSums(Y1resmat)) %*% rowSums(Y2resmat)
  #F:
  F <- sum(Y1res)
  #G:
  G <- sum(Y2res)
  
  # The gradients:
  g <- matrix(0, nrow = 6, ncol = 1)
  # Derivative with respect to mu:
  g[1] <- (1 / s1 ^ 2 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) / s1 ^ 4 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s1 ^ 2 / s2 ^ 2) * F + (beta / s2 ^ 2 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 3 / s2 ^ 4 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 2) * G
  # Derivative with respect to alpha:
  g[2] <- -r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 2 * F + (1 / s2 ^ 2 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s2 ^ 4) * G
  # Derivative with respect to beta:
  g[3] <- -n * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s2 ^ 2 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta * mu / s1 ^ 2 / s2 ^ 2 * F - r * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s2 ^ 2 / s1 ^ 4 * B + (mu / s2 ^ 2 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 * mu / s2 ^ 4) * G + (-2 * r * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s2 ^ 2 + 2 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta) * D / s2 ^ 4 / 2 + (-2 * r * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 2 + sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2))) * E / s1 ^ 2 / s2 ^ 2
  # Derivative with respect to sp:
  g[4] <- -0.10e1 * n * r * sp * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) + 0.10e1 * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) / s1 ^ 4 * B - 0.10e1 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 4 * B * r * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + 0.10e1 * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s2 ^ 4 * D - 0.10e1 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 4 * D * r * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + 2 * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 2 * E - 2 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s1 ^ 2 / s2 ^ 2 * E * r * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)
  # Derivative with respect to s1:
  g[5] <- -r * n / s1 + 0.10e1 * n * r * sp ^ 2 / s1 ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) + 0.10e1 / s1 ^ 3 * A + 0.10e1 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 7 * B * r - 0.20e1 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) / s1 ^ 5 * B + 0.10e1 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 4 * D * r / s1 ^ 3 + 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s1 ^ 5 / s2 ^ 2 * E * r - 2 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 3 / s2 ^ 2 * E
  # Derivative with respect to s2:
  g[6] <- -r * n / s2 + 0.10e1 * n * r * sp ^ 2 * beta ^ 2 / s2 ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) + 0.10e1 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 4 * B * r * beta ^ 2 / s2 ^ 3 + 0.10e1 / s2 ^ 3 * C + 0.10e1 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 4 / s2 ^ 7 * D * r - 0.20e1 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s2 ^ 5 * D + 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s1 ^ 2 / s2 ^ 5 * E * r - 2 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 3 * E
  return(-g)
}

homosced.fisher.info <- function(param, n, r){
  # Calculate the Fisher Information Matrix associated with the 6 parameters
  # Expected values of the various sums of squares
  mu <- param[1]
  alpha <- param[2]
  beta <- param[3]
  sp <- param[4]
  s1 <- param[5]
  s2 <- param[6]
  A <- n*r*(sp^2+s1^2)
  B <- n*r*(r*sp^2+s1^2)
  C <- n*r*((beta^2)*(sp^2)+s2^2)
  D <- n*r*(r*(beta^2)*(sp^2)+s2^2)
  E <- n*(r^2)*beta*sp^2
  F <- 0;
  G <- 0;
  
  # Second partial derivatives
  dldmu2 <- -r * n * (1 / s1 ^ 2 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) / s1 ^ 4 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s1 ^ 2 / s2 ^ 2) - r * n * beta * (beta / s2 ^ 2 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 3 / s2 ^ 4 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 2)
  dldmualpha <- -r * n * (beta / s2 ^ 2 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 3 / s2 ^ 4 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 2)
  dldmubeta <- (2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s2 ^ 2 / s1 ^ 4 - (-2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s2 ^ 2 + 2 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta) / s1 ^ 2 / s2 ^ 2) * F + (1 / s2 ^ 2 - (-2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 4 / s2 ^ 2 + 3 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2) / s2 ^ 4 - (-2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 2 + r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2))) / s1 ^ 2 / s2 ^ 2) * G - r * n * mu * (beta / s2 ^ 2 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 3 / s2 ^ 4 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 2)
  dldmusp <- (-2 * r * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) / s1 ^ 4 + 2 * r ^ 2 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 4 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) - 2 * r * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s1 ^ 2 / s2 ^ 2 + 2 * r ^ 2 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s1 ^ 2 / s2 ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * F + (-2 * r * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 3 / s2 ^ 4 + 2 * r ^ 2 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s2 ^ 4 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) - 2 * r * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 2 + 2 * r ^ 2 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s1 ^ 2 / s2 ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * G
  dldmus1 <- (-2 / s1 ^ 3 - 2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 7 + 4 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) / s1 ^ 5 - 2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s1 ^ 5 / s2 ^ 2 + 2 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s1 ^ 3 / s2 ^ 2) * F + (-2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s2 ^ 4 / s1 ^ 3 - 2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s1 ^ 5 / s2 ^ 2 + 2 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 3 / s2 ^ 2) * G
  dldmus2 <- (-2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 4 * beta ^ 2 / s2 ^ 3 - 2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 4 / s1 ^ 2 / s2 ^ 5 + 2 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s1 ^ 2 / s2 ^ 3) * F + (-2 * beta / s2 ^ 3 - 2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 5 / s2 ^ 7 + 4 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 3 / s2 ^ 5 - 2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s1 ^ 2 / s2 ^ 5 + 2 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 3) * G
  dldalpha2 <- -r * n * (1 / s2 ^ 2 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s2 ^ 4)
  dldalphabeta <- -(-2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 2 + r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2))) * F / s1 ^ 2 / s2 ^ 2 - (-2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s2 ^ 2 + 2 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta) * G / s2 ^ 4 - r * n * mu * (1 / s2 ^ 2 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s2 ^ 4)
  dldalphasp <- -2 * r * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 2 * F + 2 * r ^ 2 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s1 ^ 2 / s2 ^ 2 * F * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + (-2 * r * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s2 ^ 4 + 2 * r ^ 2 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 4 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * G
  dldalphas1 <- -2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s1 ^ 5 / s2 ^ 2 * F + 2 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 3 / s2 ^ 2 * F - 2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 4 / s1 ^ 3 * G
  dldalphas2 <- -2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s1 ^ 2 / s2 ^ 5 * F + 2 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 3 * F + (-2 / s2 ^ 3 - 2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 4 / s2 ^ 7 + 4 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s2 ^ 5) * G
  dldbeta2 <- 2 * n * r ^ 2 * sp ^ 4 * beta ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s2 ^ 4 - n * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) / s2 ^ 2 + 2 * r ^ 2 * sp ^ 4 * beta ^ 2 * mu * F / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 2 / s2 ^ 4 - r * sp ^ 2 * mu * F / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) / s1 ^ 2 / s2 ^ 2 + 4 * r ^ 2 * sp ^ 6 * beta ^ 2 * B / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 / s2 ^ 4 / s1 ^ 4 - r * sp ^ 4 * B / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s2 ^ 2 / s1 ^ 4 + (2 * r ^ 2 * sp ^ 4 * beta ^ 3 * mu / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s2 ^ 6 - 2 * r * sp ^ 2 * beta * mu / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) / s2 ^ 4) * G - n * r * mu * (mu / s2 ^ 2 - r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 * mu / s2 ^ 4) + (8 * r ^ 2 * sp ^ 6 * beta ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 / s2 ^ 4 - 10 * r * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 2 + 2 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2))) * D / s2 ^ 4 / 2 - r * mu * (-2 * r * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s2 ^ 2 + 2 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta) * G / s2 ^ 4 + (8 * r ^ 2 * sp ^ 6 * beta ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 / s2 ^ 4 - 6 * r * sp ^ 4 * beta / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s2 ^ 2) * E / s1 ^ 2 / s2 ^ 2 - r * mu * (-2 * r * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 2 + sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2))) * F / s1 ^ 2 / s2 ^ 2
  dldbetasp <- -2 * n * r * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s2 ^ 2 + 2 * n * r ^ 2 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s2 ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) - 2 * r * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta * mu / s1 ^ 2 / s2 ^ 2 * F + 2 * r ^ 2 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta * mu / s1 ^ 2 / s2 ^ 2 * F * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) - 4 * r * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s2 ^ 2 / s1 ^ 4 * B + 4 * r ^ 2 * sp ^ 5 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta / s2 ^ 2 / s1 ^ 4 * B * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + (-2 * r * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 * mu / s2 ^ 4 + 2 * r ^ 2 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 * mu / s2 ^ 4 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * G + (-8 * r * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s2 ^ 2 + 8 * r ^ 2 * sp ^ 5 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 3 / s2 ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + 4 * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta - 4 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta * r * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * D / s2 ^ 4 / 2 + (-8 * r * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 2 + 8 * r ^ 2 * sp ^ 5 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 2 / s2 ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + 2 * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) - 2 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * r * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * E / s1 ^ 2 / s2 ^ 2
  dldbetas1 <- -2 * n * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s2 ^ 2 / s1 ^ 3 - 2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta * mu / s1 ^ 5 / s2 ^ 2 * F + 2 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta * mu / s1 ^ 3 / s2 ^ 2 * F - 4 * r ^ 2 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta / s2 ^ 2 / s1 ^ 7 * B + 4 * r * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s2 ^ 2 / s1 ^ 5 * B - 2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 * mu / s2 ^ 4 / s1 ^ 3 * G + (-8 * r ^ 2 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 3 / s2 ^ 2 / s1 ^ 3 + 4 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta * r / s1 ^ 3) * D / s2 ^ 4 / 2 + (-8 * r ^ 2 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 2 / s2 ^ 2 / s1 ^ 3 + 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * r / s1 ^ 3) * E / s1 ^ 2 / s2 ^ 2 - 2 * (-2 * r * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 2 + sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2))) * E / s1 ^ 3 / s2 ^ 2
  dldbetas2 <- -2 * n * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s2 ^ 5 + 2 * n * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s2 ^ 3 - 2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 * mu / s1 ^ 2 / s2 ^ 5 * F + 2 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta * mu / s1 ^ 2 / s2 ^ 3 * F - 4 * r ^ 2 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 3 / s2 ^ 5 / s1 ^ 4 * B + 2 * r * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s2 ^ 3 / s1 ^ 4 * B + (-2 * mu / s2 ^ 3 - 2 * r ^ 2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 4 * mu / s2 ^ 7 + 4 * r * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 * mu / s2 ^ 5) * G + (-8 * r ^ 2 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 5 / s2 ^ 5 + 8 * r * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s2 ^ 3) * D / s2 ^ 4 / 2 - 2 * (-2 * r * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s2 ^ 2 + 2 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta) * D / s2 ^ 5 + (-8 * r ^ 2 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 4 / s2 ^ 5 + 6 * r * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 3) * E / s1 ^ 2 / s2 ^ 2 - 2 * (-2 * r * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 2 + sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2))) * E / s1 ^ 2 / s2 ^ 3
  dldsp2 <- -0.10e1 * n * r * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) + 0.20e1 * n * r ^ 2 * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 + 0.10e1 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) / s1 ^ 4 * B - 0.50e1 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 4 * B * r * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + 0.40e1 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 / s1 ^ 4 * B * r ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) ^ 2 + 0.10e1 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s2 ^ 4 * D - 0.50e1 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 4 * D * r * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + 0.40e1 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 2 / s2 ^ 4 * D * r ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) ^ 2 + 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 2 * E - 10 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s1 ^ 2 / s2 ^ 2 * E * r * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + 8 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta / s1 ^ 2 / s2 ^ 2 * E * r ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) ^ 2
  dldsps1 <- 0.20e1 * n * r * sp / s1 ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) - 0.20e1 * n * r ^ 2 * sp ^ 3 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 3 + 0.40e1 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 7 * B * r - 0.40e1 * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) / s1 ^ 5 * B - 0.40e1 * sp ^ 5 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 / s1 ^ 7 * B * r ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + 0.40e1 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 5 * B * r * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + 0.40e1 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 4 * D * r / s1 ^ 3 - 0.40e1 * sp ^ 5 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 2 / s2 ^ 4 * D * r ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) / s1 ^ 3 + 8 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s1 ^ 5 / s2 ^ 2 * E * r - 4 * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 3 / s2 ^ 2 * E - 8 * sp ^ 5 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta / s1 ^ 5 / s2 ^ 2 * E * r ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + 4 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s1 ^ 3 / s2 ^ 2 * E * r * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)
  dldsps2 <- 0.20e1 * n * r * sp * beta ^ 2 / s2 ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) - 0.20e1 * n * r ^ 2 * sp ^ 3 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 3 + 0.40e1 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 4 * B * r * beta ^ 2 / s2 ^ 3 - 0.40e1 * sp ^ 5 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 / s1 ^ 4 * B * r ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) * beta ^ 2 / s2 ^ 3 + 0.40e1 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 4 / s2 ^ 7 * D * r - 0.40e1 * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s2 ^ 5 * D - 0.40e1 * sp ^ 5 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 4 / s2 ^ 7 * D * r ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + 0.40e1 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 5 * D * r * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + 8 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s1 ^ 2 / s2 ^ 5 * E * r - 4 * sp / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 3 * E - 8 * sp ^ 5 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 3 / s1 ^ 2 / s2 ^ 5 * E * r ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2) + 4 * sp ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s1 ^ 2 / s2 ^ 3 * E * r * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)
  dlds12 <- r * n / s1 ^ 2 - 0.30e1 * n * r * sp ^ 2 / s1 ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) + 0.20e1 * n * r ^ 2 * sp ^ 4 / s1 ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 - 0.30e1 / s1 ^ 4 * A + 0.40e1 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 / s1 ^ 10 * B * r ^ 2 - 0.110e2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 8 * B * r + 0.100e2 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) / s1 ^ 6 * B + 0.40e1 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 2 / s2 ^ 4 * D * r ^ 2 / s1 ^ 6 - 0.30e1 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 4 * D * r / s1 ^ 4 + 8 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta / s1 ^ 8 / s2 ^ 2 * E * r ^ 2 - 14 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s1 ^ 6 / s2 ^ 2 * E * r + 6 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 4 / s2 ^ 2 * E
  dlds1s2 <- 0.20e1 * n * r ^ 2 * sp ^ 4 / s1 ^ 3 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 3 + 0.40e1 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 / s1 ^ 7 * B * r ^ 2 * beta ^ 2 / s2 ^ 3 - 0.40e1 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 5 * B * r * beta ^ 2 / s2 ^ 3 + 0.40e1 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 4 / s2 ^ 7 * D * r ^ 2 / s1 ^ 3 - 0.40e1 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 2 / s2 ^ 5 * D * r / s1 ^ 3 + 8 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 3 / s1 ^ 5 / s2 ^ 5 * E * r ^ 2 - 4 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta / s1 ^ 5 / s2 ^ 3 * E * r - 4 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s1 ^ 3 / s2 ^ 5 * E * r + 4 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 3 / s2 ^ 3 * E
  dlds22 <- r * n / s2 ^ 2 - 0.30e1 * n * r * sp ^ 2 * beta ^ 2 / s2 ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) + 0.20e1 * n * r ^ 2 * sp ^ 4 * beta ^ 4 / s2 ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 + 0.40e1 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 / s1 ^ 4 * B * r ^ 2 * beta ^ 4 / s2 ^ 6 - 0.30e1 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 / s1 ^ 4 * B * r * beta ^ 2 / s2 ^ 4 - 0.30e1 / s2 ^ 4 * C + 0.40e1 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 6 / s2 ^ 10 * D * r ^ 2 - 0.110e2 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 4 / s2 ^ 8 * D * r + 0.100e2 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta ^ 2 / s2 ^ 6 * D + 8 * sp ^ 6 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 3 * beta ^ 5 / s1 ^ 2 / s2 ^ 8 * E * r ^ 2 - 14 * sp ^ 4 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) ^ 2 * beta ^ 3 / s1 ^ 2 / s2 ^ 6 * E * r + 6 * sp ^ 2 / (1 + r * sp ^ 2 * (1 / s1 ^ 2 + beta ^ 2 / s2 ^ 2)) * beta / s1 ^ 2 / s2 ^ 4 * E
  
  # Create the matrix
  J <- matrix(0, nrow = 6, ncol = 6)
  J[1,] <- c(dldmu2, dldmualpha, dldmubeta, dldmusp, dldmus1, dldmus2)
  J[2,] <- c(dldmualpha, dldalpha2, dldalphabeta, dldalphasp, dldalphas1, dldalphas2)
  J[3,] <- c(dldmubeta, dldalphabeta, dldbeta2, dldbetasp, dldbetas1, dldbetas2)
  J[4,] <- c(dldmusp, dldalphasp, dldbetasp, dldsp2, dldsps1, dldsps2)
  J[5,] <- c(dldmus1, dldalphas1, dldbetas1, dldsps1, dlds12, dlds1s2)
  J[6,] <- c(dldmus2, dldalphas2, dldbetas2, dldsps2, dlds1s2, dlds22)
  
  return(-J) #change the sign since we want the negative of the expected value instead of the expected value
}

## this function implements the delta method to calculate CIs
homosced.delta.method.unconditional <- function(delta, mu, alpha, beta, sp, s1, s2){
  # Function that calculates the gradient vector for theta
  D <- matrix(0, nrow = 6)
  # Derivative with respect to mu
  D[1,] <- -pi ^ (-0.1e1 / 0.2e1) * exp(-((beta * mu + alpha - delta - mu) ^ 2 / (beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2)) / 0.2e1) * sqrt(0.2e1) * (beta - 1) * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.1e1 / 0.2e1)) / 0.2e1 + pi ^ (-0.1e1 / 0.2e1) * exp(-((beta * mu + alpha + delta - mu) ^ 2 / (beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2)) / 0.2e1) * sqrt(0.2e1) * (beta - 1) * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.1e1 / 0.2e1)) / 0.2e1
  # Derivative with respect to alpha
  D[2,] <- -pi ^ (-0.1e1 / 0.2e1) * exp(-((beta * mu + alpha - delta - mu) ^ 2 / (beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2)) / 0.2e1) * sqrt(0.2e1) * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.1e1 / 0.2e1)) / 0.2e1 + pi ^ (-0.1e1 / 0.2e1) * exp(-((beta * mu + alpha + delta - mu) ^ 2 / (beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2)) / 0.2e1) * sqrt(0.2e1) * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.1e1 / 0.2e1)) / 0.2e1
  # Derivative with respect to beta
  D[3,] <- -pi ^ (-0.1e1 / 0.2e1) * exp(-((beta * mu + alpha - delta - mu) ^ 2 / (beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2)) / 0.2e1) * (sqrt(0.2e1) * mu * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.1e1 / 0.2e1)) / 0.2e1 - sqrt(0.2e1) * (beta * mu + alpha - delta - mu) * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.3e1 / 0.2e1)) * (2 * beta * sp ^ 2 - 2 * sp ^ 2) / 0.4e1) + pi ^ (-0.1e1 / 0.2e1) * exp(-((beta * mu + alpha + delta - mu) ^ 2 / (beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2)) / 0.2e1) * (sqrt(0.2e1) * mu * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.1e1 / 0.2e1)) / 0.2e1 - sqrt(0.2e1) * (beta * mu + alpha + delta - mu) * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.3e1 / 0.2e1)) * (2 * beta * sp ^ 2 - 2 * sp ^ 2) / 0.4e1)
  # Derivative with respect to sp
  D[4,] <- pi ^ (-0.1e1 / 0.2e1) * exp(-((beta * mu + alpha - delta - mu) ^ 2 / (beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2)) / 0.2e1) * sqrt(0.2e1) * (beta * mu + alpha - delta - mu) * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.3e1 / 0.2e1)) * (2 * beta ^ 2 * sp - 4 * beta * sp + 2 * sp) / 0.4e1 - pi ^ (-0.1e1 / 0.2e1) * exp(-((beta * mu + alpha + delta - mu) ^ 2 / (beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2)) / 0.2e1) * sqrt(0.2e1) * (beta * mu + alpha + delta - mu) * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.3e1 / 0.2e1)) * (2 * beta ^ 2 * sp - 4 * beta * sp + 2 * sp) / 0.4e1
  # Derivative with respect to s1
  D[5,] <- pi ^ (-0.1e1 / 0.2e1) * exp(-((beta * mu + alpha - delta - mu) ^ 2 / (beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2)) / 0.2e1) * sqrt(0.2e1) * (beta * mu + alpha - delta - mu) * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.3e1 / 0.2e1)) * s1 / 0.2e1 - pi ^ (-0.1e1 / 0.2e1) * exp(-((beta * mu + alpha + delta - mu) ^ 2 / (beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2)) / 0.2e1) * sqrt(0.2e1) * (beta * mu + alpha + delta - mu) * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.3e1 / 0.2e1)) * s1 / 0.2e1
  # Derivative with respect to s2
  D[6,] <- pi ^ (-0.1e1 / 0.2e1) * exp(-((beta * mu + alpha - delta - mu) ^ 2 / (beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2)) / 0.2e1) * sqrt(0.2e1) * (beta * mu + alpha - delta - mu) * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.3e1 / 0.2e1)) * s2 / 0.2e1 - pi ^ (-0.1e1 / 0.2e1) * exp(-((beta * mu + alpha + delta - mu) ^ 2 / (beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2)) / 0.2e1) * sqrt(0.2e1) * (beta * mu + alpha + delta - mu) * ((beta ^ 2 * sp ^ 2 - 2 * beta * sp ^ 2 + s1 ^ 2 + s2 ^ 2 + sp ^ 2) ^ (-0.3e1 / 0.2e1)) * s2 / 0.2e1
  return(D)
}

## this function calculates the PoA that we use as a target of inference
homosced.poa.unconditional <- function(delta, param.estimates, inverseI){
  muhat <- param.estimates[1]
  alphahat <- param.estimates[2]
  betahat <- param.estimates[3]
  sphat <- param.estimates[4]
  s1hat <- param.estimates[5]
  s2hat <- param.estimates[6]
  # Construct estimate of P(agreement) and get its standard error for CIs
  k1hat <- (-delta-alphahat-muhat*(betahat-1))/sqrt((s1hat^2)+(s2hat^2)+(sphat*(betahat-1))^2)
  k2hat <- (delta-alphahat-muhat*(betahat-1))/sqrt((s1hat^2)+(s2hat^2)+(sphat*(betahat-1))^2)
  thetahat <- pnorm(k2hat)-pnorm(k1hat) # estimated theta (evaluated at MLEs)
  D <- homosced.delta.method.unconditional(delta = delta, mu = muhat, alpha = alphahat, beta = betahat, sp = sphat, s1 = s1hat, s2 = s2hat)
  # D is currently partial derivatives of theta wrt to parameters. We next modify D to include 
  # the derivative of logit(theta) wrt theta so that the CI is on the logit scale.
  D <- D/(thetahat*(1-thetahat))
  SELogitTheta <- sqrt(t(D) %*% inverseI %*% D) # Standard error of logit of Probability of Agreement
  LCL_logit <- log(thetahat/(1-thetahat))-qnorm(0.025, lower.tail = FALSE)*SELogitTheta
  UCL_logit <- log(thetahat/(1-thetahat))+qnorm(0.025, lower.tail = FALSE)*SELogitTheta
  # Untransform for CI on original scale
  LCL <- 1 / (1 + exp(-LCL_logit))
  UCL <- 1 / (1 + exp(-UCL_logit))
  return(data.frame(poa_est = thetahat, ci_low = LCL, ci_upp = UCL))
}

## this function is used to simulate data from the chosen model 
## in Section 6.1; n is the number of participants, and r is the 
## number of replicates per measurement system; all other inputs
## coincide with the parameters from the first function in this file
poa.sim <- function(n, r, mu = 4.82, alpha = -0.01, beta = 1.01, 
                    sp = 0.22, s1 = 0.06, s2 = 0.09){
  # generate measurand value and account for bias
  mu1 <- rep(rnorm(n, mu, sp), each = r)
  mu2 <- alpha + beta*mu1
  
  ## add measurement error
  y1 <- mu1 + rnorm(r*n, 0, s1)
  y2 <- mu2 + rnorm(r*n, 0, s2)
  
  return(cbind(y1, y2))
}

## obtain the analytical approximations to the LP distribution
## for various values of K (r); delta is the is the clinically acceptable
## difference, r is the number of replicates, l is the target length for
## the CI, alpha defines the credible level, and x is a vector of 
## "eta" parameters
get.lpd <- function(delta, r, l, alpha, x){
  
  ## get lambda (i.e., the asymptotic standard deviation)
  get.lambda <- function(x){
    
    mu <- x[1]
    alpha <- x[2]
    beta <- x[3]
    sp <- x[4]
    s1 <- x[5]
    s2 <- x[6]
    
    D.lamb <- homosced.delta.method.unconditional(delta = delta, mu, alpha, beta, sp, s1, s2)
    inverseI.lamb <- solve(homosced.fisher.info(c(mu, alpha, beta, sp, s1, s2), 1, r))
    
    sqrt(as.numeric(t(D.lamb)%*%inverseI.lamb%*%D.lamb))
  }
  
  ## calculate mu_l
  mu.l <- 4*qnorm(1 - alpha/2)^2*get.lambda(x)^2/l^2
  
  ## numerically find derivatives to calcualte tau
  grad.tau <- grad(get.lambda, x = x)
  tau <- t(grad.tau)%*%solve(homosced.fisher.info(x, 1, r))%*%grad.tau
  
  ## calculate sigma_l
  sigma.l <- 4*qnorm(1 - alpha/2)*sqrt(tau)/l
  
  c(mu.l, sigma.l)
}

## get the parameters for the normal approximations to the LP distribution
lpd.2 <- get.lpd(log(1.2), 2, 0.05, 0.05, c(4.82,-0.01, 1.01,0.22, 0.06, 0.09))
lpd.3 <- get.lpd(log(1.2), 3, 0.05, 0.05, c(4.82,-0.01, 1.01,0.22, 0.06, 0.09))
lpd.4 <- get.lpd(log(1.2), 4, 0.05, 0.05, c(4.82,-0.01, 1.01,0.22, 0.06, 0.09))
lpd.5 <- get.lpd(log(1.2), 5, 0.05, 0.05, c(4.82,-0.01, 1.01,0.22, 0.06, 0.09))

## set up parallelization to estimate LP curve with naive simulation
m <- 10000
registerDoSNOW(cl)
pb <- txtProgressBar(max = m, style = 3)
progress <- function(n) setTxtProgressBar(pb, n)
opts <- list(progress = progress)

## set up the clinically acceptable difference and number of replicates
delta_star <- log(1.2)
rr <- 2

## set array of sample sizes
n_vals2 <- seq(90, 220, 5)
for (j in 1:length(n_vals2)){
  n <- n_vals2[j]
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i)
                       
                       ## simulate data
                       dat.temp <- poa.sim(n, rr)
                       
                       ## fit linear structural model
                       fit.temp <- homosced.prob.agree(n =n, r = rr, delta = delta_star, 
                                                data1 = dat.temp[,1], data2 = dat.temp[,2])
                       
                       ## calculate 95% CI for PoA
                       poa.temp <- homosced.poa.unconditional(delta = delta_star, param.estimates = fit.temp$Estimates, 
                                                              inverseI = fit.temp$inverseI)
                       ## get length of this CI
                       as.numeric(poa.temp[3] - poa.temp[2])
                       
                     }
  
  write.csv(sim.res, paste0("poa1_r2_n_", n, ".csv"), row.names = FALSE)   
}

## repeat for three replicates
rr <- 3
n_vals3 <- seq(55, 140, 5)
for (j in 1:length(n_vals3)){
  n <- n_vals3[j]
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i + 100000)
                       
                       dat.temp <- poa.sim(n, rr)
                       
                       fit.temp <- homosced.prob.agree(n =n, r = rr, delta = delta_star, 
                                                       data1 = dat.temp[,1], data2 = dat.temp[,2])
                       
                       poa.temp <- homosced.poa.unconditional(delta = delta_star, param.estimates = fit.temp$Estimates, 
                                                              inverseI = fit.temp$inverseI)
                       as.numeric(poa.temp[3] - poa.temp[2])
                       
                     }
  
  write.csv(sim.res, paste0("poa1_r3_n_", n, ".csv"), row.names = FALSE)   
}

## repeat with four replicates
rr <- 4
n_vals4 <- seq(40, 100, 5)
for (j in 1:length(n_vals4)){
  n <- n_vals4[j]
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i + 200000)
                       
                       dat.temp <- poa.sim(n, rr)
                       
                       fit.temp <- homosced.prob.agree(n =n, r = rr, delta = delta_star, 
                                                       data1 = dat.temp[,1], data2 = dat.temp[,2])
                       
                       poa.temp <- homosced.poa.unconditional(delta = delta_star, param.estimates = fit.temp$Estimates, 
                                                              inverseI = fit.temp$inverseI)
                       as.numeric(poa.temp[3] - poa.temp[2])
                       
                     }
  
  write.csv(sim.res, paste0("poa1_r4_n_", n, ".csv"), row.names = FALSE)   
}

## repeat with five replicates
rr <- 5
n_vals5 <- seq(30, 80, 5)
for (j in 1:length(n_vals5)){
  n <- n_vals5[j]
  sim.res <- foreach(i=1:m, .combine=rbind,
                     .options.snow=opts) %dopar% {
                       
                       set.seed(j*m + i + 300000)
                       
                       dat.temp <- poa.sim(n, rr)
                       
                       fit.temp <- homosced.prob.agree(n =n, r = rr, delta = delta_star, 
                                                       data1 = dat.temp[,1], data2 = dat.temp[,2])
                       
                       poa.temp <- homosced.poa.unconditional(delta = delta_star, param.estimates = fit.temp$Estimates, 
                                                              inverseI = fit.temp$inverseI)
                       as.numeric(poa.temp[3] - poa.temp[2])
                       
                     }
  
  write.csv(sim.res, paste0("poa1_r5_n_", n, ".csv"), row.names = FALSE)   
}

## recreate the plot from Section 6.1

## this function approximates the LPC curve using Algorithm 2
## the inputs are as follows:
## samp0: sampling distribution of estimated CI lengths at n0
## samp1: sampling distribution of estimated CI lengths at n1
## n0 and n1: sample sizes at which sampling distribution estimates were obtained
## l: target length for the CI
## plot.n: a vector of sample sizes at which we want to plot the LP curve 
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

## get LP curve using naive simulation
l <- 0.05
LPC <- NULL
for (j in 1:length(n_vals2)){
  n <- n_vals2[j]
  temp <- read.csv(paste0("poa1_r2_n_", n, ".csv"))
  LPC[j] <- mean(temp <= l)
}
LPC2 <- LPC

## get LP curve using Algorithm 2
temp2.df <- find.lpc.cond(read.csv(paste0("poa1_r2_n_", 155, ".csv"))$V1,
                          read.csv(paste0("poa1_r2_n_", 175, ".csv"))$V1,
                          155, 175, 0.05, seq(90, 220,1))

## combine different LP curve estimates into one data frame
df2 <- data.frame(n = c(seq(90, 220, 5), seq(90, 220, 1), seq(90, 220, 1)),
                  lc = c(LPC2, pnorm(seq(90, 220,1), 155.37,  19.22), temp2.df[,2]),
                  curve = c(rep("C_Simulation", length(seq(90, 220, 5))),
                            rep("A_Theorem 1", length(seq(90, 220, 1))),
                            rep("B_Algorithm 2", length(seq(90, 220, 1)))))

## load in colour palette
cbb <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

## create subplot
plot2 <- ggplot(df2, aes(x=n)) + theme_bw() +
  geom_line(aes(y = lc, color=as.factor(curve), linetype = as.factor(curve)), 
            alpha = 0.9, size = 1) +
  labs(title=bquote(italic(K)*' = 2')) +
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
  geom_hline(yintercept=0.8, lty = 2) +
  scale_x_continuous(breaks = c(100, 140, 180, 220))

## repeat process for K = 3
l <- 0.05
LPC <- NULL
for (j in 1:length(n_vals3)){
  n <- n_vals3[j]
  temp <- read.csv(paste0("poa1_r3_n_", n, ".csv"))
  LPC[j] <- mean(temp <= l)
}

temp3.df <- find.lpc.cond(read.csv(paste0("poa1_r3_n_", 100, ".csv"))$V1,
                          read.csv(paste0("poa1_r3_n_", 110, ".csv"))$V1,
                          100, 110, 0.05, seq(55,140,1))

LPC3 <- LPC
df3 <- data.frame(n = c(seq(55,140, 5), seq(55,140, 1), seq(55,140, 1)),
                  lc = c(LPC3, pnorm(seq(55, 140,1), 97.25, 12.49), temp3.df[,2]),
                  curve = c(rep("C_Simulation", length(seq(55,140, 5))),
                            rep("A_Theorem 1", length(seq(55,140, 1))),
                            rep("B_Algorithm 2", length(seq(55,140, 1)))))

plot3 <- ggplot(df3, aes(x=n)) + theme_bw() +
  geom_line(aes(y = lc, color=as.factor(curve), linetype = as.factor(curve)), 
            alpha = 0.9, size = 1) +
  labs(title=bquote(italic(K)*' = 3')) +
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
  geom_hline(yintercept=0.8, lty = 2) +
  scale_x_continuous(breaks = c(60, 85, 110, 135))

## repeat process for K = 4
l <- 0.05
LPC <- NULL
for (j in 1:length(n_vals4)){
  n <- n_vals4[j]
  temp <- read.csv(paste0("poa1_r4_n_", n, ".csv"))
  LPC[j] <- mean(temp <= l)
}

temp4.df <- find.lpc.cond(read.csv(paste0("poa1_r4_n_", 70, ".csv"))$V1,
                          read.csv(paste0("poa1_r4_n_", 80, ".csv"))$V1,
                          70, 80, 0.05, seq(40,100,1))

LPC4 <- LPC
df4 <- data.frame(n = c(seq(40,100, 5), seq(40,100, 1), seq(40,100, 1)),
                  lc = c(LPC4, pnorm(seq(40,100,1), 70.86,  9.27), temp4.df[,2]),
                  curve = c(rep("C_Simulation", length(seq(40,100, 5))),
                            rep("A_Theorem 1", length(seq(40,100, 1))),
                            rep("B_Algorithm 2", length(seq(40,100, 1)))))

plot4 <- ggplot(df4, aes(x=n)) + theme_bw() +
  geom_line(aes(y = lc, color=as.factor(curve), linetype = as.factor(curve)), 
            alpha = 0.9, size = 1) +
  labs(title=bquote(italic(K)*' = 4')) +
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
  geom_hline(yintercept=0.8, lty = 2)

## repeat process for K = 5
l <- 0.05
LPC <- NULL
for (j in 1:length(n_vals5)){
  n <- n_vals5[j]
  temp <- read.csv(paste0("poa1_r5_n_", n, ".csv"))
  LPC[j] <- mean(temp <= l)
}

temp5.df <- find.lpc.cond(read.csv(paste0("poa1_r5_n_", 55, ".csv"))$V1,
                          read.csv(paste0("poa1_r5_n_", 65, ".csv"))$V1,
                          55, 65, 0.05, seq(30,80,1))

LPC5 <- LPC
df5 <- data.frame(n = c(seq(30,80, 5), seq(30,80, 1), seq(30,80, 1)),
                  lc = c(LPC5, pnorm(seq(30,80,1), 55.75,  7.37), temp5.df[,2]),
                  curve = c(rep("C_Simulation", length(seq(30,80, 5))),
                            rep("A_Theorem 1", length(seq(30,80, 1))),
                            rep("B_Algorithm 2", length(seq(30,80, 1)))))

plot5 <- ggplot(df5, aes(x=n)) + theme_bw() +
  geom_line(aes(y = lc, color=as.factor(curve), linetype = as.factor(curve)), 
            alpha = 0.9, size = 1) +
  labs(title=bquote(italic(K)*' = 5')) +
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
  geom_hline(yintercept=0.8, lty = 2)

## arrange for the final plot
figp.row1 <- plot_grid(plot2 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")), 
                       plot3 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")),
                       rel_widths = c(1, 1))
figp.row2 <- plot_grid(plot4 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")), 
                       plot5 + theme(plot.margin=unit(c(0.25,0.5,0.25,0.5),"cm")),
                       rel_widths = c(1, 1))
figp <- plot_grid(figp.row1, figp.row2, nrow = 2)

## get a common legend
plot2.legend <- ggplot(df2, aes(x=n)) + theme_bw() +
  geom_line(aes(y = lc, color=as.factor(curve), linetype = as.factor(curve)), 
            alpha = 0.9, size = 1) +
  labs(title=bquote(italic(K)*' = 2')) +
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
  theme(axis.title.x = element_text(margin = margin(t = 10, r = 0, b = 0, l = 0))) +
  geom_hline(yintercept=0.8, lty = 2)

## add legend to bottom of the plot
fig_final <- plot_grid(figp, get_legend(plot2.legend), ncol = 1, rel_heights = c(1.5, .1))

# output as .pdf file for the article
pdf(file = "Fig_PoA2.pdf",   # The directory you want to save the file in
    width = 10.5, # The width of the plot in inches
    height = 6.5) # The height of the plot in inches

fig_final

dev.off()