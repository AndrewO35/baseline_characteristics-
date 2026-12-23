# All of these codes find the mu and sigma parameters for the truncated normal for age
# Each one does a slightly different job based on the type of data 
fit_median <- function(a, b, med, dispersion_lower, dispersion_upper, dispersion_value_num, dispersion_type, subjects_at_risk) {
  
  if (dispersion_type=="INTER_QUARTILE_RANGE"){
    obj <- function(par) {
      mu <- par[1]
      sigma <- exp(par[2])
      return((qtruncnorm(0.25, a, b, mu, sigma)-dispersion_lower)^2 + 
               (qtruncnorm(0.50, a, b, mu, sigma)-med)^2 + 
               (qtruncnorm(0.75, a, b, mu, sigma)-dispersion_upper)^2)
    }
    start <- c(med,log((dispersion_upper-dispersion_lower)/1.349))
    fit <- optim(start,obj)
  }
  
  else if (dispersion_type=="FULL_RANGE"){
    alpha_low <- (1-0.375)/(subjects_at_risk+0.25)
    alpha_high <- (subjects_at_risk-0.375)/(subjects_at_risk+0.25)
    obj <- function(par) {
      mu <- par[1]
      sigma <- exp(par[2])
      return((qtruncnorm(alpha_low, a, b, mu, sigma) - dispersion_lower)^2 + 
               (qtruncnorm(0.5, a, b, mu, sigma) - med)^2 + 
               (qtruncnorm(alpha_high, a, b, mu, sigma) - dispersion_upper)^2)
    }
    start <- c(med,log((dispersion_upper-dispersion_lower)/6))
    fit <- optim(start,obj)
  }
  
  else {
    obj <- function(par) {
      mu <- par[1]
      sigma <- exp(par[2])
      return((qtruncnorm(0.50, a, b, mu, sigma)-med)^2 + 
               (dispersion_value_num-vtruncnorm(a, b, mu, sigma)^0.5)^2)
    }
    start <- c(med, log(dispersion_value_num))
    fit <- optim(start, obj)
  }
  
  list(mu=fit$par[1],
       sigma=ifelse(length(fit$par)==2, exp(fit$par[2]), sigma),
       converged=fit$convergence==0)
}


fit_mean_no_sd <- function(a, b, expectation, dispersion_lower, dispersion_upper, dispersion_type, subjects_at_risk){
  
  if (dispersion_type=="INTER_QUARTILE_RANGE"){
    obj <- function(par) {
      mu <- par[1]
      sigma <- exp(par[2])
      return((qtruncnorm(0.25, a, b, mu, sigma)-dispersion_lower)^2 + 
               (expectation-etruncnorm(a, b, mu, sigma))^2 +
               (qtruncnorm(0.75, a, b, mu, sigma)-dispersion_upper)^2)
    }
    start <- c(expectation, log((dispersion_upper-dispersion_lower)/1.349))
    fit <- optim(start,obj)
  }
  
  else {
    alpha_low <- (1-0.375)/(subjects_at_risk+0.25)
    alpha_high <- (subjects_at_risk-0.375)/(subjects_at_risk+0.25)
    obj <- function(par) {
      mu <- par[1]
      sigma <- exp(par[2])
      return((qtruncnorm(alpha_low, a, b, mu, sigma) - dispersion_lower)^2 + 
               (qtruncnorm(0.5, a, b, mu, sigma) - expectation)^2 + 
               (qtruncnorm(alpha_high, a, b, mu, sigma) - dispersion_upper)^2)
    }
    start <- c(expectation,log((dispersion_upper-dispersion_lower)/6))
    fit <- optim(start,obj)
  }
  
  list(mu=fit$par[1],
       sigma=ifelse(length(fit$par)==2, exp(fit$par[2]), sigma),
       converged=fit$convergence==0)
}

fit_mean <- function(a, b, expectation, dispersion_value_num) {
  
  obj <- function(par) {
    mu <- par[1]
    sigma <- exp(par[2])
    return((expectation-etruncnorm(a, b, mu, sigma))^2 +
             (dispersion_value_num-vtruncnorm(a, b, mu, sigma)^0.5)^2)
  }
  start <- c(expectation, log(dispersion_value_num)+1e-2)
  fit <- optim(start, obj)
  
  list(mu=fit$par[1],
       sigma=exp(fit$par[2]),
       converged=fit$convergence==0)
}


# Builds the age proportions in each trial
# For trials where there is categortical age data only 
age_dist_estimator2 <- function(ages, a) {
  full <- numeric(100)
  idx_start <- a+1
  idx_end <- a+length(ages)
  full[idx_start:idx_end] <- ages/sum(ages)
  return(full)
}

