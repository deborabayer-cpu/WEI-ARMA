# ############################################################################ #
# ############################################################################ #
#                                 WEI-ARMA MODEL                               #
# ############################################################################ #
# ############################################################################ #

# •	Name of software: Wei-ARMA model
# •	Developers: Débora M. Bayer, Júlia Konrad, Bruna G. Palm and Fábio Bayer
# •	Contact: debora.bayer@ufsm.br, juliabkonrad@gmail.com, bruna.palm@bth.se 
# and bayer@ufsm.br. 
# •	Date first available: August 4, 2025
# •	Software required: R Project 
# •	Program language: R

# ---------------------------------------------------------------------------- #
#                             WEI-ARMA FUNCTION                                #
# ---------------------------------------------------------------------------- #

# Function for modeling the data series
# Input variables:
### y       = data series
### ar      = autoregressive order
### ma      = moving average order
### link    = link function (e.g., Log function)
### h       = forecast horizon
### X       = covariates (for model fitting)
### X_hat   = covariates (for forecasting)
### diag    = whether to perform model diagnostics (0 = no, 1 = yes)
### resid   = type of residuals to compute (1 = standardized, 2 = quantile)

wei_arma<- function (y, ar=NA, ma=NA, link ="log", h=6, X=NA, X_hat=NA,diagn=0,resid=1)
{  
  source("wei_arma.fit.R")
  
  if (min(y) < 0) 
    stop("OUT OF RANGE R+")
  
  if(is.ts(y)==T) 
  {
    freq<-frequency(y)
  }else stop("data must be a time-series object")
  
  
  if(any(is.na(ar))==F) n_phi<-c(paste("phi",ar,sep=""))
  
  if(any(is.na(ma))==F) n_theta<-c(paste("theta",ma,sep=""))
  
  if(any(is.na(X))==F)
  {
    n_beta<-c(paste("beta",1:ncol(as.matrix(X)),sep=""))
  }
  
  p <- max(ar)
  q <- max(ma)
  n <- length(y)
  m <- max(p,q,na.rm=T)
  p1 <- length(ar)
  q1 <- length(ma)
  
  
  linktemp <- substitute(link)
  if (!is.character(linktemp))
  {
    linktemp <- deparse(linktemp)
    if (linktemp == "link")
      linktemp <- eval(link)
  }
  if (any(linktemp == c("log", "sqrt", "identity")))
    stats <- make.link(linktemp)
  else stop(paste(linktemp, "link not available, available links are \"log\", ",
                  "\"sqrt\" and \"identity\""))
  
  link1 <- structure(list(link = linktemp, 
                          linkfun = stats$linkfun,
                          linkinv = stats$linkinv, 
                          mu.eta = stats$mu.eta,
                          diflink = function(t) 1/(stats$mu.eta(stats$linkfun(t)))
  )
  )
  
  fit1 <- wei_arma.fit(y, ar, ma, link1, n_phi, n_theta, n_beta, h, X, X_hat, diagn, resid=resid) 
  
  return(fit1)
  
}

