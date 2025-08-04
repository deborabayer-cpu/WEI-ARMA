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
#                             WEI_ARMA.FIT FUNCTION                            #
# ---------------------------------------------------------------------------- #

# Function for fitted the data series
# Input variables:
### y       = data series
### ar      = autoregressive order
### ma      = moving average order
### link    = link function (e.g., Log function)
### n_phi, n_theta e n_beta = parameters names
### h1     = forecast horizon
### X       = covariates (for model fitting)
### X_hat   = covariates for forecasting
### diagn   = whether to perform model diagnostics
### resid   = type of residuals to compute

library(rootSolve)

wei_arma.fit<- function (y, ar, ma, link, n_phi, n_theta, n_beta, h1, X, X_hat, diagn, resid)
{
  maxit1<-1000
  
  linkfun <- link$linkfun
  linkinv <- link$linkinv
  mu.eta <-  link$mu.eta
  diflink <- link$diflink
  
  ynew = linkfun(y) 
  
  p <- max(ar)
  q <- max(ma)
  m <- max(p,q,na.rm=T)
  n <- length(y)
  p1 <- length(ar)
  q1 <- length(ma)
  
  y_prev <- c(rep(NA,(n+h1))) 
  
  
  ##### INICIALIZATION OF THE PARAMETERS
  
  ### alpha and phi parameters
  
  if(any(is.na(ar)==F)) 
  {
    P <- matrix(rep(NA,(n-m)*p1),ncol=p1) 
    
    for(i in 1:(n-m))
    {
      P[i,] <- ynew[i+m-ar] 
    }
    
    Z <- cbind(rep(1,(n-m)),P) 
  }
  if(any(is.na(ar)==T))
  {
    Z <- as.matrix(rep(1,(n-m))) 
  }
  
  if(any(is.na(X)==T)) 
  {
    x <- as.matrix(Z)
    Y <- y[(m+1):n] 
    Ynew = linkfun(Y)
    ajuste = lm.fit(x, Ynew) 
    mqo = c(ajuste$coef) 
  } 
  if(any(is.na(X)==F))
  { 
    X_hat<-as.matrix(X_hat)
    X<-as.matrix(X)
    x <- cbind(as.matrix(Z),X[(m+1):n,])
    Y <- y[(m+1):n]
    Ynew = linkfun(Y)
    ajuste = lm.fit(x, Ynew) 
    mqo = c(ajuste$coef) 
  }
  
  alpha_phi_ini <- mqo[1:(p1+1)]
  
  
  ### theta parameter
  
  theta_ini <- rep(0,q1) 
  
  
  ### delta parameter

  variance<- var(y)
  media<- mean(y)
  fun <- function(x) (((media/(gamma(1+1/x)))^2)*((gamma(1+2/x))-((gamma(1+1/x))^2)) - variance)
  delta_ini <- uniroot(fun, c(0.1, 10))$root 
  
  
  ##### WEI-AR MODEL #####
  
  if(any(is.na(ar)==F) && any(is.na(ma)==T) && any(is.na(X)==T))
  {
    #print("WEI-AR model",quote=F)
    q1<-0
    reg <- c(mqo, delta_ini) 
    
    loglik <- function(z) 
    {
      alpha <- z[1]
      phi = z[2:(p1+1)] 
      delta <- z[p1+2]
      
      eta<-rep(NA,n) 
      
      for(i in (m+1):n)
      {
        eta[i] <- alpha + (phi%*%ynew[i-ar]) 
      }
      mu <- linkinv(eta[(m+1):n]) 
      y_cut<-y[(m+1):n] 
      
      
      ll <- suppressWarnings(log(dweibull(y_cut, delta, mu/(gamma(1+1/delta))))) 
      
      sum(ll) 
    } 
    
    #Derivada analitica
    escore <- function(z) 
    {
      alpha <- z[1]
      phi <- z[2:(p1+1)]
      delta <- z[p1+2]
      
      eta<- rep(NA,n)
      
      for(i in (m+1):n)
      {
        eta[i]<- alpha + (phi%*%ynew[i-ar])
      }
      
      mu <- linkinv(eta[(m+1):n])
      y_cut<-y[(m+1):n]
      
      vI <- as.vector(rep(1,n-m))
      
      mT <- diag(mu) 
      
      v <- -(delta/mu) + ((delta/mu)*(((y_cut*gamma(1+(1/delta)))/mu)^delta)) 
      
      Ualpha <- t(vI) %*% mT %*% v
      Uphi   <- t(P) %*% mT %*% v
      A <- (log(gamma(1+(1/delta))))-((digamma(1+(1/delta)))/delta)
      B <- ((((y_cut*gamma(1+(1/delta)))/mu)^delta)*((digamma(1+(1/delta)))-(delta*log((y_cut*gamma(1+(1/delta)))/mu))))/delta
      Udelta <- sum(1/delta -log(mu) +log(y_cut) + A + B)
      
      rval <- c(Ualpha,Uphi,Udelta)
    }
    #
    
    names_par <- c("alpha",n_phi,"delta")
    
    #opt <- optim(reg, loglik, escore, method = "BFGS", control = list(fnscale = -1,maxit = maxit1, reltol = 1e-12)) #otimizacao da funcao, ou seja, maximizando
    
    opt <- tryCatch({optim(reg, loglik, escore, method = "BFGS", control = list(fnscale = -1,maxit = maxit1, reltol = 1e-12))},#, maxit = maxit1, reltol = 1e-12))}, 
                    error = function(e) {return("error")})
    
    if(opt[1] == "error")
    { 
      opt <- c()
      opt$conv <- 1
      opt$par <- rep(0,(q1+2))
    }
    if (opt$conv != 0)
    {
      warning("FUNCTION DID NOT CONVERGE!")
      opt <- tryCatch(optim(reg, loglik, method = "BFGS", control = list(fnscale = -1, maxit = maxit1, reltol = 1e-12)),error = function(e) return("error"))
      if(opt[1] == "error")
      { 
        opt <- c()
        opt$conv <- 1
        opt$par <- rep(0,(p1+2))
      }
      if (opt$conv != 0)
      {
        warning("FUNCTION DID NOT CONVERGE NEITHER WITH NUMERICAL GRADIENT!")
      }
    }
      
    z <- c()
    z$conv <- opt$conv
    coef <- (opt$par)[1:(p1+2)]
    names(coef)<-names_par
    z$coeff <- coef
    
    alpha <-coef[1]
    phi <- coef[2:(p1+1)]
    delta <- coef[p1+2]
    
    z$alpha <- alpha 
    z$phi <- phi 
    z$delta <- delta 
    
    errorhat<-rep(0,n)
    etahat<-rep(NA,n)
    
    for(i in (m+1):n)
    {
      etahat[i]<-alpha + (phi%*%ynew[i-ar])
      errorhat[i]<- ynew[i]-etahat[i]
    }
    muhat <- linkinv(etahat[(m+1):n])
    y_cut<-y[(m+1):n]
    
    z$fitted <- ts(c(rep(NA,m),muhat),start=start(y),frequency=frequency(y))
    z$etahat <- etahat
    z$errorhat <- errorhat
    
    
    # Fisher Information matrix
    
    mT <- diag(muhat)
    
    vII <- matrix(rep(1,(n-m)),ncol=1)
    rP <- P
    

    EW  <- diag(as.vector(-(delta^2/muhat^2))) %*% mT^2 
    
    EvD <- (1/muhat)*((-digamma(1+1/delta)) + digamma(1) +1) 
    
    ED <- (1/delta^2)*((digamma(1+1/delta)*(-digamma(1+1/delta)+2*digamma(1)+2))+(digamma(1)*(-digamma(1)-2)) - ((pi^2)/6) -1) 
    
    
    Kaa <- t(vII) %*% EW %*% vII 
    Kap <- t(vII) %*% EW %*% rP  
    Kad <- t(vII) %*% mT %*% EvD
    
    Kpa <- t(Kap)                     
    Kpp <- t(rP) %*% EW %*% rP
    Kpd <- t(rP) %*% mT %*% EvD
    
    Kda <- t(Kad)                     
    Kdp <- t(Kpd)                     
    Kdd <- (ED*n)
    
    K <- -rbind(
      cbind(Kaa,Kap,Kad),
      cbind(Kpa,Kpp,Kpd),
      cbind(Kda,Kdp,Kdd)
    )
    
    z$K <- K
    
    
    # Forecasting
    ynew_prev <- c(ynew,rep(NA,h1))
    y_prev[1:n] <- z$fitted
    
    for(i in 1:h1)
    {
      ynew_prev[n+i] <- alpha + (phi%*%ynew_prev[n+i-ar])
      y_prev[n+i] <- linkinv(ynew_prev[n+i])
    }
    
    
  }  
  
  
  ##### WEI-ARX MODEL #####  
  
  if(any(is.na(ar)==F) && any(is.na(ma)==T) && any(is.na(X)==F))
  {
    q1<-0
    beta_ini <- mqo[(p1+2):length(mqo)]
    reg <- c(alpha_phi_ini, delta_ini, beta_ini) 
    

    loglik <- function(z) 
    {
      alpha <- z[1]
      phi = z[2:(p1+1)] 
      delta <- z[p1+2]
      beta <- z[(p1+3):length(z)]
      
      error<-rep(0,n)
      eta<-rep(NA,n) 
      
      for(i in (m+1):n)
      {
        eta[i] <- alpha + X[i,]%*%as.matrix(beta) + (phi%*%(ynew[i-ar]-X[i-ar,]%*%as.matrix(beta))) 
        error[i] <- ynew[i]-eta[i] 
      }
      mu <- linkinv(eta[(m+1):n]) 
      y_cut<-y[(m+1):n] 
      
      
      ll <- suppressWarnings(log(dweibull(y_cut, delta, mu/(gamma(1+1/delta))))) 
      
      sum(ll) 
    } 
    
    #Analitical derivation
    escore <- function(z) 
    {
      alpha <- z[1]
      phi <- z[2:(p1+1)]
      delta <- z[p1+2]
      beta <- z[(p1+3):length(z)]
      
      error<- rep(0,n)
      eta<- rep(NA,n)
      
      for(i in (m+1):n)
      {
        eta[i]<- alpha + X[i,]%*%as.matrix(beta) + (phi%*%(ynew[i-ar]-X[i-ar,]%*%as.matrix(beta)))
        error[i]<- ynew[i]-eta[i] 
      }
      
      mu <- linkinv(eta[(m+1):n])
      y_cut<-y[(m+1):n]
      
      P <- matrix(rep(NA,(n-m)*p1),ncol=p1)
      for(i in 1:(n-m))
      {
        P[i,] <- ynew[i+m-ar] - X[i+m-ar,]%*%as.matrix(beta)
      }
      
      k1<- length(beta)
      M <- matrix(rep(NA,(n-m)*k1),ncol=k1)
      for(i in 1:(n-m))
      {
        for(j in 1:k1)
          M[i,j] <- X[i+m,j]-sum(phi*X[i+m-ar,j])
      }
      
      vI <- matrix(rep(1,(n-m)),ncol=1)
      rP <- P
      rM <- M
      
      mT <- diag(mu) 
      
      
      v <- -(delta/mu) + ((delta/mu)*(((y_cut*gamma(1+(1/delta)))/mu)^delta)) 
      
      Ualpha <- t(vI) %*% mT %*% v
      Uphi   <- t(rP) %*% mT %*% v
      A <- (log(gamma(1+(1/delta))))-((digamma(1+(1/delta)))/delta) 
      B <- ((((y_cut*gamma(1+(1/delta)))/mu)^delta)*((digamma(1+(1/delta)))-(delta*log((y_cut*gamma(1+(1/delta)))/mu))))/delta
      Udelta <- sum(1/delta -log(mu) +log(y_cut) + A + B)
      Ubeta  <- t(rM) %*% mT %*% v
      
      rval <- c(Ualpha,Uphi,Udelta,Ubeta)
    }
    #
    
    names_par <- c("alpha",n_phi,"delta",n_beta)
    
    opt <- tryCatch({optim(reg, loglik, escore, method = "BFGS", control = list(fnscale = -1,maxit = maxit1, reltol = 1e-12))},#, maxit = maxit1, reltol = 1e-12))}, 
                    error = function(e) {return("error")})
    
    if(opt[1] == "error")
    { 
      opt <- c()
      opt$conv <- 1
      opt$par <- rep(0,(q1+2))
    }
    if (opt$conv != 0)
    {
      warning("FUNCTION DID NOT CONVERGE!")
      opt <- tryCatch(optim(reg, loglik, method = "BFGS", control = list(fnscale = -1, maxit = maxit1, reltol = 1e-12)),error = function(e) return("error"))
      if(opt[1] == "error")
      { 
        opt <- c()
        opt$conv <- 1
        opt$par <- rep(0,(p1+2+ncol(X)))
      }
      if (opt$conv != 0)
      {
        warning("FUNCTION DID NOT CONVERGE NEITHER WITH NUMERICAL GRADIENT!")
      }
    }
    
    z <- c()
    z$conv <- opt$conv
    coef <- (opt$par)[1:(p1+2+ncol(X))]
    names(coef)<-names_par
    z$coeff <- coef
    
    alpha <-coef[1]
    phi <- coef[2:(p1+1)]
    delta <- coef[p1+2]
    beta <- coef[(p1+3):length(coef)]
    
    z$alpha <- alpha 
    z$phi <- phi 
    z$delta <- delta 

    errorhat<-rep(0,n)
    etahat<-rep(NA,n)
    
    for(i in (m+1):n)
    {
      etahat[i]<-alpha + X[i,]%*%as.matrix(beta) + (phi%*%(ynew[i-ar]-X[i-ar,]%*%as.matrix(beta)))
      errorhat[i]<- ynew[i]-etahat[i]
    }
    muhat <- linkinv(etahat[(m+1):n])
    y_cut<-y[(m+1):n]
    
    z$fitted <- ts(c(rep(NA,m),muhat),start=start(y),frequency=frequency(y))
    z$etahat <- etahat
    z$errorhat <- errorhat
    
    
    # Fisher information matrix
    
    P <- matrix(rep(NA,(n-m)*p1),ncol=p1)
    for(i in 1:(n-m))
    {
      P[i,] <- ynew[i+m-ar] - X[i+m-ar,]%*%as.matrix(beta)
    }
    
    k1<- length(beta)
    M <- matrix(rep(NA,(n-m)*k1),ncol=k1)
    for(i in 1:(n-m))
    {
      for(j in 1:k1)
        M[i,j] <- X[i+m,j]-sum(phi*X[i+m-ar,j])  
    }
    
    vII <- matrix(rep(1,(n-m)),ncol=1)
    rP <- P
    rM <- M
    
    mT <- diag(muhat)
    

    EW  <- diag(as.vector(-(delta^2/muhat^2))) %*% mT^2 
    
    EvD <- (1/muhat)*((-digamma(1+1/delta)) + digamma(1) +1) 
    
    ED <- (1/delta^2)*((digamma(1+1/delta)*(-digamma(1+1/delta)+2*digamma(1)+2))+(digamma(1)*(-digamma(1)-2)) - ((pi^2)/6) -1) 
    
    
    Kaa <- t(vII) %*% EW %*% vII 
    Kap <- t(vII) %*% EW %*% rP  
    Kad <- t(vII) %*% mT %*% EvD
    Kab <- t(vII) %*% EW %*% rM
    
    Kpa <- t(Kap)                     
    Kpp <- t(rP) %*% EW %*% rP
    Kpd <- t(rP) %*% mT %*% EvD
    Kpb <- t(rP) %*% EW %*% rM
    
    Kda <- t(Kad)                     
    Kdp <- t(Kpd)                     
    Kdd <- (ED*n)
    Kdb <- t(t(rM) %*% mT %*% EvD)
    
    Kba <- t(Kab)                     
    Kbp <- t(Kpb)                     
    Kbd <- t(Kdb)
    Kbb <- t(rM) %*% EW %*% rM
    
    
    K <- -rbind(
      cbind(Kaa,Kap,Kad,Kab),
      cbind(Kpa,Kpp,Kpd,Kpb),
      cbind(Kda,Kdp,Kdd,Kdb),
      cbind(Kba,Kbp,Kbd,Kbb)
    )
    
    z$K <- K
    
    
    # Forecasting
    ynew_prev <- c(ynew,rep(NA,h1))
    y_prev[1:n] <- z$fitted
    
    X_prev<- rbind(X,X_hat)
    

    for(i in 1:h1)
    {
      ynew_prev[n+i] <- alpha + X_prev[n+i,]%*%as.matrix(beta) + (phi%*%(ynew_prev[n+i-ar]-X_prev[n+i-ar,]%*%as.matrix(beta)))
      y_prev[n+i] <- linkinv(ynew_prev[n+i])
      errorhat[n+i] <- 0
    }

    
  }
  
  
  ##### WEI-MA MODEL #####
  
  if(any(is.na(ar)==T) && any(is.na(ma)==F) && any(is.na(X)==T))
  {
    #print("WEI-MA model",quote=F)
    p1<-0
    reg <- c(mqo, theta_ini, delta_ini) 
    
    loglik <- function(z) 
    {
      alpha <- z[1]
      theta = z[2:(q1+1)]
      delta <- z[q1+2]
      
      error<-rep(0,n) 
      eta<-rep(0,n) 
      
      for(i in (m+1):n)
      {
        eta[i] <- alpha + (theta%*%error[i-ma]) 
        error[i] <- ynew[i]-eta[i] 
      }
      mu <- linkinv(eta[(m+1):n]) 
      y_cut<-y[(m+1):n] 
      
      
      ll <- suppressWarnings(log(dweibull(y_cut, delta, mu/(gamma(1+1/delta))))) 
      
      sum(ll) 
    } 
    
    #Analitical derivate
    escore <- function(z) 
    {
      alpha <- z[1]
      theta <- z[2:(q1+1)]
      delta <- z[q1+2]
      
      error<- rep(0,n)
      eta<- rep(NA,n)
      
      for(i in (m+1):n)
      {
        eta[i]<- alpha + (theta%*%error[i-ma])
        error[i]<- ynew[i]-eta[i] 
      }
      
      mu <- linkinv(eta[(m+1):n])
      y_cut<-y[(m+1):n]
      
      Q <- matrix(rep(NA,(n-m)*q1),ncol=q1) 
      for(i in 1:(n-m))
      {
        Q[i,] <- error[i+m-ma]
      }
      

      deta.dalpha <- rep(0,n)
      deta.dtheta<- matrix(0, ncol=q1,nrow=n)
      
      for(i in (m+1):n)
      {
        deta.dalpha[i]<- 1 - theta%*%deta.dalpha[i-ma]
        deta.dtheta[i,]<- Q[(i-m),] - theta%*%deta.dtheta[i-ma,]
      }
      
      a <- deta.dalpha[(m+1):n]
      rQ <- deta.dtheta[(m+1):n,]
      
      mT <- diag(mu)
      
      v <- -(delta/mu) + ((delta/mu)*(((y_cut*gamma(1+(1/delta)))/mu)^delta))
      
      Ualpha <- t(a) %*% mT %*% v
      Utheta <- t(rQ) %*% mT %*% v
      A <- (log(gamma(1+(1/delta))))-((digamma(1+(1/delta)))/delta) 
      B <- ((((y_cut*gamma(1+(1/delta)))/mu)^delta)*((digamma(1+(1/delta)))-(delta*log((y_cut*gamma(1+(1/delta)))/mu))))/delta
      Udelta <- sum(1/delta -log(mu) +log(y_cut) + A + B)
      
      rval <- c(Ualpha,Utheta,Udelta)
    }

    
    names_par <- c("alpha",n_theta,"delta")
    
    
    opt <- tryCatch({optim(reg, loglik, escore, method = "BFGS", control = list(fnscale = -1,maxit = maxit1, reltol = 1e-12))},#, maxit = maxit1, reltol = 1e-12))}, 
                    error = function(e) {return("error")})
    
    if(opt[1] == "error")
      { 
      opt <- c()
      opt$conv <- 1
      opt$par <- rep(0,(q1+2))
    }
    
    if (opt$conv != 0)
    {
      warning("FUNCTION DID NOT CONVERGE!")
      opt <- tryCatch(optim(reg, loglik, method = "BFGS", control = list(fnscale = -1, maxit = maxit1, reltol = 1e-12)),error = function(e) return("error"))
      if(opt[1] == "error")
      { 
        opt <- c()
        opt$conv <- 1
        opt$par <- rep(0,(q1+2))
      }
      if (opt$conv != 0)
      {
        warning("FUNCTION DID NOT CONVERGE NEITHER WITH NUMERICAL GRADIENT!")
      }
    }
    
    z <- c()
    z$conv <- opt$conv
    coef <- (opt$par)[1:(q1+2)]
    names(coef)<-names_par
    z$coeff <- coef
    
    alpha <-coef[1]
    theta <- coef[2:(q1+1)]
    delta <- coef[q1+2]
    
    z$alpha <- alpha 
    z$theta <- theta 
    z$delta <- delta 
    
    errorhat<-rep(0,n)
    etahat<-rep(NA,n)
    
    for(i in (m+1):n)
    {
      etahat[i]<-alpha + (theta%*%errorhat[i-ma])
      errorhat[i]<- ynew[i]-etahat[i]
    }
    muhat <- linkinv(etahat[(m+1):n])
    y_cut<-y[(m+1):n]
    
    z$fitted <- ts(c(rep(NA,m),muhat),start=start(y),frequency=frequency(y))
    z$etahat <- etahat
    z$errorhat <- errorhat
    
    
    # Fischer information matrix
    
    Q <- matrix(rep(NA,(n-m)*q1),ncol=q1)
    for(i in 1:(n-m))
    {
      Q[i,] <- errorhat[i+m-ma]
    }
    
    deta.dalpha <- rep(0,n)
    deta.dtheta<- matrix(0, ncol=q1,nrow=n)
    
    for(i in (m+1):n)
    {
      deta.dalpha[i]<- 1 - theta%*%deta.dalpha[i-ma]
      deta.dtheta[i,]<- Q[(i-m),] - theta%*%deta.dtheta[i-ma,]
    }
    
    a <- deta.dalpha[(m+1):n]
    rQ <- deta.dtheta[(m+1):n,]
    
    mT <- diag(muhat)
    
    vI <- as.vector(rep(1,n-m))
    

    EW  <- diag(as.vector(-(delta^2/muhat^2))) %*% mT^2 
    
    EvD <- (1/muhat)*((-digamma(1+1/delta)) + digamma(1) +1) 
    
    ED <- (1/delta^2)*((digamma(1+1/delta)*(-digamma(1+1/delta)+2*digamma(1)+2))+(digamma(1)*(-digamma(1)-2)) - ((pi^2)/6) -1) 
    
    Kaa <- t(a) %*% EW %*% a 
    Kat <- t(a) %*% EW %*% rQ
    Kad <- t(a) %*% mT %*% EvD
    
    Kta <- t(Kat)                     
    Ktt <- t(rQ) %*% EW %*% rQ
    Ktd <- t(rQ) %*% mT %*% EvD
    
    Kda <- t(Kad)                     
    Kdt <- t(Ktd)                     
    Kdd <- (ED*n)
    
    K <- -rbind(
      cbind(Kaa,Kat,Kad),
      cbind(Kta,Ktt,Ktd),
      cbind(Kda,Kdt,Kdd)
    )
    
    z$K <- K
    
    
    # Forecasting
    ynew_prev <- c(ynew,rep(NA,h1))
    y_prev[1:n] <- z$fitted
    
    for(i in 1:h1)
    {
      ynew_prev[n+i] <- alpha + (theta%*%errorhat[n+i-ma])
      y_prev[n+i] <- linkinv(ynew_prev[n+i])
      errorhat[n+i] <- 0
    }
    
    
  } 
  
  
  ##### WEI-MAX MODEL #####  
  
  if(any(is.na(ar)==T) && any(is.na(ma)==F) && any(is.na(X)==F))
  {

    p1<-0
    beta_ini <- mqo[(2):length(mqo)]
    reg <- c(mqo[1], theta_ini, delta_ini, beta_ini)
    
    loglik <- function(z) 
    {
      alpha <- z[1]
      theta = z[2:(q1+1)]
      delta <- z[q1+2]
      beta <- z[(q1+3):length(z)]
      
      error<-rep(0,n) 
      eta<-rep(NA,n) 
      
      for(i in (m+1):n)
      {
        eta[i] <- alpha + X[i,]%*%as.matrix(beta) + (theta%*%error[i-ma]) 
        error[i] <- ynew[i]-eta[i] 
      }
      mu <- linkinv(eta[(m+1):n]) 
      y_cut<-y[(m+1):n] 
      
      
      ll <- suppressWarnings(log(dweibull(y_cut, delta, mu/(gamma(1+1/delta))))) 
      
      sum(ll) 
    } 
    
    #Analitical derivate
    escore <- function(z) 
    {
      alpha <- z[1]
      theta <- z[2:(q1+1)]
      delta <- z[q1+2]
      beta <- z[(q1+3):length(z)]
      
      error<- rep(0,n)
      eta<- rep(NA,n)
      
      for(i in (m+1):n)
      {
        eta[i]<- alpha + X[i,]%*%as.matrix(beta) + (theta%*%error[i-ma])
        error[i]<- ynew[i]-eta[i] 
      }
      
      mu <- linkinv(eta[(m+1):n])
      y_cut<-y[(m+1):n]
      
      Q <- matrix(rep(NA,(n-m)*q1),ncol=q1) 
      for(i in 1:(n-m))
      {
        Q[i,] <- error[i+m-ma]
      }
      
      k1<- length(beta)
      M <- matrix(rep(NA,(n-m)*k1),ncol=k1)
      for(i in 1:(n-m))
      {
        for(j in 1:k1)
          M[i,j] <- X[i+m,j]
      }
      
      #FB  recorrencias
      deta.dalpha <- rep(0,n)
      deta.dtheta<- matrix(0, ncol=q1,nrow=n)
      deta.dbeta<- matrix(0, ncol=k1,nrow=n)
      
      for(i in (m+1):n)
      {
        deta.dalpha[i]<- 1 - theta%*%deta.dalpha[i-ma]
        deta.dtheta[i,]<- Q[(i-m),] - theta%*%deta.dtheta[i-ma,]
        deta.dbeta[i,]<- M[(i-m),] - theta%*%deta.dbeta[i-ma,]
      }
      
      a <- deta.dalpha[(m+1):n]
      rQ <- deta.dtheta[(m+1):n,]
      rM <- deta.dbeta[(m+1):n,]
      
      mT <- diag(mu) 
      
      v <- -(delta/mu) + ((delta/mu)*(((y_cut*gamma(1+(1/delta)))/mu)^delta))
      
      Ualpha <- t(a) %*% mT %*% v
      Utheta <- t(rQ) %*% mT %*% v
      A <- (log(gamma(1+(1/delta))))-((digamma(1+(1/delta)))/delta) 
      B <- ((((y_cut*gamma(1+(1/delta)))/mu)^delta)*((digamma(1+(1/delta)))-(delta*log((y_cut*gamma(1+(1/delta)))/mu))))/delta
      Udelta <- sum(1/delta -log(mu) +log(y_cut) + A + B)
      Ubeta  <- t(rM) %*% mT %*% v
      
      rval <- c(Ualpha,Utheta,Udelta,Ubeta)
    }
    #
    
    names_par <- c("alpha",n_theta,"delta",n_beta)
    
    opt <- tryCatch({optim(reg, loglik, escore, method = "BFGS", control = list(fnscale = -1,maxit = maxit1, reltol = 1e-12))},#, maxit = maxit1, reltol = 1e-12))}, 
                    error = function(e) {return("error")})
    
    if(opt[1] == "error")
    { 
      opt <- c()
      opt$conv <- 1
      opt$par <- rep(0,(q1+2))
    }
    
    if (opt$conv != 0)
    {
      warning("FUNCTION DID NOT CONVERGE!")
      opt <- tryCatch(optim(reg, loglik, method = "BFGS", control = list(fnscale = -1, maxit = maxit1, reltol = 1e-12)),error = function(e) return("error"))
      if(opt[1] == "error")
      { 
        opt <- c()
        opt$conv <- 1
        opt$par <- rep(0,(q1+2+ncol(X)))
      }
      if (opt$conv != 0)
      {
        warning("FUNCTION DID NOT CONVERGE NEITHER WITH NUMERICAL GRADIENT!")
      }
    }
    
    z <- c()
    z$conv <- opt$conv
    coef <- (opt$par)[1:(q1+2+ncol(X))]
    names(coef)<-names_par
    z$coeff <- coef
    
    alpha <-coef[1]
    theta <- coef[2:(q1+1)]
    delta <- coef[q1+2]
    beta <- coef[(q1+3):length(coef)]
    
    z$alpha <- alpha 
    z$theta <- theta 
    z$delta <- delta 

    errorhat<-rep(0,n)
    etahat<-rep(NA,n)
    
    for(i in (m+1):n)
    {
      etahat[i]<-alpha + X[i,]%*%as.matrix(beta) + (theta%*%errorhat[i-ma])
      errorhat[i]<- ynew[i]-etahat[i]
    }
    muhat <- linkinv(etahat[(m+1):n])
    y_cut<-y[(m+1):n]
    
    z$fitted <- ts(c(rep(NA,m),muhat),start=start(y),frequency=frequency(y))
    z$etahat <- etahat
    z$errorhat <- errorhat
    
    
    # Fischer information matrix
    
    Q <- matrix(rep(NA,(n-m)*q1),ncol=q1)
    for(i in 1:(n-m))
    {
      Q[i,] <- errorhat[i+m-ma]
    }
    
    k1<-length(beta)
    M <- matrix(rep(NA,(n-m)*k1),ncol=k1)
    for(i in 1:(n-m))
    {
      for(j in 1:k1)
        M[i,j] <- X[i+m,j]
    }
    
    deta.dalpha <- rep(0,n)
    deta.dtheta<- matrix(0, ncol=q1,nrow=n)
    deta.dbeta<- matrix(0, ncol=k1,nrow=n)
    
    for(i in (m+1):n)
    {
      deta.dalpha[i]<- 1 - theta%*%deta.dalpha[i-ma]
      deta.dtheta[i,]<- Q[(i-m),] - theta%*%deta.dtheta[i-ma,]
      deta.dbeta[i,]<- M[(i-m),] - theta%*%deta.dbeta[i-ma,]
    }
    
    a <- deta.dalpha[(m+1):n]
    rQ <- deta.dtheta[(m+1):n,]
    rM <- deta.dbeta[(m+1):n,]
    
    mT <- diag(muhat)
    

    EW  <- diag(as.vector(-((delta^2)/(muhat^2)))) %*% mT^2 
    
    EvD <- (1/muhat)*((-digamma(1+1/delta)) + digamma(1) +1) 
    
    ED <- (1/delta^2)*((digamma(1+1/delta)*(-digamma(1+1/delta)+2*digamma(1)+2))+(digamma(1)*(-digamma(1)-2)) - ((pi^2)/6) -1) 
    
    Kaa <- t(a) %*% EW %*% a 
    Kat <- t(a) %*% EW %*% rQ
    Kad <- t(a) %*% mT %*% EvD
    Kab <- t(a) %*% EW %*% rM
    
    Kta <- t(Kat)                     
    Ktt <- t(rQ) %*% EW %*% rQ
    Ktd <- t(rQ) %*% mT %*% EvD
    Ktb <- t(rQ) %*% EW %*% rM
    
    Kda <- t(Kad)                     
    Kdt <- t(Ktd)                     
    Kdd <- (ED*n)
    Kdb <- t(t(rM) %*% mT %*% EvD)
    
    Kba <- t(Kab)                     
    Kbt <- t(Ktb)                     
    Kbd <- t(Kdb)
    Kbb <- t(rM) %*% EW %*% rM
    
    
    K <- -rbind(
      cbind(Kaa,Kat,Kad,Kab),
      cbind(Kta,Ktt,Ktd,Ktb),
      cbind(Kda,Kdt,Kdd,Kdb),
      cbind(Kba,Kbt,Kbd,Kbb)
    )
    
    z$K <- K
    
    
    # Forecasting
    ynew_prev <- c(ynew,rep(NA,h1))
    y_prev[1:n] <- z$fitted
    
    X_prev<- rbind(X,X_hat)
    
    for(i in 1:h1)
    {
      ynew_prev[n+i] <- alpha + X_prev[n+i,]%*%as.matrix(beta) + (theta%*%errorhat[n+i-ma])
      y_prev[n+i] <- linkinv(ynew_prev[n+i])
      errorhat[n+i] <- 0
    }
    
  } 
  
  
  ##### WEI-ARMA MODEL #####
  
  if(any(is.na(ar)==F) && any(is.na(ma)==F) && any(is.na(X)==T))  
  {

    reg <- c(mqo, theta_ini, delta_ini) 
    
    loglik <- function(z) 
    {
      alpha <- z[1]
      phi = z[2:(p1+1)] 
      theta = z[(p1+2):(p1+q1+1)]
      delta <- z[p1+q1+2]
      
      error<-rep(0,n) 
      eta<-rep(NA,n) 
      
      for(i in (m+1):n)
      {
        eta[i] <- alpha + (phi%*%ynew[i-ar]) + (theta%*%error[i-ma]) 
        error[i] <- ynew[i]-eta[i] 
      }
      mu <- linkinv(eta[(m+1):n]) 
      y_cut<-y[(m+1):n] 
      
      
      ll <- suppressWarnings(log(dweibull(y_cut, delta, mu/(gamma(1+(1/delta)))))) 
      
      sum(ll) 
    } 
    
    # Analitical derivate
    escore <- function(z) 
    {
      alpha <- z[1]
      phi <- z[2:(p1+1)]
      theta <- z[(p1+2):(p1+q1+1)]
      delta <- z[p1+q1+2]
      
      error<- rep(0,n)
      eta<- rep(NA,n)
      
      for(i in (m+1):n)
      {
        eta[i]<- alpha + (phi%*%ynew[i-ar]) + (theta%*%error[i-ma])
        error[i]<- ynew[i]-eta[i] 
      }
      
      mu <- linkinv(eta[(m+1):n])
      y_cut<-y[(m+1):n]
      
      Q <- matrix(rep(NA,(n-m)*q1),ncol=q1) 
      for(i in 1:(n-m))
      {
        Q[i,] <- error[i+m-ma]
      }
      

      deta.dalpha <- rep(0,n)
      deta.dphi <- matrix(0, ncol=p1,nrow=n)
      deta.dtheta<- matrix(0, ncol=q1,nrow=n)
      
      for(i in (m+1):n)
      {
        deta.dalpha[i]<- 1 - theta%*%deta.dalpha[i-ma]
        deta.dphi[i,]<- P[(i-m),] - theta%*%deta.dphi[i-ma,] 
        deta.dtheta[i,]<- Q[(i-m),] - theta%*%deta.dtheta[i-ma,]
      }
      
      a <- deta.dalpha[(m+1):n]
      rP <- deta.dphi[(m+1):n,]
      rQ <- deta.dtheta[(m+1):n,]
      
      mT <- diag(mu) 
      
      v <- -(delta/mu) + ((delta/mu)*(((y_cut*gamma(1+(1/delta)))/mu)^delta)) 
      
      Ualpha <- t(a) %*% mT %*% v
      Uphi   <- t(rP) %*% mT %*% v
      Utheta <- t(rQ) %*% mT %*% v
      A <- (log(gamma(1+(1/delta))))-((digamma(1+(1/delta)))/delta) 
      B <- ((((y_cut*gamma(1+(1/delta)))/mu)^delta)*((digamma(1+(1/delta)))-(delta*log((y_cut*gamma(1+(1/delta)))/mu))))/delta
      Udelta <- sum(1/delta -log(mu) +log(y_cut) + A + B)
      
      rval <- c(Ualpha,Uphi,Utheta,Udelta)
    }
    #
    
    names_par <- c("alpha",n_phi,n_theta,"delta")
    
    opt <- tryCatch({optim(reg, loglik, escore, method = "BFGS", control = list(fnscale = -1,maxit = maxit1, reltol = 1e-12))},#, maxit = maxit1, reltol = 1e-12))}, 
                    error = function(e) {return("error")})
    
    if(opt[1] == "error")
    { 
      opt <- c()
      opt$conv <- 1
      opt$par <- rep(0,(q1+2))
    } 
    if (opt$conv != 0)
    {
        warning("FUNCTION DID NOT CONVERGE!")
        opt <- tryCatch(optim(reg, loglik, method = "BFGS", control = list(fnscale = -1, maxit = maxit1, reltol = 1e-12)),error = function(e) return("error"))
        if(opt[1] == "error")
        { 
          opt <- c()
          opt$conv <- 1
          opt$par <- rep(0,(p1+q1+2))
        }
        if (opt$conv != 0)
        {
          warning("FUNCTION DID NOT CONVERGE NEITHER WITH NUMERICAL GRADIENT!")
        }
    }
    
    z <- c()
    z$conv <- opt$conv
    coef <- (opt$par)[1:(p1+q1+2)]
    names(coef)<-names_par
    z$coeff <- coef
    
    alpha <-coef[1]
    phi <- coef[2:(p1+1)]
    theta <- coef[(p1+2):(p1+q1+1)]
    delta <- coef[p1+q1+2]
    
    z$alpha <- alpha 
    z$phi <- phi 
    z$theta <- theta 
    z$delta <- delta 
    
    
    errorhat<-rep(0,n)
    etahat<-rep(NA,n)
    
    for(i in (m+1):n)
    {
      etahat[i]<-alpha + (phi%*%ynew[i-ar]) + (theta%*%errorhat[i-ma])
      errorhat[i]<- ynew[i]-etahat[i]
    }
    muhat <- linkinv(etahat[(m+1):n])
    y_cut<-y[(m+1):n]
    
    z$fitted <- ts(c(rep(NA,m),muhat),start=start(y),frequency=frequency(y))
    z$etahat <- etahat
    z$errorhat <- errorhat
    
    
    # Fischer information matrix
    
    Q <- matrix(rep(NA,(n-m)*q1),ncol=q1)
    for(i in 1:(n-m))
    {
      Q[i,] <- errorhat[i+m-ma]
    }
    
    deta.dalpha <- rep(0,n)
    deta.dphi <- matrix(0, ncol=p1,nrow=n)
    deta.dtheta<- matrix(0, ncol=q1,nrow=n)
    
    for(i in (m+1):n)
    {
      deta.dalpha[i]<- 1 - theta%*%deta.dalpha[i-ma]
      deta.dphi[i,]<- P[(i-m),] - theta%*%deta.dphi[i-ma,]
      deta.dtheta[i,]<- Q[(i-m),] - theta%*%deta.dtheta[i-ma,]
    }
    
    a <- deta.dalpha[(m+1):n]
    rP <- deta.dphi[(m+1):n,]
    rQ <- deta.dtheta[(m+1):n,]
    
    mT <- diag(muhat)
    
    g1 <- gamma(1+1/delta)
    
    
    W  <- diag(as.vector((delta/muhat^2)*(1-((delta+1)*((y_cut*g1)/muhat)^delta)))) %*% mT^2 
    
    vD <- (1/muhat)*(-1+((((y_cut*g1)/muhat)^delta)*((delta*log((y_cut*g1)/muhat))-(digamma(1+1/delta))+1))) 
    
    d1 <- -(1/delta^2) + (trigamma(1+1/delta))/delta^3
    d2 <- (delta^3)*(log((y_cut*g1)/muhat))^2
    d3 <- 2*(delta^2)*(digamma(1+1/delta))*log((y_cut*g1)/muhat)
    d4 <- delta*(digamma(1+1/delta))^2
    d5 <- trigamma(1+1/delta)
    d6 <- -(1/delta^3)*(((y_cut*g1)/muhat)^delta)*(d2-d3+d4+d5)
    D  <- diag(as.vector(d1+d6)) 
    
    
    EW  <- diag(as.vector(-(delta^2/muhat^2))) %*% mT^2 
    
    EvD <- (1/muhat)*((-digamma(1+1/delta)) + digamma(1) +1) 
    
    ED <- (1/delta^2)*((digamma(1+1/delta)*(-digamma(1+1/delta)+2*digamma(1)+2))+(digamma(1)*(-digamma(1)-2)) - ((pi^2)/6) -1)
    
    
    Kaa <- t(a) %*% EW %*% a 
    Kap <- t(a) %*% EW %*% rP   
    Kat <- t(a) %*% EW %*% rQ
    Kad <- t(a) %*% mT %*% EvD
    
    Kpa <- t(Kap)                     
    Kpp <- t(rP) %*% EW %*% rP
    Kpt <- t(rP) %*% EW %*% rQ
    Kpd <- t(rP) %*% mT %*% EvD
    
    Kta <- t(Kat)                     
    Ktp <- t(Kpt)                     
    Ktt <- t(rQ) %*% EW %*% rQ
    Ktd <- t(rQ) %*% mT %*% EvD
    
    Kda <- t(Kad)                     
    Kdp <- t(Kpd)                     
    Kdt <- t(Ktd)                     
    Kdd <- (ED*n)
    
    K <- -rbind(
      cbind(Kaa,Kap,Kat,Kad),
      cbind(Kpa,Kpp,Kpt,Kpd),
      cbind(Kta,Ktp,Ktt,Ktd),
      cbind(Kda,Kdp,Kdt,Kdd)
    )
    
    z$K <- K
    
    
    # Forecasting
    ynew_prev <- c(ynew,rep(NA,h1))
    y_prev[1:n] <- z$fitted
    
    for(i in 1:h1)
    {
      ynew_prev[n+i] <- alpha + (phi%*%ynew_prev[n+i-ar]) + (theta%*%errorhat[n+i-ma])
      y_prev[n+i] <- linkinv(ynew_prev[n+i])
      errorhat[n+i] <- 0
    }
    
    
  } 
  
  
  ##### WEI-ARMAX MODEL ######
  
  if(any(is.na(ar)==F) && any(is.na(ma)==F) && any(is.na(X)==F))
  {

    beta_ini <- mqo[(p1+2):length(mqo)]
    reg <- c(alpha_phi_ini, theta_ini, delta_ini, beta_ini)
    
    loglik <- function(z) 
    {
      alpha <- z[1]
      phi = z[2:(p1+1)] 
      theta = z[(p1+2):(p1+q1+1)]
      delta <- z[p1+q1+2]
      beta <- z[(p1+q1+3):length(z)]
      
      error<-rep(0,n) 
      eta<-rep(NA,n) 
      
      for(i in (m+1):n)
      {
        eta[i] <- alpha + X[i,]%*%as.matrix(beta) + (phi%*%(ynew[i-ar]-X[i-ar,]%*%as.matrix(beta))) + (theta%*%error[i-ma])
        error[i] <- ynew[i]-eta[i]
      }
      mu <- linkinv(eta[(m+1):n]) 
      y_cut<-y[(m+1):n] 
      
      
      ll <- suppressWarnings(log(dweibull(y_cut, delta, mu/(gamma(1+1/delta))))) 
      
      sum(ll) 
    } 
    
    #Analitical derivate
    escore <- function(z) 
    {
      alpha <- z[1]
      phi <- z[2:(p1+1)]
      theta <- z[(p1+2):(p1+q1+1)]
      delta <- z[p1+q1+2]
      beta <- z[(p1+q1+3):length(z)]
      
      error<- rep(0,n)
      eta<- rep(NA,n)
      
      for(i in (m+1):n)
      {
        eta[i]<- alpha + X[i,]%*%as.matrix(beta) + (phi%*%(ynew[i-ar]-X[i-ar,]%*%as.matrix(beta))) + (theta%*%error[i-ma])
        error[i]<- ynew[i]-eta[i] 
      }
      
      mu <- linkinv(eta[(m+1):n])
      y_cut<-y[(m+1):n]
      
      Q <- matrix(rep(NA,(n-m)*q1),ncol=q1) 
      for(i in 1:(n-m))
      {
        Q[i,] <- error[i+m-ma]
      }
      
      P <- matrix(rep(NA,(n-m)*p1),ncol=p1)
      for(i in 1:(n-m))
      {
        P[i,] <- ynew[i+m-ar] - X[i+m-ar,]%*%as.matrix(beta)
      }
      
      k1<- length(beta)
      M <- matrix(rep(NA,(n-m)*k1),ncol=k1)
      for(i in 1:(n-m))
      {
         for(j in 1:k1)
           M[i,j] <- X[i+m,j]-sum(phi*X[i+m-ar,j])  
        
      }
      
      deta.dalpha <- rep(0,n)
      deta.dphi <- matrix(0, ncol=p1,nrow=n)
      deta.dtheta<- matrix(0, ncol=q1,nrow=n)
      deta.dbeta<- matrix(0, ncol=k1,nrow=n)
      
      for(i in (m+1):n)
      {
        deta.dalpha[i]<- 1 - theta%*%deta.dalpha[i-ma]
        deta.dphi[i,]<- P[(i-m),] - theta%*%deta.dphi[i-ma,] 
        deta.dtheta[i,]<- Q[(i-m),] - theta%*%deta.dtheta[i-ma,]
        deta.dbeta[i,]<- M[(i-m),] - theta%*%deta.dbeta[i-ma,]
      }
      
      a <- deta.dalpha[(m+1):n]
      rP <- deta.dphi[(m+1):n,]
      rQ <- deta.dtheta[(m+1):n,]
      rM <- deta.dbeta[(m+1):n,]
      
      mT <- diag(mu) 
      
      v <- -(delta/mu) + ((delta/mu)*(((y_cut*gamma(1+(1/delta)))/mu)^delta))
      
      Ualpha <- t(a) %*% mT %*% v
      Uphi   <- t(rP) %*% mT %*% v
      Utheta <- t(rQ) %*% mT %*% v
      A <- (log(gamma(1+(1/delta))))-((digamma(1+(1/delta)))/delta) 
      B <- ((((y_cut*gamma(1+(1/delta)))/mu)^delta)*((digamma(1+(1/delta)))-(delta*log((y_cut*gamma(1+(1/delta)))/mu))))/delta
      Udelta <- sum(1/delta -log(mu) +log(y_cut) + A + B)
      Ubeta  <- t(rM) %*% mT %*% v
      
      rval <- c(Ualpha,Uphi,Utheta,Udelta,Ubeta)
    }

    
    names_par <- c("alpha",n_phi,n_theta,"delta",n_beta)
    
    
    opt <- tryCatch({optim(reg, loglik, escore, method = "BFGS", control = list(fnscale = -1,maxit = maxit1, reltol = 1e-12))},#, maxit = maxit1, reltol = 1e-12))}, 
                    error = function(e) {return("error")})
    
    if(opt[1] == "error")
    { 
      opt <- c()
      opt$conv <- 1
      opt$par <- rep(0,(q1+2))
    }
    
    if (opt$conv != 0)
    {
      warning("FUNCTION DID NOT CONVERGE!")
      opt <- tryCatch(optim(reg, loglik, method = "BFGS", control = list(fnscale = -1, maxit = maxit1, reltol = 1e-12)),error = function(e) return("error"))
      if(opt[1] == "error")
      { 
        opt <- c()
        opt$conv <- 1
        opt$par <- rep(0,(p1+q1+2+ncol(X)))
      }
      if (opt$conv != 0)
      {
        warning("FUNCTION DID NOT CONVERGE NEITHER WITH NUMERICAL GRADIENT!")
      }
    }
    
    z <- c()
    z$conv <- opt$conv
    coef <- (opt$par)[1:(p1+q1+2+ncol(X))]
    names(coef)<-names_par
    z$coeff <- coef
    
    alpha <-coef[1]
    phi <- coef[2:(p1+1)]
    theta <- coef[(p1+2):(p1+q1+1)]
    delta <- coef[p1+q1+2]
    beta <- coef[(p1+q1+3):length(coef)]
    
    z$alpha <- alpha 
    z$phi <- phi 
    z$theta <- theta 
    z$delta <- delta 
   
    errorhat<-rep(0,n)
    etahat<-rep(NA,n)
    
    for(i in (m+1):n)
    {
      etahat[i]<-alpha + X[i,]%*%as.matrix(beta) + (phi%*%(ynew[i-ar]-X[i-ar,]%*%as.matrix(beta))) + (theta%*%errorhat[i-ma])
      errorhat[i]<- ynew[i]-etahat[i]
    }
    muhat <- linkinv(etahat[(m+1):n])
    y_cut<-y[(m+1):n]
    
    z$fitted <- ts(c(rep(NA,m),muhat),start=start(y),frequency=frequency(y))
    z$etahat <- etahat
    z$errorhat <- errorhat
    
    
    # Fischer information matrix
    
    Q <- matrix(rep(NA,(n-m)*q1),ncol=q1)
    for(i in 1:(n-m))
    {
      Q[i,] <- errorhat[i+m-ma]
    }
    
    P <- matrix(rep(NA,(n-m)*p1),ncol=p1)
    for(i in 1:(n-m))
    {
      P[i,] <- ynew[i+m-ar] - X[i+m-ar,]%*%as.matrix(beta)
    }
    
    k1<-length(beta)
    M <- matrix(rep(NA,(n-m)*k1),ncol=k1)
    for(i in 1:(n-m))
    {
      for(j in 1:k1)
         M[i,j] <- X[i+m,j]-sum(phi*X[i+m-ar,j])
    }
    
    deta.dalpha <- rep(0,n)
    deta.dphi <- matrix(0, ncol=p1,nrow=n)
    deta.dtheta<- matrix(0, ncol=q1,nrow=n)
    deta.dbeta<- matrix(0, ncol=k1,nrow=n)
    
    for(i in (m+1):n)
    {
      deta.dalpha[i]<- 1 - theta%*%deta.dalpha[i-ma]
      deta.dphi[i,]<- P[(i-m),] - theta%*%deta.dphi[i-ma,]
      deta.dtheta[i,]<- Q[(i-m),] - theta%*%deta.dtheta[i-ma,]
      deta.dbeta[i,]<- M[(i-m),] - theta%*%deta.dbeta[i-ma,]
    }
    
    a <- deta.dalpha[(m+1):n]
    rP <- deta.dphi[(m+1):n,]
    rQ <- deta.dtheta[(m+1):n,]
    rM <- deta.dbeta[(m+1):n,]
    
    
    mT <- diag(muhat)
    

    EW  <- diag(as.vector(-(delta^2/muhat^2))) %*% mT^2 
    
    EvD <- (1/muhat)*((-digamma(1+1/delta)) + digamma(1) +1) 
    
    ED <- (1/delta^2)*((digamma(1+1/delta)*(-digamma(1+1/delta)+2*digamma(1)+2))+(digamma(1)*(-digamma(1)-2)) - ((pi^2)/6) -1) 
    
    Kaa <- t(a) %*% EW %*% a 
    Kap <- t(a) %*% EW %*% rP   
    Kat <- t(a) %*% EW %*% rQ
    Kad <- t(a) %*% mT %*% EvD
    Kab <- t(a) %*% EW %*% rM
    
    Kpa <- t(Kap)                     
    Kpp <- t(rP) %*% EW %*% rP
    Kpt <- t(rP) %*% EW %*% rQ
    Kpd <- t(rP) %*% mT %*% EvD
    Kpb <- t(rP) %*% EW %*% rM
    
    Kta <- t(Kat)                     
    Ktp <- t(Kpt)                     
    Ktt <- t(rQ) %*% EW %*% rQ
    Ktd <- t(rQ) %*% mT %*% EvD
    Ktb <- t(rQ) %*% EW %*% rM
    
    Kda <- t(Kad)                     
    Kdp <- t(Kpd)                     
    Kdt <- t(Ktd)                     
    Kdd <- (ED*n)
    Kdb <- t(t(rM) %*% mT %*% EvD)
    
    Kba <- t(Kab)                     
    Kbp <- t(Kpb)                     
    Kbt <- t(Ktb)                     
    Kbd <- t(Kdb)
    Kbb <- t(rM) %*% EW %*% rM
    
    
    K <- -rbind(
      cbind(Kaa,Kap,Kat,Kad,Kab),
      cbind(Kpa,Kpp,Kpt,Kpd,Kpb),
      cbind(Kta,Ktp,Ktt,Ktd,Ktb),
      cbind(Kda,Kdp,Kdt,Kdd,Kdb),
      cbind(Kba,Kbp,Kbt,Kbd,Kbb)
    )
    
    z$K <- K
    
    
    # Forecasting
    ynew_prev <- c(ynew,rep(NA,h1))
    y_prev[1:n] <- z$fitted
    
    X_prev<- rbind(X,X_hat)
    
    for(i in 1:h1)
    {
      ynew_prev[n+i] <- alpha + X_prev[n+i,]%*%as.matrix(beta) + (phi%*%(ynew_prev[n+i-ar]-X_prev[n+i-ar,]%*%as.matrix(beta) )) + (theta%*%errorhat[n+i-ma])
      y_prev[n+i] <- linkinv(ynew_prev[n+i])
      errorhat[n+i] <- 0
    }
    
  } 
  
  z$serie <- y
  z$wei_arma <- names_par
  z$forecast <- y_prev[(n+1):(n+h1)]

  
  
  ##### RESIDUAL DIAGNOSTIC AND ANALYSIS ######
  
  # residuals
  var_y <- ((z$fitted/(gamma(1+1/delta)))^2)*((gamma(1+2/delta))-((gamma(1+1/delta))^2))
  
  z$resid1 <- as.vector((y-z$fitted)/sqrt(var_y))[(m+1):n] # standardized
  
  z$resid2 <- as.vector(qnorm(pweibull(y[(m+1):n],z$delta,z$fitted[(m+1):n]/(gamma(1+1/delta))))) # quantile residuals
  
  if(resid==1) residc <- z$resid1
  if(resid==2) residc <- z$resid2
  
  #p-values
  Kchol<- tryCatch(chol(z$K), error = function(e) return("error"), warning = function(o) return("error"))
  
  if(Kchol[1] == "error")
  { 
    z$vcov <- NA
    stderror <-rep(NA,length(z))
    z$stderror <- stderror
    z$zstat <- rep(NA,length(z))
    z$pvalues <- rep(NA,length(z))
    warning("We have problems with information matrix inversion!")
    print(z$stderror)
    
  }else{
    vcov <- try(chol2inv(Kchol))
    z$vcov <- vcov
    stderror <- sqrt(diag(z$vcov))
    z$stderror <- stderror
    z$zstat <- abs(z$coef/stderror)
    z$pvalues <- 2*(1 - pnorm(z$zstat))
  }
  
  model_presentation <- cbind(round(z$coef,4),round(z$stderror,4),round(z$zstat,4),round(z$pvalues,4))
  colnames(model_presentation)<-c("Estimate","Std. Error","z value","Pr(>|z|)")
  
  z$model <- model_presentation
  z$link <- link
  
  
  #trend
  library(trend)
  mk <- mk.test(y)
  smk <- smk.test(y)

  
  z$trend <- rbind(mk$p.value,smk$p.value)

  #aic e bic
  z$loglik <- opt$value*(n/(n-m))
  z$counts <- as.numeric(opt$counts[1])
  
  if(any(is.na(X)==F))
  {
    z$aic <- -2*z$loglik+2*(p1+q1+2+length(beta))
    z$bic <- -2*z$loglik+log(n)*(p1+q1+2+length(beta))
  }else{
    z$aic <- -2*z$loglik+2*(p1+q1+2)
    z$bic <- -2*z$loglik+log(n)*(p1+q1+2)
  }
 
  
  # graphics and analysis
  if(diagn==0)  
  { 
    
    print(model_presentation)
    print(" ",quote=F)
    print(c("Log-likelihood:",round(z$loglik,4)),quote=F)
    print(c("Number of iterations in BFGS optim:",z$counts),quote=F)
    print(c("AIC:",round(z$aic,4)," BIC:",round(z$bic,4)),quote=F)
    
    print("Residuals:",quote=F)
    print(summary(residc))
    
    
    #residuals graphic
    t<-seq(-5,n+6,by=1)
    
    par(mfrow=c(1,1))
    par(mar=c(2.8, 2.7, 1.2, 1)) 
    par(mgp=c(1.7, 0.45, 0))
    
  
    plot(residc,main=" ",xlab="Index",ylab="Residuals", pch = "+",ylim=c(-4,4))
    lines(t,rep(-3,n+12),lty=2,col=1)
    lines(t,rep(3,n+12),lty=2,col=1)
    lines(t,rep(-2,n+12),lty=3,col=1)
    lines(t,rep(2,n+12),lty=3,col=1)

    
    max_y<- max(c(z$fitted,y),na.rm=T)
    min_y<- min(c(z$fitted,y),na.rm=T)
    plot(as.vector(z$fitted), as.vector(y), main=" ", pch = "+",
         xlab="Adjusted values",ylab="Observed values",
         xlim=c(0.95*min_y,max_y*1.05),
         ylim=c(0.95*min_y,max_y*1.05))
    lines(c(-0.2,1.2),c(-0.2,1.2),lty=2)
    
    densidade<-density(residc,na.rm=T)
    plot(densidade,ylab="density",main=" ")
    lines(densidade$x,dnorm(densidade$x),lty=2)
    legend("topleft",c("Fitted distribution","Standard normal"),
           pt.bg="white", lty=c(1,2), bty="n")
    
    
    acf(residc,ylab="ACF",xlab="lag")


    pacf(residc,ylab="PACF",xlab="lag") 

    
    max_r<- max(residc,na.rm=T)
    min_r<- min(residc,na.rm=T)
    

    qqnorm(residc, pch = "+",
           xlim=c(0.95*min_r,max_r*1.05),
           ylim=c(0.95*min_r,max_r*1.05),
           main="",xlab="Normal quantiles",ylab="Empirical quantiles")
    lines(c(-10,10),c(-10,10),lty=2)

    
    #ts graphic
    par(mfrow=c(1,1))
    plot(y,type="l",ylab="Serie",xlab="Time")
    lines(z$fitted,col="red")
    
    fim<-end(y)[1]+end(y)[2]/12
    
    y_prev <- ts(y_prev, start=start(y), frequency=frequency(y))
    par(mfrow=c(1,1))
    
    
    plot(y_prev,type="l",col="red", ylim=c(min(y),max(y)),ylab="Stremflow (m³/s)",xlab="Time")
    abline(v=fim,lty=2)
    lines(y)
  }
  
  if(diagn==1)  
  { 
    
    print(model_presentation)
    print(" ",quote=F)
    print(c("Log-likelihood:",round(z$loglik,4)),quote=F)
    print(c("Number of iterations in BFGS optim:",z$counts),quote=F)
    print(c("AIC:",round(z$aic,4)," BIC:",round(z$bic,4)),quote=F)
    
    print("Residuals:",quote=F)
    print(summary(residc))
    
    
    #residuals graphic
    t<-seq(-5,n+6,by=1)

    
    plot(residc,main=" ",xlab="Index",ylab="Residuals", pch = "+",ylim=c(-4,4))
    lines(t,rep(-3,n+12),lty=2,col=1)
    lines(t,rep(3,n+12),lty=2,col=1)
    lines(t,rep(-2,n+12),lty=3,col=1)
    lines(t,rep(2,n+12),lty=3,col=1)
    
    max_y<- max(c(z$fitted,y),na.rm=T)
    min_y<- min(c(z$fitted,y),na.rm=T)
    
    plot(as.vector(z$fitted), as.vector(y), main=" ", pch = "+",
         xlab="Adjusted values",ylab="Observed values",
         xlim=c(0.95*min_y,max_y*1.05),
         ylim=c(0.95*min_y,max_y*1.05))
    lines(c(-0.2,1.2),c(-0.2,1.2),lty=2)
    
    densidade<-density(residc,na.rm=T)
    plot(densidade,ylab="density",main=" ")
    lines(densidade$x,dnorm(densidade$x),lty=2)
    legend("topleft",c("Fitted distribution","Standard normal"),
           pt.bg="white", lty=c(1,2), bty="n")
    
    acf(residc,ylab="ACF",xlab="lag")
    pacf(residc,ylab="PACF",xlab="lag") 
    
    max_r<- max(residc,na.rm=T)
    min_r<- min(residc,na.rm=T)
    
    qqnorm(residc, pch = "+",
           xlim=c(0.95*min_r,max_r*1.05),
           ylim=c(0.95*min_r,max_r*1.05),
           main="",xlab="Normal quantiles",ylab="Empirical quantiles")
    lines(c(-10,10),c(-10,10),lty=2)
    
    #ts graphic
    par(mfrow=c(1,1))
    plot(y,type="l",ylab="Serie",xlab="Time")
    lines(z$fitted,col="red")
    
    fim<-end(y)[1]+end(y)[2]/12
    
    y_prev <- ts(y_prev, start=start(y), frequency=frequency(y))
    par(mfrow=c(1,1))
    
    
    plot(y_prev,type="l",col="red", ylim=c(min(y),max(y)),ylab="Stremflow (m³/s)",xlab="Time")
    abline(v=fim,lty=2)
    lines(y)
    
    
    #PDF file
    
    pdf(file = "res_residual.pdf", width=5, height=4)
    par(mfrow=c(1,1))
    par(mar=c(2.8, 2.7, 1, 1)) 
    par(mgp=c(1.7, 0.45, 0))
    par(cex.axis =1.25)
    par(cex.lab =1.25)
    plot(residc,main=" ",xlab="Index",ylab="Residuals", pch = "+",ylim=c(-4,4))
    lines(t,rep(-3,n+12),lty=2,col=1)
    lines(t,rep(3,n+12),lty=2,col=1)
    lines(t,rep(-2,n+12),lty=3,col=1)
    lines(t,rep(2,n+12),lty=3,col=1)
    dev.off()
    
    pdf(file = "res_acf.pdf", width=5, height=4)
    par(mfrow=c(1,1))
    par(mar=c(2.8, 2.7, 1, 1)) 
    par(mgp=c(1.7, 0.45, 0))
    par(cex.axis =1.25)
    par(cex.lab =1.25)
    acf(residc,ylab="ACF",xlab="lag") 
    dev.off()
    
    pdf(file = "res_pacf.pdf", width=5, height=4)
    par(mfrow=c(1,1))
    par(mar=c(2.8, 2.7, 1, 1)) 
    par(mgp=c(1.7, 0.45, 0))
    par(cex.axis =1.25)
    par(cex.lab =1.25)
    pacf(residc,ylab="PACF",xlab="lag") 
    dev.off()
    
    pdf(file = "res_quantil.pdf", width=5, height=4)
    par(mfrow=c(1,1))
    par(mar=c(2.8, 2.7, 1, 1)) 
    par(mgp=c(1.7, 0.45, 0))
    par(cex.axis =1.25)
    par(cex.lab =1.25)
    qqnorm(residc, pch = "+",
           xlim=c(0.95*min_r,max_r*1.05),
           ylim=c(0.95*min_r,max_r*1.05),
           main="",xlab="Normal quantiles",ylab="Empirical quantiles")
    lines(c(-10,10),c(-10,10),lty=2)
    dev.off()
    }
  
  
  return(z) 
  
  
} 

