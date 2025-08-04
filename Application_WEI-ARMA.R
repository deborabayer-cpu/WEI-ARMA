# ############################################################################ #
# ############################################################################ #
#                           WEI-ARMA MODEL APPLICATION                         #
# ############################################################################ #
# ############################################################################ #

# •	Name of software: Wei-ARMA model application
# •	Developers: Débora M. Bayer, Júlia Konrad, Bruna G. Palm and Fábio Bayer
# •	Contact: debora.bayer@ufsm.br, juliabkonrad@gmail.com, bruna.palm@bth.se 
# and bayer@ufsm.br. 
# •	Date first available: August 4, 2025
# •	Software required: R Project 
# •	Program language: R


#PACKAGES
library(forecast)
library(trend)
library(moments)
library(hydroGOF)

# ---------------------------------------------------------------------------- #
#                             DATA INFORMATION                                 #
# ---------------------------------------------------------------------------- #

data_stream<-read.table("Data_Series.txt", header=T)
attach(data_stream)

type<-4  # 4-meam streamflow, 3-min streamflow, 2-max streamflow
year<-2010 # starting year of the streamflow data series
month<-1 # starting month of the streamflow data series
ht<-12  # forecast horizon
year_for<-2019 # starting year of the streamflow data series forecast
month_for<-1 # starting month of the streamflow data series forecast

#ts - monthly streamflow
yt <-ts(data_stream[,type], start = c(year,month), frequency = 12)
plot(yt)

length(yt)
n<-length(yt)

# ############################################################################ #
#                           ESTIMATION AND FORECAST                            #
# ############################################################################ #

#estimation series
y<-ts(data_stream[1:(n-ht),type], start = c(year,month), frequency = 12)

#forecast series
y_for<-ts(data_stream[(n-(ht-1)):(n),type], start = c(year_for,month_for), frequency = 12)

# ---------------------------------------------------------------------------- #
#                                    Covariate                                 #
# ---------------------------------------------------------------------------- #
m<-3 #change the phase of the seasonal wave - cosine
n_est<-length(y)

t <- (1+m):(n_est+m) # in sample
t_hat <- (n_est+1+m):(n_est+ht+m) # out of sample

# deterministic seasonality
C<-cos(2*pi*t/12) # in sample
C_hat<-cos(2*pi*t_hat/12) # out of sample

# deterministic trend
xn1<-1+((n_est-1)*0.1)
xn2<-xn1+0.1
xn3<-xn2+((ht-1)*0.1)
trend<- seq(1,xn1,by=0.1)
trend_hat<- seq(xn2,xn3,by=0.1)

#matrix of covariates
mX<-cbind(C,trend) # in sample
mX_hat<-cbind(C_hat,trend_hat) # out of sample

# ---------------------------------------------------------------------------- #
#                                    Wei-ARMA                                  #
# ---------------------------------------------------------------------------- #

# Estimation and forecast
source("wei_arma.R")
fit1<-wei_arma(y,ar=c(1),ma=NA,h=ht,X=mX,X_hat=mX_hat,diagn=1,resid=2) 

wfitted<-fit1$fitted
wforecast<-fit1$forecast
wforecast<-ts(wforecast, start = c(year_for, month_for), frequency=frequency(y))

# Residual analysis
# Ljung-Box test
fit1_ljung<-Box.test(fit1$resid2, type = "Ljung-Box")
fit1_pvalor_ljung<-fit1_ljung$p.value
if(fit1_pvalor_ljung<0.05)
{
  "H0 is rejected - the data is correlated"
}else{"H0 is not rejected - the data is not correlated"}
fit1_ljung

# ---------------------------------------------------------------------------- #
#                                    Accuracy                                  #
# ---------------------------------------------------------------------------- #

#estimation accuracy
mse<-mean((y-wfitted)^2,na.rm=T)
rmse<-sqrt(mse)
mae<-mean(abs(y-wfitted),na.rm=T)
mape<-100*mean(abs(y-wfitted)/y,na.rm=T)
mase<-mean((y-wfitted)/mae,na.rm = T)
ns<-1-(sum((y-wfitted)^2,na.rm=TRUE)/sum((y-mean(y))^2))

#forecast accuracy
mse_f<-mean((y_for-wforecast)^2,na.rm=T)
mape_f<-100*mean(abs(y_for-wforecast)/y_for,na.rm=T)
ns_f<-1-(sum((y_for-wforecast)^2,na.rm=TRUE)/sum((y_for-mean(y_for))^2))

print(c("Wei_ARMA", "Accuracy","MSE=",mse,"RMSE=",rmse,"MAE=",mae,"MAPE=",mape,
        "MASE=",mase,"ns=", ns ,"MSE_for=",mse_f,"MAPE_for=",mape_f,"ns_for=", ns_f))



