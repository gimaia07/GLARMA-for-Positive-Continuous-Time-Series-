install.packages("astsa")
library(astsa)

# Veja os conjuntos de dados disponíveis
data(package = "astsa")

data(cmort)  # Cardiovascular mortality
data(tempr)   # Temperature
data(part)   # Particulate pollution (particulates)

 

# Combine em um data frame
dados <- data.frame(
  cmort = cmort,
  tempr = tempr,
  part = part
)
colnames(dados) = c("Mortality","Temperature","Particulates")

head(dados)

pairs(dados,
      panel = function(x, y) {
        points(x, y, pch = 20, col = "gray50")          # pontos
        lines(lowess(x, y), col = "red", lwd = 2)       # curva loess
      })

p1 <- ggplot(dados, aes(x = Temperature, y = Mortality)) +
  geom_point() +                             # Adiciona os pontos
  geom_smooth(method = "loess", color = "red", se = FALSE) +  # Adiciona a curva
  labs(x = "Temperature", y = "Mortality") + theme_minimal()

p2 <- ggplot(dados, aes(x = Particulates, y = Mortality)) +
  geom_point() +
  geom_smooth(method = "loess", color = "red", se = FALSE) +
  labs(x = "Particulates", y = " Mortality") + theme_minimal()

library(patchwork)
p1 + p2 + plot_annotation(tag_levels = "a")



plot(dados$tempr,dados$cmort)
plot(dados$tempr,dados$part)

mort <- dados$cmort
temp <- dados$tempr
pm10 <- dados$part
n = 508
t = 1:n
x1 = t/n
x2 = cos(2*pi*t/7)
x3 = sin(2*pi*t/7)

mort1 <- mort[1:488]
temp1 <- temp[1:488]
pm101 <- pm10[1:488]
x11 <- x1[1:488]
library(mgcv)
ajust_gam <- gam( mort1 ~ x11 + pm101 + s(temp1),family=Gamma(link="log"))
acf(ajust_gam$residuals,main="")
pacf(ajust_gam$residuals,main="")

dadostot <- data.frame(mort,x1,pm10,temp)
xajust <- dadostot[1:488,]
xprev <- dadostot[489:508,]
ajust_gam <- gam( mort ~ x1 + pm10 + s(temp),family=Gamma(link="log"),data=xajust)
prev_gam <- predict(ajust_gam,newdata=xprev)
bi <- as.numeric(prev_gam)

bi <- NULL
init = 488
fim = 508

for (s in init:(fim-1)) {
  xajust <- dadostot[1:s,]
  xprev <- dadostot[s+1,]
  ajust_gam <- gam( mort ~ x1 + pm10 + s(temp),family=Gamma(link="log"),data=xajust)
  prev_gam <- predict(ajust_gam,newdata=xprev)
  bi[s] <- as.numeric(prev_gam)
}

Yreal <- mort[489:508] 
aux <- Yreal - bi[489:508]

SMSE <- mean(aux^2)
MAE <- mean(abs(aux))
MAPE <- mean(abs(aux/Yreal))

a <- predict.gam(ajust_gam, newdata = xprev, type = "response")

logLik_val <- as.numeric(logLik(ajust_gam))
k <- sum(ajust_gam$edf)
n <- length(mort1)

BIC_gam <- -2*logLik_val + k*log(n)

HQC.gam<-2*logLik_val+log(log(n))*k

ajust_gam$aic

ajust_gam <- gam( mort1 ~ x11 + pm101 + s(temp1),family=inverse.gaussian(link="log"))
acf(ajust_gam$residuals,main="")
pacf(ajust_gam$residuals,main="")


##########################ajuste GLARMA

################GAMMA
Like <- function(Parametros, y, nb, np, nq, ind,x) {
  
  n     <- length(y)
  b1 <- as.matrix(Parametros[1:nb])
  
  if (np>0) {
    fi <- Parametros[(1+nb):(nb+np)]
  }
  if (nq>0) {
    teta <- Parametros[(nb+np+1):(length(Parametros)-1)]
  }
  nu <- Parametros[length(Parametros)]
  
  # Cálculo de Z, W, mi e Erro dados os parâmetros fornecidos
  z    <- rep(0, n)
  w    <- rep(0, n)
  mi   <- rep(0, n)
  erro <- rep(0, n)
  
  w[1]    <- x[1,]%*%b1
  mi[1]   <- exp(w[1])
  # Usando Deviance residuals
  #	  if(y[1]==0){erro[1] = (sign(y[1]-mi[1]))*sqrt(2*(mi[1]-y[1]))}
  #        if(y[1]>0){erro[1] = (sign(y[1]-mi[1])*sqrt(2*(y[1]*log(y[1]/mi[1]+0.0001)-(y[1]-mi[1]))))} 
  # Usando residuos de Pearson
  #erro[1] <- (y[1] - mi[1])/(mi[1]^lamb)
  erro[1] <- (y[1] - mi[1])/(mi[1])
  L <- nu*log(nu/mi[1]) - log(gamma(nu)) +(nu-1)*log(y[1]) - (nu/mi[1])*y[1]
  
  for (t in 2:n) {
    if (np>0) {
      for (k in 1:min(c(np,(t-1)))) {
        z[t]<-z[t] + fi[k]*(z[t-k]+erro[t-k])
      }
    }
    if (nq>0) {
      for (k in 1:min(c(nq,(t-1)))) {
        z[t] <- z[t] + teta[k]*(erro[t-k])
      }
    }	
    w[t]    <- x[t,]%*%b1 + z[t]
    mi[t]   <- exp(w[t])
    # Usando Deviance residuals
    #	  if(y[t]==0){erro[t] = (sign(y[t]-mi[t]))*sqrt(2*(mi[t]-y[t]))}
    #        if(y[t]>0){erro[t] = (sign(y[t]-mi[t])*sqrt(2*(y[t]*log(y[t]/mi[t]+0.0001)-(y[t]-mi[t]))))} 
    # Usando residuos de Pearson
    erro[t] <- (y[t] - mi[t])/(mi[t])
    L <- L + nu*log(nu/mi[t]) - log(gamma(nu)) +(nu-1)*log(y[t]) - (nu/mi[t])*y[t]
  }
  
  valores = cbind(mi,z,erro)
  
  L=L*(-1)
  if(ind==0)return(L)
  
  if(ind==1)return(valores)
  
  #valores = cbind(L, NL)
  #return(valores)
  
} # Fim da função

####Inverse Gaussian 

Like <- function(Parametros, y, nb, np, nq, x,Ind) {
  
  n     <- length(y)
  
  if (nb>0) {
    beta <- as.matrix(Parametros[1:nb])
  }
  if (np>0) {
    fi <- Parametros[(1+nb):(length(Parametros)-1)]
  }
  if (nq>0) {
    theta <- Parametros[(1+nb):(length(Parametros)-1)]
  }
  nu <- Parametros[length(Parametros)]
  
  # Cálculo de z, w, mi e erro dados os parâmetros fornecidos
  
  z    <- rep(0, n)
  w    <- rep(0, n)
  mi   <- rep(0, n)
  erro <- rep(0, n)
  
  if (nb==1) {
    w[1] = beta[1]
  }
  if (nb>1) {
    w[1] = x[1,]%*%beta
  }
  mi[1]   <- exp(w[1])
  
  # Usando residuos de Pearson
  erro[1] <- (y[1] - mi[1])/sqrt(mi[1]^3)
  L <- 0.5*log(nu) - (nu*(y[1]- mi[1])^2)/(2*(mi[1])^2*y[1]) - 0.5*log(2*pi*y[1]^3)
  
  for (t in 2:n) {
    if (np>0) {
      for (k in 1:min(c(np,(t-1)))) {
        z[t]<-z[t] + fi[k]*(z[t-k] + erro[t-k])
      }
    }
    if (nq>0) {
      for (k in 1:min(c(nq,(t-1)))) {
        z[t]<-z[t] + theta[k]*(erro[t-k])
      }
    }
    if (nb==0) {
      w[t] = z[t]
    }
    if (nb==1) {
      w[t] = beta[1] + z[t]
    }
    if (nb>1) {
      w[t] =  x[t,]%*%beta + z[t]
    }
    mi[t]   <- exp(w[t])
    # Usando residuos de Pearson
    erro[t] <- (y[t] - mi[t])/sqrt(mi[t]^3)
    L <- L + 0.5*log(nu) - (nu*(y[t]- mi[t])^2)/(2*(mi[t])^2*y[t])- 0.5*log(2*pi*y[t]^3)
    #obj[t]=L
  }
  valores = cbind(mi,z,erro)
  
  L=L*(-1)
  if(ind==0)return(L)
  
  if(ind==1)return(valores)
  
} # Fim da função Like


XR = ns(temp1,df=9)

X1r = XR[,1]
X2r = XR[,2]
X3r = XR[,3]
X4r = XR[,4]
X5r = XR[,5]
X6r = XR[,6]
X7r = XR[,7]
X8r = XR[,8]
X9r = XR[,9]

nu = (var(mort1) + (mean(mort1))^2)/(var(mort1))
nu = 1/5.477823e-05

X = cbind(1,x11,pm101, X1r,X2r,X3r,X4r,X5r,X6r,X7r,X8r,X9r)

ajust_glm <- glm(mort1~x11+pm101+X1r+X2r+X3r+X4r+X5r+X6r+X7r+X8r+X9r,family=inverse.gaussian(link="log"))

nb=ncol(X)	# N mero de covariaveis
np=2	# Numero de componentes AR
nq=0	# Numero de componentes MA
nu = 1/5.446433e-05
nu = (var(mort1) + (mean(mort1))^2)/(var(mort1))


ParametrosV = c(ajust_gam$coefficients,rep(0,np+nq),nu)
ParametrosV = c(ajust_glm$coefficients,rep(0,np+nq),nu)

ind=0
est1 = nlm(Like, ParametrosV, hessian=TRUE, mort1, nb, np,nq,ind,X)
est1 = nlm(Like, ParametrosV, hessian=TRUE, mort1, nb, np,nq,X,ind)
est1$est

z.valores = NULL
p.valores = NULL
# Guarda os valores de z e p
for(n in 1:(nb+np+1)){
  z.valores[n] <- est1$est[n]/sqrt(diag(solve(est1$hessian)))[n]
  p.valores[n] <- 2*pnorm(abs(z.valores[n]), lower.tail = F)
}
p.valores
AIC = 2*(nb+np+1) + (2*est1$minimum)
AIC

BIC.gARMA<- 2*est1$minimum+log(length(evaporation))*length(est1$est)
BIC.gARMA<- 2*est1$minimum+log(length(mort1))*length(est1$est)
BIC.gARMA
HQC.gARMA<-2*est1$minimum+log(log(length(evaporation)))*length(est1$est)
HQC.gARMA<-2*est1$minimum+log(log(length(mort1)))*length(est1$est)
HQC.gARMA

ind=1

YPrev = Like(est1$est, mort1, nb, np,nq,ind,X)
YPrev = Like(est1$est, mort1, nb, np,nq,X,ind)

muest <- YPrev[,1]
zest <- YPrev[,2]
nuest <- est1$estimate[length(est1$estimate)]
cdf_value <- NULL


for(l in 1:length(mort1)){
  cdf_value[l] <- pgamma(mort1[l], shape =  nuest, scale= muest[l]/nuest)
}

for(l in 1:length(mort1)){
  cdf_value[l] <- pwald(mort1[l], mu = muest[l], lambda = nuest)
}
resq <- qnorm(cdf_value,0,1)
postscript(file = "residualsq2.eps",width = 6, height = 4,family = "Times")
plot(resq,ylim=c(-3,3),ylab="Residuals")
abline(h = 3, lty = 2, col = "black")
abline(h = -3, lty = 2, col = "black")
abline(h = 2, lty = 3, col = "black")
abline(h = -2, lty = 3, col = "black")
dev.off()

postscript(file = "acfresidualsq2.eps",width = 6, height = 4,family = "Times")
acf(resq,main="")
dev.off()

postscript(file = "pacfresidualsq2.eps",width = 6, height = 4,family = "Times")
pacf(resq,main="")
dev.off()

postscript(file = "denresidualsq2.eps",width = 6, height = 4,family = "Times")
plot(density(resq), main = "", xlab = "", ylab = "Density", col = "black")
data <- rnorm(1000000, mean = 0, sd = 1)
lines(density(data),lty=2)
legend("topright",c("Exact distribution of residuals","Normal approximation"),#pch=vpch,
       pt.bg="white", lty=c(1,2), bty="n",col=c(1,"black"),cex=0.75
)
dev.off()

qqnorm(resq)
qqline(resq, col = "red", lwd = 2)

car::qqPlot(resq, 
            distribution = "norm",  # Comparação com distribuição normal
            envelope = 0.95,        # Envelopes para intervalo de confiança de 95%
            main = "",              # Sem título
            ylab = "Quantile residuals", 
            xlab = "N(0,1) quantiles")


#############################

betasr <- as.matrix(est1$estimate[1:3])
xr <- cbind(1,x11,pm101)
radt <- as.matrix(xr)%*%betasr
curvar <- NULL 

for (i in 1:488) {
  curvar[i] <- log(muest[i]) - radt[i] - zest[i]
}
plot(temp1[1:488], curvar)



#########################previsao h-steps-ahead 

init = 488
fim = 508

zest = YPrev[,2]
erroest = YPrev[,3]
beta0est = est1$estimate[1]
beta1est = est1$estimate[2]
beta2est = est1$estimate[3]
beta3est = est1$estimate[4]
beta4est = est1$estimate[5]
beta5est = est1$estimate[6]
beta6est = est1$estimate[7]
beta7est = est1$estimate[8]
beta8est = est1$estimate[9]
beta9est = est1$estimate[10]
beta10est = est1$estimate[11]
beta11est = est1$estimate[12]

phi1est = est1$estimate[13]
phi2est = est1$estimate[14]
nuest = est1$estimate[15]

betaest = matrix(c(beta0est,beta1est,beta2est ,beta3est ,beta4est,beta5est ,beta6est ,beta7est , beta8est,beta9est ,beta10est ,beta11est ),12,1)

z.new = matrix(0,508,1)
erro.new = matrix(0,580,1)
mi.new = matrix(0,580,1)


Xout = cbind(1,x1,pm10,XR1)

z.new[1:488,] = zest
erro.new[1:488,] = erroest


for (s in init:(fim-1)) {
  
  z.new[s+1] = phi1est*(z.new[s] + erro.new[s]) + phi2est*(z.new[s-1] + erro.new[s-1]) 
  mi.new[s+1] = exp((Xout[s+1,]%*%betaest) + z.new[s+1])
}

Yreal <- mort[489:508] 
aux <- Yreal - mi.new[489:508]

SMSE <- mean(aux^2)
MAE <- mean(abs(aux))
MAPE <- mean(abs(aux/Yreal))


setwd("C:\\Users\\gi_pa\\Dropbox\\paper1atualizado06_06\\aplicacao_mortality")
saveRDS(mi.new[489:508],"prev_glarmagamma.RDS")
saveRDS(muest,"muest_glarmagamma.RDS")


########################onde-step-ahed 


zest <- matrix(0,508,1)
erroest <- matrix(0,508,1)
mi.new <- NULL
Xp1 <- cbind(1,x1,pm10,XR1)
init <- 488
fim <- 508

for (s in init:(fim-1)) {
  
  Yp <- mort[1:s]
  Xp <- Xp1[1:s,]
  
  #ajusteglm = glm(Yp ~ Xp[,2], family=Gamma(link="log"))
  ajusteglm = gam( mort[1:s] ~ x1[1:s] + pm10[1:s] + s(temp[1:s]),family=Gamma(link="log"))
  
  nu = (var(mort[1:s]) + (mean(mort[1:s]))^2)/(var(mort[1:s]))
  #nu = 1/0.02237765
  
  nb=ncol(Xp)	# N mero de covariaveis
  np=2	# Numero de componentes AR
  nq=0	# Numero de componentes MA
  ParametrosV = c(ajusteglm$coefficients,rep(0,np),nu)
  ind=0
  est1 = nlm(Like, ParametrosV, hessian=TRUE, Yp, nb, np,nq,ind,Xp)
  
  betaest <- as.matrix(est1$estimate[1:12])
  phi1est <- est1$estimate[13]
  phi2est <- est1$estimate[14]
  
  ind=1
  YPrev = Like(est1$est, Yp, nb, np,nq,ind,Xp)
  
  zest[1:s,] <- YPrev[,2]
  erroest[1:s,] <-YPrev[,3]
  
  zest[s+1,] = phi1est*(zest[s] + erroest[s]) + phi2est*(zest[s-1] + erroest[s-1])
  xnew1 <- matrix(Xp1[s+1,],1,12)
  mi.new[s-(init-1)] = exp((xnew1%*%betaest) + zest[s+1])
}


Yreal <- mort[489:508]
aux <- Yreal - mi.new

SMSE <- mean(aux^2)
MAE <- mean(abs(aux))
MAPE <- mean(abs(aux/Yreal))

setwd("C:\\Users\\gi_pa\\Dropbox\\paper1atualizado06_06\\aplicacao_mortality")
saveRDS(mi.new,"prev_glarmagamma_1passo.RDS")

muest <- readRDS("muest_glarmagamma.RDS")
forecast_hpassos <- readRDS("prev_glarmagamma.RDS")

par(mfrow=c(1,1))
par(mar=c(2.8, 2.7, 1, 1))
par(mgp=c(1.7, 0.45, 0))
plot(1:508,mort,type="l",ylim=c(65,130),lty=1,col="black",ylab="Mortality",xlab="Time")
plot(1:508,muest,type="l",ylim=c(65,130),lty=2,col="black",ylab="Mortality",xlab="Time")
plot(c(muest,forecast_hpassos),type="l",ylim=c(65,130),lty=2,col="red",ylab="Mortality",xlab="Time")
lines(1:488,muest,lty=2,col="green")
lines(489:508,mi.new,col = "blue",type="l",lty=2)
lines(489:508,forecast_hpassos,col="red",lty=4)
abline(v = 488,lty = 3)
legend(x=270,y= 60,c("Observed data","Fitted and forecast values - RARMA(4,0)","Fitted and forecast values - GLARMA(1,4)","Fitted and forecast values - GARMA(4,0)"),#pch=vpch,
       pt.bg="white", lty=c(1,2,3), bty="n",col=c(1,"red","blue","green"),cex=0.75
)


plot.ts(mort[489:508],col="black",ylab="Mortality",xlab="Time")
lines(mi.new,col="red",lty=2)
lines(forecast_hpassos,col="blue",lty=6)
legend(x=1,y= 89,c("Observed data","Forecast values - one-step-ahead","Forecast values - h-steps-ahead"),#pch=vpch,
       pt.bg="white", lty=c(1,2,3), bty="n",col=c(1,"red","blue"),cex=0.85
)

plot.ts(mort[1:488],col="black",ylab="Mortality",xlab="Time")
lines(muest,col="green",lty=2)
