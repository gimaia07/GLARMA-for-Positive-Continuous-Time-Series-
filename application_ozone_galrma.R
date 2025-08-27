require(Matrix)
require(faraway)
require(forecast)
data(ozone)
attach(ozone)

Y1 <- ozone$O3
X11 <- ozone$temp

Y <- Y1[1:300]
X1 <- X11[1:300]

################################################
Y <- ts(Y,start=c(2018,1),frequency = 365)
dados1 <- Y
datas <- seq(as.Date(paste(c(start(dados1),1), collapse="/")),
             by = "day", length.out = length(dados1))

dados.df <- data.frame(datas,dados1)
names(dados.df) <- c("date", "serie")
ggplot(dados.df, aes(x=date))+
  geom_line(aes(y=serie))+
  xlab("Day")+ ylab("PM10")


hist(Y,xlab="PM10",main="Histogram of PM10 Series")
acf(Y,main="PM10 Series")
pacf(Y,main="PM10 Series")



################################################


plot.ts(Y,xlab="Day",ylab="pm10")
hist(Y,main="Histogram of pm10 Serie")
acf(Y,main="pm10 Serie")
pacf(Y,main="pm10 Serie")


##GAMMA
Like <- function(Parametros, y, nb, np,nq, x,ind) {
  
  n     <- length(y)
  b1 <- as.matrix(Parametros[1:nb])
  
  if (np>0) {
    fi <- Parametros[(1+nb):(nb+np)]
  }
  if (nq>0) {
    teta <- Parametros[(nb+np+1):(nb+np+nq)]
  }
  nu <- Parametros[length(Parametros)]
  
  # C lculo de Z, W, mi e Erro dados os par metros fornecidos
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
  
  for (t in 2:7) {
    
    z[t] = fi[1]*(z[t-1] + erro[t-1]) 	
    w[t]    <- x[t,]%*%b1 + z[t]
    mi[t]   <- exp(w[t])
    # Usando Deviance residuals
    #	  if(y[t]==0){erro[t] = (sign(y[t]-mi[t]))*sqrt(2*(mi[t]-y[t]))}
    #        if(y[t]>0){erro[t] = (sign(y[t]-mi[t])*sqrt(2*(y[t]*log(y[t]/mi[t]+0.0001)-(y[t]-mi[t]))))} 
    # Usando residuos de Pearson
    erro[t] <- (y[t] - mi[t])/(mi[t])
    L <- L + nu*log(nu/mi[t]) - log(gamma(nu)) +(nu-1)*log(y[t]) - (nu/mi[t])*y[t]
  }
  
  
  for (t in 8:n) {
    
    z[t] = fi[1]*(z[t-1] + erro[t-1]) + fi[2]*(z[t-7] + erro[t-7])
    w[t]    <- x[t,]%*%b1 + z[t]
    mi[t]   <- exp(w[t])
    # Usando Deviance residuals
    #	  if(y[t]==0){erro[t] = (sign(y[t]-mi[t]))*sqrt(2*(mi[t]-y[t]))}
    #        if(y[t]>0){erro[t] = (sign(y[t]-mi[t])*sqrt(2*(y[t]*log(y[t]/mi[t]+0.0001)-(y[t]-mi[t]))))} 
    # Usando residuos de Pearson
    erro[t] <- (y[t] - mi[t])/(mi[t])
    L <- L + nu*log(nu/mi[t]) - log(gamma(nu)) +(nu-1)*log(y[t]) - (nu/mi[t])*y[t]
  }
  
  L=L*(-1)
  valores = cbind(erro,z,mi)
  if(ind==0){return(L)}
  
  if(ind==1){return(valores)}
  
  
  #valores = cbind(L, NL)
  #return(valores)
  
} # Fim da fun  o


##Inverse Gaussian
Like <- function(Parametros, y, nb, np,nq,Ind,x) {
  
  n     <- length(y)
  
  if (nb>0) {
    beta <- as.matrix(Parametros[1:nb])
  }
  if (np>0) {
    fi <- Parametros[(1+nb):(length(Parametros)-1)]
  }
  nu <- Parametros[length(Parametros)]
  
  # C lculo de z, w, mi e erro dados os par metros fornecidos
  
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
  
  for (t in 2:7) {
    
    z[t] = fi[1]*(z[t-1] + erro[t-1]) 	
    w[t]    <- x[t,]%*%beta + z[t]
    mi[t]   <- exp(w[t])
    # Usando Deviance residuals
    #	  if(y[t]==0){erro[t] = (sign(y[t]-mi[t]))*sqrt(2*(mi[t]-y[t]))}
    #        if(y[t]>0){erro[t] = (sign(y[t]-mi[t])*sqrt(2*(y[t]*log(y[t]/mi[t]+0.0001)-(y[t]-mi[t]))))} 
    # Usando residuos de Pearson
    erro[t] <- (y[t] - mi[t])/sqrt(mi[t]^3)
    L <- L + 0.5*log(nu) - (nu*(y[t]- mi[t])^2)/(2*(mi[t])^2*y[t]) - 0.5*log(2*pi*y[t]^3)
  }
  
  
  for (t in 8:n) {
    
    z[t] = fi[1]*(z[t-1] + erro[t-1]) + fi[2]*(z[t-7] + erro[t-7])
    w[t]    <- x[t,]%*%beta + z[t]
    mi[t]   <- exp(w[t])
    # Usando Deviance residuals
    #	  if(y[t]==0){erro[t] = (sign(y[t]-mi[t]))*sqrt(2*(mi[t]-y[t]))}
    #        if(y[t]>0){erro[t] = (sign(y[t]-mi[t])*sqrt(2*(y[t]*log(y[t]/mi[t]+0.0001)-(y[t]-mi[t]))))} 
    # Usando residuos de Pearson
    erro[t] <- (y[t] - mi[t])/sqrt(mi[t]^3)
    L <- L + 0.5*log(nu) - (nu*(y[t]- mi[t])^2)/(2*(mi[t])^2*y[t]) - 0.5*log(2*pi*y[t]^3)
  }
  
  
  L=L*(-1)
  valores = cbind(erro,z,mi)
  if(ind==0){return(L)}
  
  if(ind==1){return(valores)}
  
} # Fim da fun  o Like

Like <- function(Parametros, y, nb, np, nq, x,Ind) {
  
  n     <- length(y)
  
  if (nb>0) {
    beta <- Parametros[1:nb]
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
    w[1] = beta[1]+beta[2]*x[1]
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
      w[t] =  beta[1]+beta[2]*x[t] + z[t]
    }
    mi[t]   <- exp(w[t])
    # Usando residuos de Pearson
    erro[t] <- (y[t] - mi[t])/sqrt(mi[t]^3)
    L <- L + 0.5*log(nu) - (nu*(y[t]- mi[t])^2)/(2*(mi[t])^2*y[t])- 0.5*log(2*pi*y[t]^3)
    #obj[t]=L
  }
  L=L*(-1)
  valores = cbind(erro,z,mi)
  
  if(Ind==0){return(L)} # Retorna a verossimilhança
  
  if(Ind==1){return(valores)}# Retorna o nível Mu_t
  
} # Fim da função Like


######################################
# Programa principal
######################################

#rm(list=ls(all=TRUE))
X = cbind(1,X1)

ajusteglm = glm(Y ~ X1, family=Gamma(link="log"))
ajusteglm = glm(Y ~ X1, family=inverse.gaussian(link="log"))

summary(ajusteglm)
nu = (var(Y) + (mean(Y))^2)/(var(Y))
nu = 1/0.02237765

#ajusteglm = glm(Y ~ X1 + X2 + X3 + X4, family=inverse.gaussian(link="log"))
#summary(ajusteglm)
#nu = 1/0.1012264

nb=ncol(X)	# N mero de covariaveis
np=2	# Numero de componentes AR
nq=0	# Numero de componentes MA

ParametrosV = c(ajusteglm$coefficients,rep(0,np),nu)

ind=0
est1 = nlm(Like, ParametrosV, hessian=TRUE, Y, nb, np,nq,X,ind)
est1 = nlm(Like, ParametrosV, hessian=TRUE, Y, nb, np,nq,ind,X)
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

BIC.glarma<- 2*est1$minimum+log(length(Y))*length(est1$est)
HQC.glarma<-2*est1$minimum+log(log(length(Y)))*length(est1$est)



# Usando zero									
#est3 = nlm(Like, 0, hessian=TRUE, Y, nb, np, nq, lambdaV,ind,X)		
#est3$est


# Valores previstos
ind=1
YPrev = Like(est1$est, Y, nb, np,nq,X,ind)
YPrev = Like(est1$est, Y, nb, np,nq,ind,X)


muest <- YPrev[,3]
setwd("C:\\Users\\gi_pa\\Dropbox\\paper1atualizado06_06\\aplicacao_ozone")
saveRDS(muest,"muest_glarmaig.RDS")

nuest <- est1$estimate[length(est1$estimate)]
cdf_value <- NULL

for(l in 1:300){
  cdf_value[l] <- pgamma(Y[l], shape = nuest, scale = muest[l]/nuest)
}
for(l in 1:300){
  cdf_value[l] <- pwald(Y[l], mu = muest[l], lambda = nuest)
}
resq <- qnorm(cdf_value,0,1)
postscript(file = "residualsq.eps",width = 6, height = 4,family = "Times")
plot(resq,ylim=c(-4,4),ylab="Residuals")
abline(h = 3, lty = 2, col = "black")
abline(h = -3, lty = 2, col = "black")
abline(h = 2, lty = 3, col = "black")
abline(h = -2, lty = 3, col = "black")
dev.off()

postscript(file = "acfresidualsq.eps",width = 6, height = 4,family = "Times")
acf(resq,main=" ")
dev.off()

postscript(file = "pacfresidualsq.eps",width = 6, height = 4,family = "Times")
pacf(resq,main=" ")
dev.off()

postscript(file = "denresidualsq.eps",width = 6, height = 4,family = "Times")
plot(density(resq), main = "", xlab = "", ylab = "Density", col = "black")
data <- rnorm(1000000, mean = 0, sd = 1)
lines(density(data),lty=2)
legend("topright",c("Exact distribution of residuals","Normal approximation"),#pch=vpch,
       pt.bg="white", lty=c(1,2), bty="n",col=c(1,"black"),cex=0.75
)
dev.off()

library(lmtest)
gqtest(resq)

plot(muest,resq,xlab="Fitted Values",ylab="Quantile Residuals")
abline(h=0)


#####################################################################################

car::qqPlot(resq, 
            distribution = "norm",  # Compara  o com distribui  o normal
            envelope = 0.95,        # Envelopes para intervalo de confian a de 95%
            main = "",              # Sem t tulo
            ylab = "Quantile residuals", 
            xlab = "N(0,1) quantiles")





plot(desvio_pearson)
acf(desvio_pearson,main="GAM-ARMA-GAMMA Residuals ")
pacf(desvio_pearson,main="GAM-ARMA-GAMMA Residuals ")


###################graph ggplot 

Yprev.mod <- ts(YPrev,start=c(2018,1),frequency = 365)

index <- 1:630
df <- data.frame(index,Y,Yprev.mod)
colnames(df) <- c("index","serie","mu")


ggplot(df, aes(x=index))+
  geom_line(aes(y=serie, colour="mycolor1", linetype="mycolor1"))+
  geom_line(aes(y=mu, colour="mycolor2", linetype="mycolor2"),size=1)+
  xlab("Month")+ ylab("pm10") +
  scale_y_continuous(expand = c(0.1,0.1))+
  scale_colour_manual(name="Mycolor", 
                      values=c(mycolor1="black",mycolor2="darkred"), 
                      labels=c("Data", "Adjustment"))+
  scale_linetype_manual(name="Mycolor",
                        values=c(mycolor1="solid", mycolor2="dashed"), 
                        labels=c("Data", "Adjustment"))+
  theme(legend.position="top")+
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "top")+
  theme(axis.text.x=element_text(size=14),
        axis.text.y=element_text(size=14) ,
        axis.title.y.left=element_text(size=14),
        axis.title.x.bottom=element_text(size=14))+
  theme(plot.title = element_text(size = 14, face = ""),
        legend.title=element_text(size=13),
        legend.text=element_text(size=13),
        legend.spacing.x = unit(0.4, 'cm'))+
  theme(legend.title=element_blank())




##############################

Box.test(resq, lag=18, type="Ljung-Box")

adf.test(Y)
adf.test(Y)

#######################################h-steps-ahead 


init = 300
fim = 330

zest = YPrev[,2]
erroest = YPrev[,1]
beta0est = est1$estimate[1]
beta1est = est1$estimate[2]
phi1est = est1$estimate[3]
phi7est = est1$estimate[4]
nuest = est1$estimate[5]

betaest = matrix(c(beta0est,beta1est),2,1)

z.new = matrix(0,330,1)
erro.new = matrix(0,330,1)
mi.new = matrix(0,330,1)


Xout = cbind(1,X11)

z.new[1:300,] = zest
erro.new[1:300,] = erroest


for (s in init:(fim-1)) {
  
  z.new[s+1] = phi1est*(z.new[s] + erro.new[s]) + phi7est*(z.new[s-6] + erro.new[s-6]) 
  mi.new[s+1] = exp((Xout[s+1,]%*%betaest) + z.new[s+1])
}

Yreal <- Y1[301:330] 
aux <- Yreal - mi.new[301:330]

SMSE <- mean(aux^2)
MAE <- mean(abs(aux))
MAPE <- mean(abs(aux/Yreal))

setwd("C:\\Users\\gi_pa\\Dropbox\\paper1atualizado06_06\\aplicacao_ozone")
saveRDS(mi.new[301:330],"prev_glarmaig.RDS")



##########################################one-steps-ahead 

zest <- matrix(0,330,1)
erroest <- matrix(0,330,1)
mi.new <- NULL
Xp1 <- cbind(1,X11)
init <- 300
fim <- 330

for (s in init:(fim-1)) {
  
  Yp <- Y1[1:s]
  Xp <- Xp1[1:s,]
  
  #ajusteglm = glm(Yp ~ Xp[,2], family=Gamma(link="log"))
  ajusteglm = glm(Yp ~ Xp[,2], family=inverse.gaussian(link="log"))
  
  #nu = (var(Yp) + (mean(Yp))^2)/(var(Yp))
  nu = 1/0.02237765
  
  nb=ncol(Xp)	# N mero de covariaveis
  np=2	# Numero de componentes AR
  nq=0	# Numero de componentes MA
  ParametrosV = c(ajusteglm$coefficients,rep(0,np),nu)
  ind=0
  est1 = nlm(Like, ParametrosV, hessian=TRUE, Yp, nb, np,nq,ind,Xp)
  
  betaest <- as.matrix(est1$estimate[1:2])
  phi1est <- est1$estimate[3]
  phi7est <- est1$estimate[4]
  
  ind=1
  YPrev = Like(est1$est, Yp, nb, np,nq,ind,Xp)
  
  zest[1:s,] <- YPrev[,2]
  erroest[1:s,] <-YPrev[,1]
  
  zest[s+1,] = phi1est*(zest[s] + erroest[s]) + phi7est*(zest[s-6] + erroest[s-6])
  xnew1 <- matrix(Xp1[s+1,],1,2)
  mi.new[s-(init-1)] = exp((xnew1%*%betaest) + zest[s+1])
}


Yreal <- Y1[301:330]
aux <- Yreal - mi.new

SMSE <- mean(aux^2)
MAE <- mean(abs(aux))
MAPE <- mean(abs(aux/Yreal))

setwd("C:\\Users\\gi_pa\\Dropbox\\paper1atualizado06_06\\aplicacao_ozone")
saveRDS(mi.new,"prev_glarmaig_1passo.RDS")


###########################################grafico


postscript(file = "pm10.eps",width = 6, height = 4,family = "Times")
par(mfrow=c(1,1))
par(mar=c(2.8, 2.7, 1, 1))
par(mgp=c(1.7, 0.45, 0))
plot(c(RARMA.mod$fitted.values,RARMA.mod.prev$forecast),ylim=c(5,60),type="l",lty=2,col="red",ylab="PM10",xlab="Times")
lines(c(Xt[1:620,1],dadosh))
lines(c(YPrev[,3],mi.new[621:630,]),col = "blue",type="l",lty=2)
lines(c(gARMA.mod$fitted.values,gARMA.mod.prev$forecast),col = "green",type="l",lty=2)
abline(v = 620,lty = 3)
legend(x=270,y= 60,c("Observed data","Fitted and forecast values - RARMA(4,0)","Fitted and forecast values - GLARMA(1,4)","Fitted and forecast values - GARMA(4,0)"),#pch=vpch,
       pt.bg="white", lty=c(1,2,3), bty="n",col=c(1,"red","blue","green"),cex=0.75
)
dev.off()


postscript(file = "res_prev_wind2.eps",width = 6, height = 4,family = "Times")
par(mfrow=c(1,1))
par(mar=c(2.8, 2.7, 1, 1))
par(mgp=c(1.7, 0.45, 0))
plot(c(RARMA.mod$fitted.values,RARMA.mod.prev$forecast),type="l",lty=2,col="red",ylab="Volume",xlab="Times")
lines(c(Xt[1:620,1],dadosh))
lines(c(YPrev[,3],mi.new[621:630,]),col = "blue",type="l",lty=2)
lines(c(gARMA.mod$fitted.values,gARMA.mod.prev$forecast),col = "green",type="l",lty=2)
abline(v = 620,lty = 3)
legend("topleft",c("Observed data","Fitted and forecast values - RARMA(0,3)","Fitted and forecast values - GLARMA(1,5,6)","Fitted and forecast values - GARMA(4,4)"),#pch=vpch,
       pt.bg="white", lty=c(1,2,3), bty="n",col=c(1,"red","blue","green"),cex=0.75
)
dev.off()



setwd("C:\\Users\\gi_pa\\Dropbox\\paper1atualizado06_06\\aplicacao_ozone")
mugamma <- readRDS("muest_glarmagamma.RDS")
muig <- readRDS("muest_glarmaig.RDS")
plot.ts(Y,xlab="Day",ylab = "ozone")
lines(mugamma,col="red",lty=1)
lines(muig,col="green",lty=10)
legend("topleft",c("Observed data","Fitted values - GLARMA-G","Fitted values - GLARMA-IG"),#pch=vpch,
       pt.bg="white", lty=c(1,2,3), bty="n",col=c(1,"red","green"),cex=0.85
)
