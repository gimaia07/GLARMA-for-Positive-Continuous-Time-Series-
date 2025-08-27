setwd("C:\\Users\\gi_pa\\Dropbox\\My PC (LAPTOP-EO7QVG8J)\\Downloads")
library(rio)
library(splines)
library(extraDistr)



rm(list=ls(all=TRUE))


####################################
# Função para gerar a serie
####################################
glarma.serie <- function(n, k, nb, np,na, Parametros){
  
  T=k+n				# Tamanho da serie + Burn-in
  mi    = rep(0, T)		
  w     = rep(0, T)
  erro  = rep(0, T) 
  z     = rep(0, T)		
  serie = rep(0, T)		# Serie com burn-in
  y     = rep(0, n)		# Serie sem burn-in
  x1     = matrix(0, n,5)		# Covariável sem burn-in
  x2 = rep(0,n)
  Mi    = rep(0, n)		# Mi sem burn-in
  
  if (nb>0) {
    beta <- Parametros[1:nb]
  }
  if (np>0) {
    fi <- Parametros[(1+nb):(length(Parametros)-(na+1))]
  }
  alpha <- Parametros[(nb+2):(length(Parametros)-1)]
  nu <- Parametros[length(Parametros)]
  
  # Geracao da covariavel
  #XE = (1:T)/T						
  #XE = rnorm(T)									
  #XE=arima.sim(list(ar=c(0.4)),n=T)
  d = 1:T
  XE1=cos(d)
  XE = ns(XE1,df=5)
  XP = arima.sim(list(order = c(1,0,1), ar = 0.42,ma=0.13), n = T)
  # Início do procedimento recursivo
  
  if (nb>1) {# Série com Intercepto + parte AR
    w[1] = beta[1] + beta[2]*XP[1] + alpha[1]*XE[,1][1] + alpha[2]*XE[,2][1] +
      alpha[3]*XE[,3][1] + alpha[4]*XE[,4][1] + alpha[5]*XE[,5][1]
  }
  mi[1] = exp(w[1])
  serie[1] = rwald(1,mu = mi[1],lambda  =  nu)
  
  for(t in 2:T){
    # Usando residuos de Pearson
    erro[t-1] = (serie[t-1] - mi[t-1])/(sqrt(mi[t-1]^3))  # Pearson residual
    if (np>0) {
      for (j in 1:min(c(np,(t-1)))) {
        z[t]<-z[t] + fi[j]*(erro[t-j])
      }
    }
    if (nb==0) {# Série com Beta0 + parte AR 
      w[t] = z[t]
    }
    if (nb>1) {# Série com intercepto + parte AR 
      w[t] = beta[1] + beta[2]*XP[t] + alpha[1]*XE[,1][t] + alpha[2]*XE[,2][t] +
        alpha[3]*XE[,3][t] + alpha[4]*XE[,4][t] + alpha[5]*XE[,5][t] + z[t]
    }
    mi[t] = exp(w[t])
    serie[t] = rwald(1,mu = mi[t],lambda  =  nu)
  } # Fim da construção da série
  
  #	Eliminacao dos primeiros k valores da serie
  for(i in 1:n){   
    y[i]=serie[i+k]
    Mi[i]=mi[i+k]
    x1[i,]=XE[i+k,]
    x2[i] = XP[i+k]
  }
  x = cbind(x1,x2)
  
  valores = cbind(y, x, Mi)
  return(valores)
} # Fim da Função glarma.serie

###############################################
# Função que calcula a verossimilhança - GLARMA
###############################################

Like <- function(Parametros, y, nb, np,na,x,Ind) {
  
  n     <- length(y)
  
  if (nb>0) {
    beta <- Parametros[1:nb]
  }
  if (np>0) {
    fi <- Parametros[(1+nb):(length(Parametros)-(na+1))]
  }
  alpha <- Parametros[(nb+2):(length(Parametros)-1)]
  nu <- Parametros[length(Parametros)]
  
  # Cálculo de z, w, mi e erro dados os parâmetros fornecidos
  
  z    <- rep(0, n)
  w    <- rep(0, n)
  mi   <- rep(0, n)
  erro <- rep(0, n)
  
  if (nb>1) {
    w[1] = beta[1] + beta[2]*x[,6][1] + alpha[1]*x[,1][1] + alpha[2]*x[,2][1] +
      alpha[3]*x[,3][1] + alpha[4]*x[,4][1] + alpha[5]*x[,5][1]
  }
  mi[1]   <- exp(w[1])
  
  # Usando residuos de Pearson
  erro[1] <- (y[1] - mi[1])/(sqrt(mi[1]^3))
  L <- 0.5*log(nu) - (nu*(y[1]- mi[1])^2)/(2*(mi[1])^2*y[1]) - 0.5*log(2*pi*y[1]^3)
  
  for (t in 2:n) {
    if (np>0) {
      for (k in 1:min(c(np,(t-1)))) {
        z[t]<-z[t] + fi[k]*(erro[t-k])
      }
    }
    if (nb==0) {
      w[t] = z[t]
    }
    if (nb>1) {
      w[t] = beta[1] + beta[2]*x[,6][t] + alpha[1]*x[,1][t] + alpha[2]*x[,2][t] +
        alpha[3]*x[,3][t] + alpha[4]*x[,4][t] + alpha[5]*x[,5][t] + z[t]
    }
    mi[t]   <- exp(w[t])
    # Usando residuos de Pearson
    erro[t] <- (y[t] - mi[t])/(sqrt(mi[t]^3))
    L <- L + 0.5*log(nu) - (nu*(y[t]- mi[t])^2)/(2*(mi[t])^2*y[t])- 0.5*log(2*pi*y[t]^3)
    #obj[t]=L
  }
  L=L*(-1)
  
  if(Ind==0){return(L)} # Retorna a verossimilhança
  
  if(Ind==1){ return(mi)}
  
} # Fim da função Like

######################################
# Programa principal
######################################

# Especificações iniciais
#########################################################################
N = 100	# tamanho da serie						#
K= 50	# Burn-in								#
BetaV=c(1,0.5)	# Parametros reais das covariaveis				#
#PhiV=c(0.5)		# Parametros reais dos termos autorregressivos	#
PhiV = c(0.4)			# Constante para o log(Y), caso Y=0	no GARMA		#
#lambda = 0.5	# parametro para o residuo de Pearson no GLARMA		#			# Constante de multiplicação da variancia no MCMC	#
alphaV = c(0.1,-0.2,0.5,-1,0.8)
#Ind=0		# Indicadora para Like e LikeG (se Ind=0, retorna a	#
#  verossimilhança; se Ind=1, retorna Mi_t		#
MC = 1000	# Número de repetições Monte Carlo				#
nuV = 4
#########################################################################

# Declaração de variáveis
nb=length(BetaV)	# Número de covariaveis
np=length(PhiV)	# Numero de componentes AR
na = length(alphaV)
#EST=rep(0.5,nb+np+1) # Inicialização dos parâmetros para a estimação por MV

# Variáveis para guardar os parâmetros nas repetições MC
beta0.glarma=NULL
beta1.glarma=NULL
phi.glarma=NULL
nu.glarma = NULL
alpha1.glarma = NULL
alpha2.glarma = NULL
alpha3.glarma = NULL
alpha4.glarma = NULL
alpha5.glarma = NULL


set.seed(3)

for(r in 1:MC){ # Inicio do Monte Carlo
  print(r)
  
  ###################################################################
  #                     Geração da serie					
  
  ParametrosV=NULL
  npar=nb+np+na+1
  for (i in 1:nb) {
    ParametrosV[i]=BetaV[i]}
  if (np>0) {
    for (i in (nb+1):(npar-(na+1))) {
      ParametrosV[i]=PhiV[i-nb]}
  }
  ParametrosV[(nb+np+1):(npar-1)] = alphaV
  ParametrosV[npar] = nuV
  
  YC = glarma.serie(N, K, nb, np,na, ParametrosV)	
  
  # Elimina os últimos nprev valores
  Y=YC[1:N,1]		# Série
  X = YC[1:N,2:7]
  Mu=YC[1:N,8]	# Nível
  
  
  
  ###################################################################
  #                    Ajuste dos modelos                           
  
  #*****************************************************************
  
  # EMV
  Ind=0	# Maximiza a verossimilhança
  EST=c(1,0.5,0,0,0,0,0,0,4)
  try(MLEGL <- nlm(Like, EST, hessian=TRUE, Y, nb, np,na,X, Ind),silent=TRUE)
  
  # Guarda os parametros para comparação Monte Carlo
  beta0.glarma[r]= MLEGL$est[1]
  beta1.glarma[r]= MLEGL$est[2]
  phi.glarma[r]=MLEGL$est[3]
  alpha1.glarma[r]=MLEGL$est[4]
  alpha2.glarma[r]=MLEGL$est[5]
  alpha3.glarma[r]=MLEGL$est[6]
  alpha4.glarma[r]=MLEGL$est[7]
  alpha5.glarma[r]=MLEGL$est[8]
  nu.glarma[r]=MLEGL$est[9]
  
  
}# Fim do Monte Carlo

#Phi
media.phi <- sum(phi.glarma)/MC
media.phi

eqm.phi <- sum((phi.glarma-PhiV)^2)/MC
eqm.phi

#Beta 0
media.beta0 <- sum(beta0.glarma)/MC
media.beta0

eqm.beta0 <- sum((beta0.glarma-BetaV[1])^2)/MC
eqm.beta0

media.beta1 <- sum(beta1.glarma)/MC
media.beta1

eqm.beta1 <- sum((beta1.glarma-BetaV[2])^2)/MC
eqm.beta1


media.nu <- sum(nu.glarma)/MC
media.nu 

eqm.nu <- sum((nu.glarma-nuV)^2)/MC
eqm.nu

media.alpha1 <- sum(alpha1.glarma)/MC
media.alpha1

eqm.alpha1 <- sum((alpha1.glarma-alphaV[1])^2)/MC
eqm.alpha1

media.alpha2 <- sum(alpha2.glarma)/MC
media.alpha2

eqm.alpha2 <- sum((alpha2.glarma-alphaV[2])^2)/MC
eqm.alpha2

media.alpha3 <- sum(alpha3.glarma)/MC
media.alpha3

eqm.alpha3 <- sum((alpha3.glarma-alphaV[3])^2)/MC
eqm.alpha3

media.alpha4 <- sum(alpha4.glarma)/MC
media.alpha4

eqm.alpha4 <- sum((alpha4.glarma-alphaV[4])^2)/MC
eqm.alpha4

media.alpha5 <- sum(alpha5.glarma)/MC
media.alpha5

eqm.alpha5 <- sum((alpha5.glarma-alphaV[5])^2)/MC
eqm.alpha5

setwd("C:\\Users\\gi_pa\\Dropbox\\Doutorado\\results_semiparametric_simulations\\inversegaussian\\ztma\\phi04")

saveRDS(beta0.glarma,"beta0_n100_ztar.RDS")
saveRDS(beta1.glarma,"beta1_n100_ztar.RDS")
saveRDS(alpha1.glarma,"alpha1_n100_ztar.RDS")
saveRDS(alpha2.glarma,"alpha2_n100_ztar.RDS")
saveRDS(alpha3.glarma,"alpha3_n100_ztar.RDS")
saveRDS(alpha4.glarma,"alpha4_n100_ztar.RDS")
saveRDS(alpha5.glarma,"alpha5_n100_ztar.RDS")
saveRDS(phi.glarma,"phi_n100_ztar.RDS")
saveRDS(nu.glarma,"nu_n100_ztar.RDS")



dados = import("temp1_carapina.xlsx")
dados_ord = NULL
dados_ord[1] = min(dados$Temperatura[1:24])
for (i in 1:(nrow(dados)/24)) {
  dados_ord[i+1] = min(dados$Temperatura[(24*i+1):(24*(i+1))])
}

dados_fim = dados_ord[1:150]
dados_fim[34] = mean(dados_fim,na.rm = T)
dados_fim[111] = mean(dados_fim,na.rm = T)
dados_fim[112] = mean(dados_fim,na.rm = T)
dados_fim[113] = mean(dados_fim,na.rm = T)
dados_fim[114] = mean(dados_fim,na.rm = T)
dados_fim[128] = mean(dados_fim,na.rm = T)
dados_fim[129] = mean(dados_fim,na.rm = T)
dados_fim[130] = mean(dados_fim,na.rm = T)
dados_fim[152] = mean(dados_fim,na.rm = T)

var_nparametrica = dados_fim

Temp_min <- as.data.frame(ns(var_nparametrica,df=5))
colnames(Temp_min) <- c("Temp_min_1","Temp_min_2","Temp_min_3","Temp_min_4","Temp_min_5")
