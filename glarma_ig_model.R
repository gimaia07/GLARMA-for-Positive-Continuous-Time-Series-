#############################################################################################################
#
# Modelo Inversa Gaussiana
#
# Model: y_t |beta,phi  ~ IG(Mu_t,nu)   t=1,.,n
#
#        Mu_t = exp(w_t)
#        w_t  = x'_t*beta + z_t
#	   z_t  = phi1*(z_{t-1}+e_{t-1}) + ... + phip*(z_{t-p}+e_{t-p})
#	   e_t  = (y_{t-1}-Mu_{t-1})/sqrt(Mu_{t-1}^3) - funçao de variancia = Mu_t^3 - lambda = 0.5
#
###############################################################################################################

rm(list=ls(all=TRUE))
library(extraDistr)



####################################
# Função para gerar a serie
####################################
glarma.serie <- function(n, k, nb, np, nq, Parametros){
  
  T=k+n				# Tamanho da serie + Burn-in
  mi    = rep(0, T)		
  w     = rep(0, T)
  erro  = rep(0, T) 
  z     = rep(0, T)		
  serie = rep(0, T)		# Serie com burn-in
  y     = rep(0, n)		# Serie sem burn-in
  x     = rep(0, n)		# Covariável sem burn-in
  Mi    = rep(0, n)		# Mi sem burn-in
  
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
  
  # Geracao da covariavel
  XE = (1:T)/T						
  #XE = rnorm(T)									
  #XE = arima.sim(list(ar=c(0.4)),n=T)					
  
  # Início do procedimento recursivo
  
  if (nb==1) {# Série com Intercepto + parte AR
    w[1] = beta[1]
  }
  if (nb>1) {# Série com Intercepto + covariavel + parte AR
    w[1] = beta[1]+beta[2]*XE[1]
  }
  mi[1] = exp(w[1])
  serie[1] = rwald(1,mu = mi[1],lambda  =  nu)
  
  for(t in 2:T){
    # Usando residuos de Pearson
    erro[t-1] = (serie[t-1] - mi[t-1])/sqrt(mi[t-1]^3)  # Pearson residual
    if (np>0) {
      for (j in 1:min(c(np,(t-1)))) {
        z[t]<-z[t] + fi[j]*(z[t-j] + erro[t-j])
      }
    }
    if (nq>0) {
      for (j in 1:min(c(nq,(t-1)))) {
        z[t]<-z[t] + theta[j]*(erro[t-j])
      }
    }
    if (nb==0) {# Série com Beta0 + parte AR 
      w[t] = z[t]
    }
    if (nb==1) {# Série com intercepto + parte AR 
      w[t] = beta[1] + z[t]
    }
    if (nb>1) {# Série com Intercepto + covariavel + parte AR 
      w[t] =  beta[1]+beta[2]*XE[t] + z[t]
    }
    mi[t] = exp(w[t])
    serie[t] = rwald(1, mu = mi[t], lambda = nu)
  } # Fim da construção da série
  
  #	Eliminacao dos primeiros k valores da serie
  for(i in 1:n){   
    y[i]=serie[i+k]
    Mi[i]=mi[i+k]
    x[i]=XE[i+k]
  }
  
  valores = cbind(y, x, Mi)
  return(valores)
} # Fim da Função glarma.serie

###############################################
# Função que calcula a verossimilhança - GLARMA
###############################################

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
  
  if(Ind==0){return(L)} # Retorna a verossimilhança
  
  if(Ind==1){return(mi)}# Retorna o nível Mu_t
  
} # Fim da função Like

######################################
# Programa principal
######################################

# Especificações iniciais
#########################################################################
N = 500	# tamanho da serie						#
K= 250	# Burn-in								#
BetaV=c(1,0.5)	# Parametros reais das covariaveis				#
#PhiV=c(0.5)		# Parametros reais dos termos autorregressivos	#
PhiV = c(0.3)
#c=0.1			# Constante para o log(Y), caso Y=0	no GARMA		#
#lambda = 1	# parametro para o residuo de Pearson no GLARMA		#
#v=1			# Constante de multiplicação da variancia no MCMC	#
Ind=0		# Indicadora para Like e LikeG (se Ind=0, retorna a	#
#  verossimilhança; se Ind=1, retorna Mi_t		#
MC = 1000		# Número de repetições Monte Carlo				#
nuV = 4
#obj = NULL
#########################################################################

# Declaração de variáveis
nb=length(BetaV)	# Número de covariaveis
np=length(PhiV)	# Numero de componentes AR
nq = 0     # zero quando Zt ~ AR(p)
#EST=rep(0.5,nb+np+1) # Inicialização dos parâmetros para a estimação por MV

# Variáveis para guardar os parâmetros nas repetições MC
beta0.glarma=NULL
beta1.glarma=NULL
phi.glarma=NULL
nu.glarma = NULL
#serie = matrix(0,N,MC)


set.seed(3)

for(r in 1:MC){ # Inicio do Monte Carlo
  print(r)
  
  ###################################################################
  #                     Geração da serie					
  
  ParametrosV=NULL
  npar=nb+np+nq+1
  for (i in 1:nb) {
    ParametrosV[i]=BetaV[i]}
  if (np>0) {
    for (i in (nb+1):(npar-1)) {
      ParametrosV[i]=PhiV[i-nb]} #ou ThetaV e nq 
  }
  ParametrosV[npar] = nuV
  
  YC = glarma.serie(N, K, nb, np, nq, ParametrosV)	
  
  # Elimina os últimos nprev valores
  Y=YC[1:N,1]		# Série
  #print(sum(Y))
  X=YC[1:N,2]		# Covariável
  Mu=YC[1:N,3]	# Nível
  #serie[,r] = Y
  
  
  ###################################################################
  #                    Ajuste dos modelos                           
  
  #*****************************************************************
  
  # EMV
  Ind=0	# Maximiza a verossimilhança
  EST=c(1,0.5,0,4)
  MLEGL = nlm(Like, EST, hessian=TRUE, Y, nb, np, nq, X, Ind)
  
  # Guarda os parametros para comparação Monte Carlo
  beta0.glarma[r]= MLEGL$est[1]
  beta1.glarma[r]= MLEGL$est[2]
  phi.glarma[r]=MLEGL$est[3]
  nu.glarma[r]=MLEGL$est[4]
  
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

#Beta 1
media.beta1 <- sum(beta1.glarma)/MC
media.beta1

eqm.beta1 <- sum((beta1.glarma-BetaV[2])^2)/MC
eqm.beta1

media.nu <- sum(nu.glarma)/MC
media.nu 

eqm.nu <- sum((nu.glarma-nuV)^2)/MC
eqm.nu


setwd("C:\\Users\\gi_pa\\Dropbox\\Doutorado\\glarma_inversegaussian_model\\score_residual\\phi075")

saveRDS(beta0.glarma,"beta0_n500_trend.RDS")
saveRDS(beta1.glarma,"beta1_n500_trend.RDS")
saveRDS(phi.glarma,"phi_n500_trend.RDS")
saveRDS(nu.glarma,"nu_n500_trend.RDS")


hist(phi.glarma,xlab=expression(hat(phi)),main="")
boxplot(phi.glarma)
hist(beta0.glarma,xlab=expression(hat(beta)[0]),main="")
boxplot(beta0.glarma)
hist(beta1.glarma,xlab=expression(hat(beta)[1]),main="")
boxplot(beta1.glarma)
hist(nu.glarma,xlab=expression(hat(nu)),main="")
boxplot(nu.glarma)

setwd("C:\\Users\\gi_pa\\Dropbox\\Doutorado\\new_results_simulation\\new_results_sim\\estudo_simulacao_final\\normal_inversa_ar_erro_pearson")
saveRDS(phi.glarma,"phi075_phi_n1000.RDS")
saveRDS(beta1.glarma,"phi075_beta1_n1000.RDS")


a1=readRDS("new075_beta1_n100_ar_ni.RDS")
a2=readRDS("new075_beta1_n500_ar_ni.RDS")
a3=readRDS("new075_beta1_n1000_ar_ni.RDS")
a=c(a1,a2,a3)
rep1=rep(100,1000)
rep2=rep(500,1000)
rep3=rep(1000,1000)

rept=c(rep1,rep2,rep3)

dados=cbind(a,rept)


write.table(dados,"C:\\Users\\gi_pa\\Dropbox\\Doutorado\\new_results_simulation\\new_results_sim\\new075_beta1_ni_ar.csv")



valores=read.table("new075_beta1_ni_ar.csv")

n=as.factor(valores$rept)
estimativas_beta0=valores$a

ggplot(valores, aes(x = n, y = estimativas_beta0)) + 
  geom_boxplot() + geom_hline(yintercept=0.5) +
  xlab("n") + ylab(expression(hat(beta)[1]))
