
rm(list = ls())

args <- commandArgs(trailingOnly = TRUE)
sim <- as.integer(args[1])

stopifnot(length(sim) == 1, !is.na(sim), sim >= 1)

cat("Simulation number:", sim, "\n")

library(glmnet)
library(survival)
library(Hmisc)
library(SGL)
library(MASS)
#Number of Samples
n <- 1000

# Number of Variables
p <- 2000

# Number of Simulation
num_sim <- 1

# Number of prognostic covariates
num_var_1 <- 10

# Number of predictive covaraites
num_var_2 <- 10

# Level of correlation between covaraites
cr <- 0


TPR1_sim <- rep(NA, num_sim)
TPR2_sim <- rep(NA, num_sim)
FPR1_sim <- rep(NA, num_sim)
FPR2_sim <- rep(NA, num_sim)

set.seed(1234+sim)

# Simulate covariance matrix
Sigma <- diag(p)*(1-cr) + rep(1, p)%*%t(rep(1, p))*cr

##########################################################



#########################################################

# Simulate multivariate normal covariates
x <- mvrnorm(n, mu=rep(0, p), Sigma)

# Simulate treatment coefficients
beta_tre <- rnorm(p, 0, 1)

# Treatment probability
tre_p <- as.vector(exp(x%*%beta_tre)/(1+exp(x%*%beta_tre)))

# Treatment indicator
Tre <- as.numeric(c(tre_p>=0.5)) # Treatment=1
Tre[Tre<1] <- -1 # Control=-1

# Reorganize data structure
x <- rbind(x[which(Tre==-1), ], x[which(Tre==1), ])
Tre <- c(Tre[which(Tre==-1)], Tre[which(Tre==1)])

# True Parameter
beta_true <- rep(0, (2*p))

# Randomly select active variables
index <- sort(sample(c(1:p), (num_var_1+num_var_2), replace=FALSE))

beta_true[index[1:(num_var_1)]] <- 1 #Pure prognostic
#beta_true[index[-c(1:num_var_2)]] <- 1 # prognostic and predictive
beta_true[(index[-c(1:num_var_1)]+p)] <- 1 # prognostic and predictive

# Add constant effects
beta_true <- c(1, 1, beta_true)

# Design Matrix
int_c <- c(rep(1, length(which(Tre==-1))), rep(0, length(which(Tre==1)))) #intercept for control
int_tre <- c(rep(0, length(which(Tre==-1))), rep(1, length(which(Tre==1)))) # intercept for treatment
X <- cbind(int_c, int_tre, x, Tre*x)

# Simulate survival data
eta <- X %*% beta_true # hazard rate

# Baseline hazard parameters (Weibull)
shape <- 2
scale <- 1

# Simulate from Weibull distribution
U <- runif(n)
Time <- (-log(U) / (scale * exp(eta)))^(1 / shape)
C_max <- quantile(Time, probs = 0.1)
C <- runif(length(Time), min = 0, max = C_max)
#C <- quantile(Time, probs = 0.1)#runif(n, 0, max(Time))
status <- as.numeric(Time <= C)
Time <- pmin(Time, C)

Y_surv <- Surv(Time, status)
##############################################################################

# Fit glmnet Lasso Cox (alpha=1)
data_sgl <- list(x = X,
                 time = Time,
                 status = status)

group <- c(1, 2, rep(1:p, 2)+2)

alphas <- c(0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)
C_Index <- rep(NA, length(alphas))

cvfit_1 <- cvSGL(data = data_sgl, index = group,
                 type = "cox", alpha = alphas[1])


save.image(paste0("./ppcoxsim", sim, "_1.RData"))
