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
num_sim <- 100

# Number of prognostic covariates
num_var_1 <- 10

# Number of predictive covaraites
num_var_2 <- 10

# Level of correlation between covaraites
cr <- 0


C_Index_SGL <- rep(NA, num_sim)
C_Index_AL <- rep(NA, num_sim)
C_Index_lasso <- rep(NA, num_sim)
C_Index_EN <- rep(NA, num_sim)

AUC1_SGL <- rep(NA, num_sim)
AUC1_AL <- rep(NA, num_sim)
AUC1_lasso <- rep(NA, num_sim)
AUC1_EN <- rep(NA, num_sim)

AUC2_SGL <- rep(NA, num_sim)
AUC2_AL <- rep(NA, num_sim)
AUC2_lasso <- rep(NA, num_sim)
AUC2_EN <- rep(NA, num_sim)

LR1_SGL <- rep(NA, num_sim)
LR2_SGL <- rep(NA, num_sim)
TPR1_SGL <- rep(NA, num_sim)
TPR2_SGL <- rep(NA, num_sim)
FPR1_SGL <- rep(NA, num_sim)
FPR2_SGL <- rep(NA, num_sim)

LR1_AL <- rep(NA, num_sim)
LR2_AL <- rep(NA, num_sim)
TPR1_AL <- rep(NA, num_sim)
TPR2_AL <- rep(NA, num_sim)
FPR1_AL <- rep(NA, num_sim)
FPR2_AL <- rep(NA, num_sim)




LR1_lasso <- rep(NA, num_sim)
LR2_lasso <- rep(NA, num_sim)
TPR1_lasso <- rep(NA, num_sim)
TPR2_lasso <- rep(NA, num_sim)
FPR1_lasso <- rep(NA, num_sim)
FPR2_lasso <- rep(NA, num_sim)



LR1_EN <- rep(NA, num_sim)
LR2_EN <- rep(NA, num_sim)
TPR1_EN <- rep(NA, num_sim)
TPR2_EN <- rep(NA, num_sim)
FPR1_EN <- rep(NA, num_sim)
FPR2_EN <- rep(NA, num_sim)


TPR_SGL <- rep(NA, num_sim)
FPR_SGL <- rep(NA, num_sim)
TPR_AL <- rep(NA, num_sim)
FPR_AL <- rep(NA, num_sim)
TPR_lasso <- rep(NA, num_sim)
FPR_lasso <- rep(NA, num_sim)
TPR_EN <- rep(NA, num_sim)
FPR_EN <- rep(NA, num_sim)


Acc_SGL <- rep(NA, num_sim)
Acc_AL <- rep(NA, num_sim)
Acc_lasso <- rep(NA, num_sim)
Acc_EN <- rep(NA, num_sim)


for(sim in 1:100){
  set.seed(1234+sim)
  
  # Simulate covariance matrix
  Sigma <- diag(p)*(1-cr) + rep(1, p)%*%t(rep(1, p))*cr
  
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
  
  # Fit glmnet Lasso Cox (alpha=1)
  data_sgl <- list(x = X,
                 time = Time,
                 status = status)
  
  group <- c(1, 2, rep(1:p, 2)+2)
  
  alphas <- c(0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)
  C_I <- rep(NA, length(alphas))

  for(i in 1:length(alphas)){
    cvfit <- cvSGL(data = data_sgl, index = group, 
                   type = "cox", alpha = alphas[i])
    # choose the λ with best CV deviance (lower is better)
    lam_idx <- which.min(cvfit$lldiff)
    
    # out-of-fold risk scores for that λ
    oof_risk <- cvfit$prevals[, lam_idx]
    
    C_I[i] <- 1-survival::concordance(Surv(Time, status) ~ oof_risk)$concordance
    
    if(C_I[i] >= max(C_I[1:i])){
      estimator <- as.vector(cvfit$fit$beta[, which.min(cvfit$lldiff)])
    }
  }
  
  alpha_train <- alphas[which.max(C_I)]

  set.seed(123)

  e <- estimator[1:dim(X)[2]]
  
  #e <- 1 / pmax(abs(e), quantile(abs(e[which(e!=0)]), prob=0.05))
  
  e[e!=0] <- abs(1/e[e!=0])
  
  e[e==0] <- max(e)
  
  w <- c(rep(1, 2), e[-c(1:2)])
  
  #w <- e
  
  #w <- w/max(w)
  
  cvfit_sgl <- cv.glmnet(X,
                         Y_surv, 
                         family = "cox", 
                         alpha = 1,
                         keep = TRUE,
                         penalty.factor=w)
  
  estimatorSGL <- as.vector(cvfit_sgl$glmnet.fit$beta[, which.min(cvfit_sgl$cvm)])
  
  # choose the λ with best CV deviance (lower is better)
  lam_idx <- which.min(cvfit_sgl$cvm)
  
  # out-of-fold risk scores for that λ
  oof_risk <- cvfit_sgl$fit.preval[, lam_idx]
  
  C_Index_SGL[sim] <- 1-survival::concordance(Surv(Y_surv[, 1], Y_surv[, 2]) ~ oof_risk)$concordance
  
  true_signal <- beta_true != 0
  
  true_signal <- beta_true[3:(p+2)] != 0
  
  score <- abs(estimatorSGL[3:(p+2)])
  
  roc_obj <- roc(
    response = true_signal,
    predictor = score,
    quiet=TRUE
  )
  
  AUC1_SGL[sim] <- auc(roc_obj)
  
  
  true_signal <- beta_true[(p+2+1):(2*p+2)] != 0
  
  score <- abs(estimatorSGL[(p+2+1):(2*p+2)])
  
  roc_obj <- roc(
    response = true_signal,
    predictor = score,
    quiet=TRUE
  )
  
  AUC2_SGL[sim] <- auc(roc_obj)
  
  HR <- as.vector((estimatorSGL[1]-estimatorSGL[2])+x%*%estimatorSGL[2003:4002])
  
  HR_true <- as.numeric(x%*%beta_true[2003:4002])
  
  TRE <- Tre
  
  Tre[Tre==-1] <- 1
  
  Tre[which(HR_true > 0)] <- -1
  
  TP <- sum((Tre != -1) & (HR < 0))
  FN <- sum((Tre != -1) & (HR >= 0))
  
  FP <- sum((Tre == -1) & (HR < 0))
  TN <- sum((Tre == -1) & (HR >= 0))
  
  Acc_SGL[sim] <- (TP+TN)/(FP+FN+TP+TN)
  
  Tre <- TRE
  ################################################################################
  w <- c(rep(1, 2), rep(1, dim(X)[2]-2))
  
  cvfit_ridge <- cv.glmnet(X,
                           Y_surv, 
                           family = "cox", 
                           alpha = 0,
                           keep = TRUE,
                           penalty.factor=w)
  
  estimatorR <- as.vector(cvfit_ridge$glmnet.fit$beta[, which.min(cvfit_ridge$cvm)])
  
  w <- 1/abs(estimatorR)
  
  w <- c(rep(0, 2), w[-c(1:2)])
  
  cvfit_AL <- cv.glmnet(X,
                        Y_surv, 
                        family = "cox", 
                        alpha = 1,
                        keep = TRUE,
                        penalty.factor = w)
  
  estimatorAL <- as.vector(cvfit_AL$glmnet.fit$beta[, which.min(cvfit_AL$cvm)])
  
  # choose the λ with best CV deviance (lower is better)
  lam_idx <- which.min(cvfit_AL$cvm)
  
  # out-of-fold risk scores for that λ
  oof_risk <- cvfit_AL$fit.preval[, lam_idx]
  
  C_Index_AL[sim] <- 1-survival::concordance(Surv(Y_surv[, 1], Y_surv[, 2]) ~ oof_risk)$concordance
  
  true_signal <- beta_true[3:(p+2)] != 0
  
  score <- abs(estimatorAL[3:(p+2)])
  
  roc_obj <- roc(
    response = true_signal,
    predictor = score,
    quiet=TRUE
  )
  
  AUC1_AL[sim] <- auc(roc_obj)
  
  
  true_signal <- beta_true[(p+2+1):(2*p+2)] != 0
  
  score <- abs(estimatorAL[(p+2+1):(2*p+2)])
  
  roc_obj <- roc(
    response = true_signal,
    predictor = score,
    quiet=TRUE
  )
  
  AUC2_AL[sim] <- auc(roc_obj)
  
  HR <- as.vector((estimatorAL[1]-estimatorAL[2])+x%*%estimatorAL[2003:4002])
  
  HR_true <- as.numeric(x%*%beta_true[2003:4002])
  
  TRE <- Tre
  
  Tre[Tre==-1] <- 1
  
  Tre[which(HR_true > 0)] <- -1
  
  TP <- sum((Tre != -1) & (HR < 0))
  FN <- sum((Tre != -1) & (HR >= 0))
  
  FP <- sum((Tre == -1) & (HR < 0))
  TN <- sum((Tre == -1) & (HR >= 0))
  
  Acc_AL[sim] <- (TP+TN)/(FP+FN+TP+TN)
  
  Tre <- TRE
  
  ################################################################################
  
  w <- c(rep(1, 2), rep(1, dim(X)[2]-2))
  
  cvfit_lasso <- cv.glmnet(X,
                           Y_surv, 
                           family = "cox", 
                           alpha = 1,
                           keep = TRUE,
                           penalty.factor = w)
  
  estimatorLasso <- as.vector(cvfit_lasso$glmnet.fit$beta[, which.min(cvfit_lasso$cvm)])
  
  # choose the λ with best CV deviance (lower is better)
  lam_idx <- which.min(cvfit_lasso$cvm)
  
  # out-of-fold risk scores for that λ
  oof_risk <- cvfit_lasso$fit.preval[, lam_idx]
  
  C_Index_lasso[sim] <- 1-survival::concordance(Surv(Y_surv[, 1], Y_surv[, 2]) ~ oof_risk)$concordance
  
  
  true_signal <- beta_true[3:(p+2)] != 0
  
  score <- abs(estimatorLasso[3:(p+2)])
  
  roc_obj <- roc(
    response = true_signal,
    predictor = score,
    quiet=TRUE
  )
  
  AUC1_lasso[sim] <- auc(roc_obj)
  
  
  true_signal <- beta_true[(p+2+1):(2*p+2)] != 0
  
  score <- abs(estimatorLasso[(p+2+1):(2*p+2)])
  
  roc_obj <- roc(
    response = true_signal,
    predictor = score,
    quiet=TRUE
  )
  
  AUC2_lasso[sim] <- auc(roc_obj)
  
  HR <- as.vector((estimatorLasso[1]-estimatorLasso[2])+x%*%estimatorLasso[2003:4002])
  
  HR_true <- as.numeric(x%*%beta_true[2003:4002])
  
  TRE <- Tre
  
  Tre[Tre==-1] <- 1
  
  Tre[which(HR_true > 0)] <- -1
  
  TP <- sum((Tre != -1) & (HR < 0))
  FN <- sum((Tre != -1) & (HR >= 0))
  
  FP <- sum((Tre == -1) & (HR < 0))
  TN <- sum((Tre == -1) & (HR >= 0))
  
  Acc_lasso[sim] <- (TP+TN)/(FP+FN+TP+TN)
  
  Tre <- TRE
  
  ################################################################################
  
  w <- c(rep(1, 2), rep(1, dim(X)[2]-2))
  
  alphas <- c(0, 0.1, 0.25, 0.5, 0.75, 0.9, 1)
  C <- rep(NA, length(alphas))
  
  for(l in 1:length(alphas)){
    cvfit_ELnet <- cv.glmnet(X,
                             Y_surv, 
                             family = "cox", 
                             alpha = alphas[l],
                             keep = TRUE,
                             penalty.factor = w)
    
    # choose the λ with best CV deviance (lower is better)
    lam_idx <- which.min(cvfit_ELnet$cvm)
    
    # out-of-fold risk scores for that λ
    oof_risk <- cvfit_ELnet$fit.preval[, lam_idx]
    
    C[l] <- 1-survival::concordance(Surv(Y_surv[, 1], Y_surv[, 2]) ~oof_risk)$concordance
    
    if(C[l] >= max(C[1:l])){
      estimatorEN <- as.vector(cvfit_ELnet$glmnet.fit$beta[, which.min(cvfit_ELnet$cvm)])
    }
  }
  
  C_Index_EN[sim] <- max(C)
  
  true_signal <- beta_true[3:(p+2)] != 0
  
  score <- abs(estimatorEN[3:(p+2)])
  
  roc_obj <- roc(
    response = true_signal,
    predictor = score,
    quiet=TRUE
  )
  
  AUC1_EN[sim] <- auc(roc_obj)
  
  
  true_signal <- beta_true[(p+2+1):(2*p+2)] != 0
  
  score <- abs(estimatorEN[(p+2+1):(2*p+2)])
  
  roc_obj <- roc(
    response = true_signal,
    predictor = score,
    quiet=TRUE
  )
  
  AUC2_EN[sim] <- auc(roc_obj)
  
  HR <- as.vector((estimatorEN[1]-estimatorEN[2])+x%*%estimatorEN[2003:4002])
  
  HR_true <- as.numeric(x%*%beta_true[2003:4002])
  
  TRE <- Tre
  
  Tre[Tre==-1] <- 1
  
  Tre[which(HR_true > 0)] <- -1
  
  TP <- sum((Tre != -1) & (HR < 0))
  FN <- sum((Tre != -1) & (HR >= 0))
  
  FP <- sum((Tre == -1) & (HR < 0))
  TN <- sum((Tre == -1) & (HR >= 0))
  
  Acc_EN[sim] <- (TP+TN)/(FP+FN+TP+TN)
  
  Tre <- TRE
  
  ##############################################################################
  ##############################################################################
  pre_index <- c(1:p)
  
  beta_true1 <- beta_true[3:(p+2)]
  beta_true2 <- beta_true[(p+2+1):(2*p+2)]
  
  estimator1 <- estimatorSGL[3:(length(pre_index)+2)]
  estimator2 <- estimatorSGL[(length(pre_index)+2+1):(2*length(pre_index)+2)]
  
  estimator11 <- rep(0, p)
  index11 <- pre_index[which(estimator1 != 0)]
  estimator11[index11] <- 1
  
  
  estimator22 <- rep(0, p)
  index22 <- pre_index[which(estimator2 != 0)]
  estimator22[index22] <- 1
  
  
  TP1 <- sum((beta_true1 != 0) & (estimator11 != 0))
  FN1 <- sum((beta_true1 != 0) & (estimator11 == 0))
  
  # Compute TPR
  TPR1_SGL[sim] <- TP1 / (TP1 + FN1)
  
  FP1 <- sum((beta_true1 == 0) & (estimator11 != 0))
  TN1 <- sum((beta_true1 == 0) & (estimator11 == 0))
  
  # Compute TPR
  FPR1_SGL[sim] <- FP1 / (FP1 + TN1)
  
  
  TP2 <- sum((beta_true2 != 0) & (estimator22 != 0))
  FN2 <- sum((beta_true2 != 0) & (estimator22 == 0))
  
  # Compute TPR
  TPR2_SGL[sim] <- TP2 / (TP2 + FN2)
  
  FP2 <- sum((beta_true2 == 0) & (estimator22 != 0))
  TN2 <- sum((beta_true2 == 0) & (estimator22 == 0))
  
  # Compute TPR
  FPR2_SGL[sim] <- FP2 / (FP2 + TN2)
  
  LR1_SGL[sim] <- TPR1_SGL[sim]/FPR1_SGL[sim]
  LR2_SGL[sim] <- TPR2_SGL[sim]/FPR2_SGL[sim]
  ##############################################################################
  ##############################################################################
  pre_index <- c(1:p)
  
  beta_true1 <- beta_true[3:(p+2)]
  beta_true2 <- beta_true[(p+2+1):(2*p+2)]
  
  estimator1 <- estimatorAL[3:(length(pre_index)+2)]
  estimator2 <- estimatorAL[(length(pre_index)+2+1):(2*length(pre_index)+2)]
  
  estimator11 <- rep(0, p)
  index11 <- pre_index[which(estimator1 != 0)]
  estimator11[index11] <- 1
  
  
  estimator22 <- rep(0, p)
  index22 <- pre_index[which(estimator2 != 0)]
  estimator22[index22] <- 1
  
  
  TP1 <- sum((beta_true1 != 0) & (estimator11 != 0))
  FN1 <- sum((beta_true1 != 0) & (estimator11 == 0))
  
  # Compute TPR
  TPR1_AL[sim] <- TP1 / (TP1 + FN1)
  
  FP1 <- sum((beta_true1 == 0) & (estimator11 != 0))
  TN1 <- sum((beta_true1 == 0) & (estimator11 == 0))
  
  # Compute TPR
  FPR1_AL[sim] <- FP1 / (FP1 + TN1)
  
  
  TP2 <- sum((beta_true2 != 0) & (estimator22 != 0))
  FN2 <- sum((beta_true2 != 0) & (estimator22 == 0))
  
  # Compute TPR
  TPR2_AL[sim] <- TP2 / (TP2 + FN2)
  
  FP2 <- sum((beta_true2 == 0) & (estimator22 != 0))
  TN2 <- sum((beta_true2 == 0) & (estimator22 == 0))
  
  # Compute TPR
  FPR2_AL[sim] <- FP2 / (FP2 + TN2)
  
  LR1_AL[sim] <- TPR1_AL[sim]/FPR1_AL[sim]
  LR2_AL[sim] <- TPR2_AL[sim]/FPR2_AL[sim]
  ##############################################################################
  pre_index <- c(1:p)
  
  beta_true1 <- beta_true[3:(p+2)]
  beta_true2 <- beta_true[(p+2+1):(2*p+2)]
  
  estimator1 <- estimatorLasso[3:(length(pre_index)+2)]
  estimator2 <- estimatorLasso[(length(pre_index)+2+1):(2*length(pre_index)+2)]
  
  estimator11 <- rep(0, p)
  index11 <- pre_index[which(estimator1 != 0)]
  estimator11[index11] <- 1
  
  
  estimator22 <- rep(0, p)
  index22 <- pre_index[which(estimator2 != 0)]
  estimator22[index22] <- 1
  
  
  TP1 <- sum((beta_true1 != 0) & (estimator11 != 0))
  FN1 <- sum((beta_true1 != 0) & (estimator11 == 0))
  
  # Compute TPR
  TPR1_lasso[sim] <- TP1 / (TP1 + FN1)
  
  FP1 <- sum((beta_true1 == 0) & (estimator11 != 0))
  TN1 <- sum((beta_true1 == 0) & (estimator11 == 0))
  
  # Compute TPR
  FPR1_lasso[sim] <- FP1 / (FP1 + TN1)
  
  
  TP2 <- sum((beta_true2 != 0) & (estimator22 != 0))
  FN2 <- sum((beta_true2 != 0) & (estimator22 == 0))
  
  # Compute TPR
  TPR2_lasso[sim] <- TP2 / (TP2 + FN2)
  
  FP2 <- sum((beta_true2 == 0) & (estimator22 != 0))
  TN2 <- sum((beta_true2 == 0) & (estimator22 == 0))
  
  # Compute TPR
  FPR2_lasso[sim] <- FP2 / (FP2 + TN2)
  
  LR1_lasso[sim] <- TPR1_lasso[sim]/FPR1_lasso[sim]
  LR2_lasso[sim] <- TPR2_lasso[sim]/FPR2_lasso[sim]
  ##############################################################################
  pre_index <- c(1:p)
  
  beta_true1 <- beta_true[3:(p+2)]
  beta_true2 <- beta_true[(p+2+1):(2*p+2)]
  
  estimator1 <- estimatorEN[3:(length(pre_index)+2)]
  estimator2 <- estimatorEN[(length(pre_index)+2+1):(2*length(pre_index)+2)]
  
  estimator11 <- rep(0, p)
  index11 <- pre_index[which(estimator1 != 0)]
  estimator11[index11] <- 1
  
  
  estimator22 <- rep(0, p)
  index22 <- pre_index[which(estimator2 != 0)]
  estimator22[index22] <- 1
  
  
  TP1 <- sum((beta_true1 != 0) & (estimator11 != 0))
  FN1 <- sum((beta_true1 != 0) & (estimator11 == 0))
  
  # Compute TPR
  TPR1_EN[sim] <- TP1 / (TP1 + FN1)
  
  FP1 <- sum((beta_true1 == 0) & (estimator11 != 0))
  TN1 <- sum((beta_true1 == 0) & (estimator11 == 0))
  
  # Compute TPR
  FPR1_EN[sim] <- FP1 / (FP1 + TN1)
  
  
  TP2 <- sum((beta_true2 != 0) & (estimator22 != 0))
  FN2 <- sum((beta_true2 != 0) & (estimator22 == 0))
  
  # Compute TPR
  TPR2_EN[sim] <- TP2 / (TP2 + FN2)
  
  FP2 <- sum((beta_true2 == 0) & (estimator22 != 0))
  TN2 <- sum((beta_true2 == 0) & (estimator22 == 0))
  
  # Compute TPR
  FPR2_EN[sim] <- FP2 / (FP2 + TN2)
  
  LR1_EN[sim] <- TPR1_EN[sim]/FPR1_EN[sim]
  LR2_EN[sim] <- TPR2_EN[sim]/FPR2_EN[sim]
}

