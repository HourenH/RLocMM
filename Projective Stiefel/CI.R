# this simulation aims to explore the confidence regions with a small sample size
library(Directional)
library(MASS)
library(rgl)
library(expm)

# 1. estimate the population value ####
# A0, population value without contamination; A0_cont, population value at 10% contamination. sample size = 500, repeat for 1000 independence Monte Carlo runs.
# we only present the coverage rate of A0_cont in the supplement
rm(list = ls())
source("simu2_fn.R")
mu = diag(3)
outlier = Directional::rotation(c(1,0,0),c(1,1,1)/sqrt(3)) %*% mu 

Kappa = c(5,5,5)
n = 500; n_outliers = 100 # 10% contamination level


A0_sample = A0_cont_sample = array(0, dim = c(3,3,1000))
set.seed(100)
for (z_ in 1:1000) {
    # generate a sample
    P = rfWatson(500, mu, Kappa)
    A_est = ex_median_axial(P, A_init = mu)$A_est
    # estimate under contamination
    id_ = sample(1:n, n_outliers)
    P_cont = P
    P_cont[,,id_] = outlier
    Acont_est = ex_median_axial(P_cont, A_init = A_est)$A_est
    # align the sign of each column and save the estimate
    A_est = sapply(1:3, function(r){
        ifelse(acos(sum(mu[,r] * A_est[,r])) > pi/2, -1, 1) * A_est[,r]
    })
    Acont_est = sapply(1:3, function(r){
        ifelse(acos(sum(mu[,r] * Acont_est[,r])) > pi/2, -1, 1) * Acont_est[,r]
    })
    A0_sample[,,z_] = A_est
    A0_cont_sample[,,z_] = Acont_est
}
A0 = apply(A0_sample, c(1,2), mean)
A0_cont = apply(A0_cont_sample, c(1,2), mean)
save(A0, A0_cont, file="A0.Rdata")


# 2. establish the confidence region using the asymptotic chi-squared distribution ####
rm(list = ls())
source("simu2_fn.R")

n = 20; n_outliers = 4
# n = 50; n_outliers = 10
Kappa = c(5,5,5)
mu = diag(3)
outlier = Directional::rotation(c(1,0,0),c(1,1,1)/sqrt(3)) %*% mu 
Ahat_asym = array(0, dim = c(3,3,500))
Mhat_asym = array(0, dim = c(3,3,500))
Sigmahat_asym = array(0, dim = c(3,3,500))
Deltahat_asym = array(0, dim = c(9,9,500))

Dmat = matrix(0, 9, 6) # specify the duplication matrix
Dmat[1,] = c(1,0,0,0,0,0)
Dmat[5,] = c(0,0,0,1,0,0)
Dmat[9,] = c(0,0,0,0,0,1)
Dmat[2,] = Dmat[4,] = c(0, 1/sqrt(2), 0,0,0,0)
Dmat[3,] = Dmat[7,] = c(0,0, 1/sqrt(2),0,0,0)
Dmat[6,] = Dmat[8,] = c(0,0,0,0,1/sqrt(2),0)

# repeat 500 times to obtain the coverage accuracy
for (z_ in 1:500) {
    ## generate a sample
    set.seed(10+z_)
    P = rfWatson(n, mu, Kappa)
    id_ = sample(1:n, n_outliers)
    P[,,id_] = outlier
    k=dim(P)[1]; r=dim(P)[2]
    ## obtain the covariance matrix of n^{1/2} v4(dpi (Ahat - A0))
    est = ex_median_axial(P)
    Ajhat_vec = sapply(1:r, function(j){
        Aj = matrix(0,k,k)
        Aj[upper.tri(Aj, diag = T)] = est$Aj_est[,j]
        Aj[lower.tri(Aj)] = t(Aj)[lower.tri(Aj)]
        as.vector(Aj)
    })
    
    
    Gamma_j_hat_list = list()
    for (j in 1:3) {
        eig_Aj = eigen(matrix(Ajhat_vec[,j], 3))
        Gamma_j_hat = matrix(0,3,6)
        for (h in 2:3) {
            Gamma_j_hat = Gamma_j_hat +
                eig_Aj$vectors[,h] %*% t(kronecker(eig_Aj$vectors[,1], eig_Aj$vectors[,h])) %*% Dmat / (eig_Aj$values[1] - eig_Aj$values[h])
        }
        Gamma_j_hat_list[[j]] = Gamma_j_hat
    }
    Gamma_hat = as.matrix(Matrix::bdiag(Gamma_j_hat_list))
    
    # precalculate the dominator of Vhat and Ghat 
    chat = rep(0, n)
    for (i in 1:n) {
        chat[i] = norm(matrix(Ajhat_vec[,1], 3) - P[,1,i] %*% t(P[,1,i]), "F")^2 +
            norm(matrix(Ajhat_vec[,2], 3) - P[,2,i] %*% t(P[,2,i]), "F")^2 +
            norm(matrix(Ajhat_vec[,3], 3) - P[,3,i] %*% t(P[,3,i]), "F")^2
    }
    
    Vhat = NULL; Ghat = NULL
    for (j in 1:r) {
        Vjhat = NULL; Gjhat = NULL
        for (h in 1:r) {
            Vjh_hat = matrix(rowMeans(sapply(1:n, function(i){
                Xi = P[,,i]
                diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec[,j], nrow = k))
                diff_h = v1(Xi[,h] %*% t(Xi[,h]) - matrix(Ajhat_vec[,h], nrow = k))
                (diff_j %*% t(diff_h)) / chat[i]
            })), nrow = k*(k+1)/2)
            if (h == j){
                Gjh_hat = matrix(rowMeans(sapply(1:n, function(i){
                    Xi = P[,,i]
                    diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec[,j], nrow = k))
                    diag(k*(k+1)/2)/sqrt(chat[i]) - diff_j %*% t(diff_j)/(chat[i])^(3/2)
                })), nrow = k*(k+1)/2)
            } else {
                Gjh_hat = matrix(rowMeans(sapply(1:n, function(i){
                    Xi = P[,,i]
                    diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec[,j], nrow = k))
                    diff_h = v1(Xi[,h] %*% t(Xi[,h]) - matrix(Ajhat_vec[,h], nrow = k))
                    -diff_j %*% t(diff_h) / (chat[i])^(3/2)
                })), nrow = k*(k+1)/2)
            }
            Vjhat = cbind(Vjhat, Vjh_hat)
            Gjhat = cbind(Gjhat, Gjh_hat)
        }
        Vhat = rbind(Vhat, Vjhat)
        Ghat = rbind(Ghat, Gjhat)
    }
    
    C4hat = Gamma_hat %*% solve(Ghat) %*% Vhat %*% solve(Ghat) %*% t(Gamma_hat) # covariance matrix of n^{1/2}*vec(A - A0)
    
    Ahat = est$A_est; Mhat = est$est
    Shat = svd(Ahat)$u; That = svd(Ahat)$v; Lhat = svd(Ahat)$d
    
    Deltahat = matrix(0, k*r, k*r)
    for (j in 1:(r-1)) {
        for (alpha in (j+1):r) {
            Deltahat = Deltahat +
                (kronecker(That[,j], Shat[,alpha]) - kronecker(That[,alpha], Shat[,j])) %*% t(kronecker(That[,j], Shat[,alpha]) - kronecker(That[,alpha], Shat[,j])) / (Lhat[j]+Lhat[alpha])
        }
    }
    
    Jhat = matrix(0, r*(2*k-r-1)/2, k*r); e = diag(r)
    Jhat[1,] = as.vector(Mhat[,1] %*% t(e[,2]) - Mhat[,2] %*% t(e[,1])) / sqrt(2) 
    Jhat[2,] = as.vector(Mhat[,1] %*% t(e[,3]) - Mhat[,3] %*% t(e[,1])) / sqrt(2)
    Jhat[3,] = as.vector(Mhat[,2] %*% t(e[,3]) - Mhat[,3] %*% t(e[,2])) / sqrt(2)
    
    Sigmahat = Jhat %*% Deltahat %*% C4hat %*% t(Deltahat) %*% t(Jhat)
    # save for obtaining covarage accuracy
    Ahat_asym[,,z_] = Ahat; Mhat_asym[,,z_] = Mhat; Sigmahat_asym[,,z_] = Sigmahat; Deltahat_asym[,,z_] = Deltahat
}

## sample M0 for plot using estimates from the last Monte Carlo run
axial_bound_asym = array(0, dim = c(3,3,5000))
set.seed(20)
for (i in 1:5000) {
    u = rnorm(3) # sample from uniform distribution on the sphere
    u = u / sqrt(sum(u^2))
    
    v = sqrt(qchisq(0.95,3)) * sqrtm(Sigmahat) %*% u / sqrt(n)
    # recover the matrix on the tangent plane
    diff_tangent = v[1] * (Mhat[,1] %*% t(e[,2]) - Mhat[,2] %*% t(e[,1])) / sqrt(2) +
        v[2] * (Mhat[,1] %*% t(e[,3]) - Mhat[,3] %*% t(e[,1])) / sqrt(2) +
        v[3] * (Mhat[,2] %*% t(e[,3]) - Mhat[,3] %*% t(e[,2])) / sqrt(2)
    
    axial_bound_asym[,,i] = Mhat %*% expm(t(Mhat) %*% diff_tangent)
}

save(axial_bound_asym, Ahat_asym, Mhat_asym, Sigmahat_asym, Deltahat_asym, file = "Mhat_asym.RData") # n=20
# save(axial_bound_asym, Ahat_asym, Mhat_asym, Sigmahat_asym, Deltahat_asym, file = "Mhat_asym_n50.RData") # n=50

## 2.1 coverage accuracy of asymptotic confidence region ####
rm(list = ls())
source("simu2_fn.R")
load("Mhat_asym.RData"); n = 20
# load("Mhat_asym_n50.RData");  n=50

load("A0.RData")

# coverage rate for A0_cont
cover = 0
root_asymp = rep(999, 500)
for (i in 1:500) {
    # align the sign A0_cont with Ahat
    A0_cont_aligned = sapply(1:3, function(r){
        ifelse(acos(sum(A0_cont[, r] * Ahat_asym[,r,i])) > pi/2, -1, 1) * A0_cont[, r]
    })
    
    diff = matrix((Deltahat_asym[,,i] %*% as.vector(Ahat_asym[ , ,i] - A0_cont_aligned)), 3)
    root = n * t(vec_PRV(diff, Mhat_asym[,,i])) %*% solve(Sigmahat_asym[,,i]) %*% vec_PRV(diff, Mhat_asym[,,i])
    root_asymp[i] = root
    if (root <= qchisq(0.95,3)) { cover = cover + 1 }
}
hist(root_asymp)
cover / 500 # coverage rate of asym

# coverage rate for A0
cover = 0
root_asymp = rep(999, 500)
for (i in 1:500) {
    # align the sign A0 with Ahat
    A0_aligned = sapply(1:3, function(r){
        ifelse(acos(sum(A0[, r] * Ahat_asym[,r,i])) > pi/2, -1, 1) * A0[, r]
    })
    
    diff = matrix((Deltahat_asym[,,i] %*% as.vector(Ahat_asym[ , ,i] - A0_aligned)), 3)
    root = n * t(vec_PRV(diff, Mhat_asym[,,i])) %*% solve(Sigmahat_asym[,,i]) %*% vec_PRV(diff, Mhat_asym[,,i])
    root_asymp[i] = root
    if (root <= qchisq(0.95,3)) { cover = cover + 1 }
}
hist(root_asymp)
cover / 500 # coverage rate of asym


# 3. establish the confidence region using the pivotal bootstrap confidence region ####
rm(list = ls())
source("simu2_fn.R")
n = 20; n_outliers = 4
# n = 50; n_outliers = 10
Kappa = c(5,5,5)
mu = diag(3)
outlier = Directional::rotation(c(1,0,0),c(1,1,1)/sqrt(3)) %*% mu 
Ahat_pivotal = array(0, dim = c(3,3,500))
Mhat_pivotal = array(0, dim = c(3,3,500))
Sigmahat_pivotal = array(0, dim = c(3,3,500))
Deltahat_pivotal = array(0, dim = c(9,9,500))
critical_pivotal = rep(999,500)

Dmat = matrix(0, 9, 6) # specify the duplication matrix
Dmat[1,] = c(1,0,0,0,0,0)
Dmat[5,] = c(0,0,0,1,0,0)
Dmat[9,] = c(0,0,0,0,0,1)
Dmat[2,] = Dmat[4,] = c(0, 1/sqrt(2), 0,0,0,0)
Dmat[3,] = Dmat[7,] = c(0,0, 1/sqrt(2),0,0,0)
Dmat[6,] = Dmat[8,] = c(0,0,0,0,1/sqrt(2),0)

for (z_ in 1:500) {
    ## generate a sample
    set.seed(10+z_)
    P = rfWatson(n, mu, Kappa)
    id_ = sample(1:n, n_outliers)
    P[,,id_] = outlier
    k=dim(P)[1]; r=dim(P)[2]
    
    est = ex_median_axial(P)
    Ahat = est$A_est; Mhat = est$est
    Shat = svd(Ahat)$u; That = svd(Ahat)$v; Lhat = svd(Ahat)$d
    
    Deltahat = matrix(0, k*r, k*r)
    for (j in 1:(r-1)) {
        for (alpha in (j+1):r) {
            Deltahat = Deltahat +
                (kronecker(That[,j], Shat[,alpha]) - kronecker(That[,alpha], Shat[,j])) %*% t(kronecker(That[,j], Shat[,alpha]) - kronecker(That[,alpha], Shat[,j])) / (Lhat[j]+Lhat[alpha])
        }
    }
    Ajhat_vec = sapply(1:r, function(j){
        Aj = matrix(0,k,k)
        Aj[upper.tri(Aj, diag = T)] = est$Aj_est[,j]
        Aj[lower.tri(Aj)] = t(Aj)[lower.tri(Aj)]
        as.vector(Aj)
    })
    
    ## obtain sample covariance matrix of vec(A)
    Gamma_j_hat_list = list()
    for (j in 1:3) {
        eig_Aj = eigen(matrix(Ajhat_vec[,j], 3))
        Gamma_j_hat = matrix(0,3,6)
        for (h in 2:3) {
            Gamma_j_hat = Gamma_j_hat +
                eig_Aj$vectors[,h] %*% t(kronecker(eig_Aj$vectors[,1], eig_Aj$vectors[,h])) %*% Dmat / (eig_Aj$values[1] - eig_Aj$values[h])
        }
        Gamma_j_hat_list[[j]] = Gamma_j_hat
    }
    Gamma_hat = as.matrix(Matrix::bdiag(Gamma_j_hat_list))
    chat = rep(0, n)
    for (i in 1:n) {
        chat[i] = norm(matrix(Ajhat_vec[,1], 3) - P[,1,i] %*% t(P[,1,i]), "F")^2 +
            norm(matrix(Ajhat_vec[,2], 3) - P[,2,i] %*% t(P[,2,i]), "F")^2 +
            norm(matrix(Ajhat_vec[,3], 3) - P[,3,i] %*% t(P[,3,i]), "F")^2
    }
    
    Vhat = NULL; Ghat = NULL
    for (j in 1:r) {
        Vjhat = NULL; Gjhat = NULL
        for (h in 1:r) {
            Vjh_hat = matrix(rowMeans(sapply(1:n, function(i){
                Xi = P[,,i]
                diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec[,j], nrow = k))
                diff_h = v1(Xi[,h] %*% t(Xi[,h]) - matrix(Ajhat_vec[,h], nrow = k))
                (diff_j %*% t(diff_h)) / chat[i]
            })), nrow = k*(k+1)/2)
            if (h == j){
                Gjh_hat = matrix(rowMeans(sapply(1:n, function(i){
                    Xi = P[,,i]
                    diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec[,j], nrow = k))
                    diag(k*(k+1)/2)/sqrt(chat[i]) - diff_j %*% t(diff_j)/(chat[i])^(3/2)
                })), nrow = k*(k+1)/2)
            } else {
                Gjh_hat = matrix(rowMeans(sapply(1:n, function(i){
                    Xi = P[,,i]
                    diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec[,j], nrow = k))
                    diff_h = v1(Xi[,h] %*% t(Xi[,h]) - matrix(Ajhat_vec[,h], nrow = k))
                    -diff_j %*% t(diff_h) / (chat[i])^(3/2)
                })), nrow = k*(k+1)/2)
            }
            Vjhat = cbind(Vjhat, Vjh_hat)
            Gjhat = cbind(Gjhat, Gjh_hat)
        }
        Vhat = rbind(Vhat, Vjhat)
        Ghat = rbind(Ghat, Gjhat)
    }
    
    C4hat = Gamma_hat %*% solve(Ghat) %*% Vhat %*% solve(Ghat) %*% t(Gamma_hat) # covariance matrix of n^{1/2} vec(Ahat-A0)
    Jhat = matrix(0, r*(2*k-r-1)/2, k*r); e = diag(r)
    Jhat[1,] = as.vector(Mhat[,1] %*% t(e[,2]) - Mhat[,2] %*% t(e[,1])) / sqrt(2) 
    Jhat[2,] = as.vector(Mhat[,1] %*% t(e[,3]) - Mhat[,3] %*% t(e[,1])) / sqrt(2)
    Jhat[3,] = as.vector(Mhat[,2] %*% t(e[,3]) - Mhat[,3] %*% t(e[,2])) / sqrt(2)
    Sigmahat = Jhat %*% Deltahat %*% C4hat %*% t(Deltahat) %*% t(Jhat)
    
    Ahat_pivotal[,,z_] = Ahat; Mhat_pivotal[,,z_] = Mhat; Sigmahat_pivotal[,,z_] = Sigmahat; Deltahat_pivotal[,,z_] = Deltahat
    ## perform bootstrap 
    root_pivotal = rep(999,1000)
    for (b in 1:1000) {
        id_ = sample(1:n, size = n, replace = TRUE)
        sign_ = ifelse(runif(n)>0.5, 1, -1)
        P_boot = sweep(P[,,id_], 3, sign_, `*`) # assign arbitrary signs
        
        ## bootstrap estimates
        est_boot = ex_median_axial(P_boot) 
        Ajhat_vec_boot = sapply(1:r, function(j){
            Aj = matrix(0,nrow = k, ncol = k)
            Aj[upper.tri(Aj, diag = T)] = est_boot$Aj_est[,j]
            Aj[lower.tri(Aj)] = t(Aj)[lower.tri(Aj)]
            as.vector(Aj)
        })
        
        Gamma_j_hat_boot_list = list()
        for (j in 1:r) {
            eig_Aj_boot = eigen(matrix(Ajhat_vec_boot[,j], nrow = k))
            Gamma_j_hat_boot = matrix(0, k, k*(k+1)/2)
            for (h in 2:k) {
                Gamma_j_hat_boot = Gamma_j_hat_boot + 
                    eig_Aj_boot$vectors[,h] %*% t(kronecker(eig_Aj_boot$vectors[,1], eig_Aj_boot$vectors[,h])) %*% Dmat / (eig_Aj_boot$values[1] - eig_Aj_boot$values[h])
            }
            Gamma_j_hat_boot_list[[j]] = Gamma_j_hat_boot
        }
        Gamma_hat_boot = as.matrix(Matrix::bdiag(Gamma_j_hat_boot_list)) 
        
        chat_boot = sapply(1:n, function(i){
            Xi = P_boot[,,i]
            sum(sapply(1:r, function(ell){
                diff = matrix(Ajhat_vec_boot[,ell], nrow = k) - Xi[,ell] %*% t(Xi[,ell])
                sum(diff^2)}))
        }) 
        
        Vhat_boot = NULL; Ghat_boot = NULL
        for (j in 1:r) {
            Vjhat_boot = NULL; Gjhat_boot = NULL
            for (h in 1:r) {
                Vjh_hat_boot = matrix(rowMeans(sapply(1:n, function(i){
                    Xi = P_boot[,,i]
                    diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec_boot[,j], nrow = k))
                    diff_h = v1(Xi[,h] %*% t(Xi[,h]) - matrix(Ajhat_vec_boot[,h], nrow = k))
                    (diff_j %*% t(diff_h)) / chat_boot[i]
                })), nrow = k*(k+1)/2)
                if (h == j){
                    Gjh_hat_boot = matrix(rowMeans(sapply(1:n, function(i){
                        Xi = P_boot[,,i]
                        diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec_boot[,j], nrow = k))
                        diag(k*(k+1)/2)/sqrt(chat_boot[i]) - diff_j %*% t(diff_j)/(chat_boot[i])^(3/2) 
                    })), nrow = k*(k+1)/2)
                } else {
                    Gjh_hat_boot = matrix(rowMeans(sapply(1:n, function(i){
                        Xi = P_boot[,,i]
                        diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec_boot[,j], nrow = k))
                        diff_h = v1(Xi[,h] %*% t(Xi[,h]) - matrix(Ajhat_vec_boot[,h], nrow = k))
                        -diff_j %*% t(diff_h) / (chat_boot[i])^(3/2)
                    })), nrow = k*(k+1)/2)
                }
                Vjhat_boot = cbind(Vjhat_boot, Vjh_hat_boot)
                Gjhat_boot = cbind(Gjhat_boot, Gjh_hat_boot)
            }
            Vhat_boot = rbind(Vhat_boot, Vjhat_boot)
            Ghat_boot = rbind(Ghat_boot, Gjhat_boot)
        }
        
        C4hat_boot = Gamma_hat_boot %*% solve(Ghat_boot) %*% Vhat_boot %*% solve(Ghat_boot) %*% t(Gamma_hat_boot) 
        
        Ahat_boot = est_boot$A_est; Mhat_boot = est_boot$est
        Shat_boot = svd(Ahat_boot)$u; That_boot = svd(Ahat_boot)$v; Lhat_boot = svd(Ahat_boot)$d
        
        Deltahat_boot = matrix(0, k*r, k*r)
        for (j in 1:(r-1)) {
            for(alpha in (j+1):r){
                L_sum = Lhat_boot[j] + Lhat_boot[alpha]
                kron1 = kronecker(That_boot[,j], Shat_boot[,alpha])
                kron2 = kronecker(That_boot[,alpha], Shat_boot[,j])
                Deltahat_boot = Deltahat_boot + ((kron1 - kron2) %*% t(kron1 - kron2) / L_sum)
            }
        }
        Jhat_boot = matrix(0, r*(2*k-r-1)/2, k*r); e = diag(r)
        Jhat_boot[1,] = as.vector(Mhat_boot[,1] %*% t(e[,2]) - Mhat_boot[,2] %*% t(e[,1])) / sqrt(2) 
        Jhat_boot[2,] = as.vector(Mhat_boot[,1] %*% t(e[,3]) - Mhat_boot[,3] %*% t(e[,1])) / sqrt(2)
        Jhat_boot[3,] = as.vector(Mhat_boot[,2] %*% t(e[,3]) - Mhat_boot[,3] %*% t(e[,2])) / sqrt(2)
        Sigmahat_boot = Jhat_boot %*% Deltahat_boot %*% C4hat_boot %*% t(Deltahat_boot) %*% t(Jhat_boot)
        
        ## obtain root stat
        diff_tangent_boot = matrix(Deltahat_boot %*% as.vector(Ahat_boot - Ahat), nrow = k) 
        root_pivotal[b] = n * t(vec_PRV(diff_tangent_boot, Mhat)) %*% ginv(Sigmahat_boot) %*% vec_PRV(diff_tangent_boot, Mhat) # ginv is used to avoid singularity for n=20
    }
    
    root_pivotal_trunc = root_pivotal[root_pivotal<40] # truncate unusual root value
    critical = sort(root_pivotal_trunc)[length(root_pivotal_trunc)*0.95]
    critical_pivotal[z_] = critical
}


hist(root_pivotal[root_pivotal<40], probability = T)
curve(dchisq(x, df = 3), 
      col = "red", lwd = 2, add = TRUE)

## sample M0
axial_bound_pivotal = array(0, dim = c(3,3,5000))
set.seed(20)
for (i in 1:5000) {
    u = rnorm(3) # sample from uniform distribution on the sphere
    u = u / sqrt(sum(u^2))
    
    v = sqrt(critical) * sqrtm(Sigmahat) %*% u / sqrt(n)
    # recover the matrix on the tangent plane
    diff_tangent = v[1] * (Mhat[,1] %*% t(e[,2]) - Mhat[,2] %*% t(e[,1])) / sqrt(2) +
        v[2] * (Mhat[,1] %*% t(e[,3]) - Mhat[,3] %*% t(e[,1])) / sqrt(2) +
        v[3] * (Mhat[,2] %*% t(e[,3]) - Mhat[,3] %*% t(e[,2])) / sqrt(2)
    
    axial_bound_pivotal[,,i] = Mhat %*% expm(t(Mhat) %*% diff_tangent)
}

save(axial_bound_pivotal, Ahat_pivotal, Mhat_pivotal, Sigmahat_pivotal, Deltahat_pivotal, critical_pivotal, file = "Mhat_pivotal.RData")
# save(axial_bound_pivotal, Ahat_pivotal, Mhat_pivotal, Sigmahat_pivotal, Deltahat_pivotal, critical_pivotal, file = "Mhat_pivotal_n50.RData")


## 3.1 coverage accuracy ####
rm(list = ls())
source("simu2_fn.R")
load("Mhat_pivotal.RData"); n=20
# load("Mhat_pivotal_n50.RData"); n=50

load("A0.RData")

## coverage accuracy for A0_cont
cover = 0
root_pivotal = rep(999, 500)
for (i in 1:500) {
    # align the sign A0_cont with Ahat
    A0_cont_aligned = sapply(1:3, function(r){
        ifelse(acos(sum(A0_cont[, r] * Ahat_pivotal[,r,i])) > pi/2, -1, 1) * A0_cont[, r]
    })
    
    diff = matrix((Deltahat_pivotal[,,i] %*% as.vector(Ahat_pivotal[,,i] - A0_cont_aligned)), 3)
    root = n * t(vec_PRV(diff, Mhat_pivotal[,,i])) %*% solve(Sigmahat_pivotal[,,i]) %*% vec_PRV(diff, Mhat_pivotal[,,i])
    root_pivotal[i] = root
    if (root <= critical_pivotal[i]) { cover = cover + 1 }
}
hist(root_pivotal)
cover / 500 # coverage rate of asym


cover = 0
root_pivotal = rep(999, 500)
for (i in 1:500) {
    # align the sign A0 with Ahat
    A0_aligned = sapply(1:3, function(r){
        ifelse(acos(sum(A0[, r] * Ahat_pivotal[,r,i])) > pi/2, -1, 1) * A0[, r]
    })
    
    diff = matrix((Deltahat_pivotal[,,i] %*% as.vector(Ahat_pivotal[,,i] - A0_aligned)), 3)
    root = n * t(vec_PRV(diff, Mhat_pivotal[,,i])) %*% solve(Sigmahat_pivotal[,,i]) %*% vec_PRV(diff, Mhat_pivotal[,,i])
    root_pivotal[i] = root
    if (root <= critical_pivotal[i]) { cover = cover + 1 }
}

hist(root_pivotal)
cover / 500 # coverage rate of asym
length(which(root_pivotal>critical_pivotal))


# figure ####
rm(list = ls())
source("simu2_fn.R")
# n = 50; n_outliers = 10
n = 20; n_outliers = 4

Kappa = c(5,5,5)
mu = diag(3)
outlier = Directional::rotation(c(1,0,0),c(1,1,1)/sqrt(3)) %*% mu
set.seed(10)
P = rfWatson(n, mu, Kappa)
id_ = sample(1:n, n_outliers)
P[,,id_] = outlier
k=r=3
## 
## obtain the covariance matrix of n^{1/2} v4(dpi (Ahat - A0))
est = ex_median_axial(P)
Ajhat_vec = sapply(1:r, function(j){
    Aj = matrix(0,k,k)
    Aj[upper.tri(Aj, diag = T)] = est$Aj_est[,j]
    Aj[lower.tri(Aj)] = t(Aj)[lower.tri(Aj)]
    as.vector(Aj)
})

Dmat = matrix(0, k^2, k*(k+1)/2) # specify the duplication matrix
Dmat[1,] = c(1,0,0,0,0,0)
Dmat[5,] = c(0,0,0,1,0,0)
Dmat[9,] = c(0,0,0,0,0,1)
Dmat[2,] = Dmat[4,] = c(0, 1/sqrt(2), 0,0,0,0)
Dmat[3,] = Dmat[7,] = c(0,0, 1/sqrt(2),0,0,0)
Dmat[6,] = Dmat[8,] = c(0,0,0,0,1/sqrt(2),0)


Gamma_j_hat_list = list()
for (j in 1:3) {
    eig_Aj = eigen(matrix(Ajhat_vec[,j], 3))
    Gamma_j_hat = matrix(0,3,6)
    for (h in 2:3) {
        Gamma_j_hat = Gamma_j_hat +
            eig_Aj$vectors[,h] %*% t(kronecker(eig_Aj$vectors[,1], eig_Aj$vectors[,h])) %*% Dmat / (eig_Aj$values[1] - eig_Aj$values[h])
    }
    Gamma_j_hat_list[[j]] = Gamma_j_hat
}
Gamma_hat = as.matrix(Matrix::bdiag(Gamma_j_hat_list))

chat = rep(0, n)
for (i in 1:n) {
    chat[i] = norm(matrix(Ajhat_vec[,1], 3) - P[,1,i] %*% t(P[,1,i]), "F")^2 +
        norm(matrix(Ajhat_vec[,2], 3) - P[,2,i] %*% t(P[,2,i]), "F")^2 +
        norm(matrix(Ajhat_vec[,3], 3) - P[,3,i] %*% t(P[,3,i]), "F")^2
}

Vhat = NULL; Ghat = NULL
for (j in 1:r) {
    Vjhat = NULL; Gjhat = NULL
    for (h in 1:r) {
        Vjh_hat = matrix(rowMeans(sapply(1:n, function(i){
            Xi = P[,,i]
            diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec[,j], nrow = k))
            diff_h = v1(Xi[,h] %*% t(Xi[,h]) - matrix(Ajhat_vec[,h], nrow = k))
            (diff_j %*% t(diff_h)) / chat[i]
        })), nrow = k*(k+1)/2)
        if (h == j){
            Gjh_hat = matrix(rowMeans(sapply(1:n, function(i){
                Xi = P[,,i]
                diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec[,j], nrow = k))
                diag(k*(k+1)/2)/sqrt(chat[i]) - diff_j %*% t(diff_j)/(chat[i])^(3/2)
            })), nrow = k*(k+1)/2)
        } else {
            Gjh_hat = matrix(rowMeans(sapply(1:n, function(i){
                Xi = P[,,i]
                diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec[,j], nrow = k))
                diff_h = v1(Xi[,h] %*% t(Xi[,h]) - matrix(Ajhat_vec[,h], nrow = k))
                -diff_j %*% t(diff_h) / (chat[i])^(3/2)
            })), nrow = k*(k+1)/2)
        }
        Vjhat = cbind(Vjhat, Vjh_hat)
        Gjhat = cbind(Gjhat, Gjh_hat)
    }
    Vhat = rbind(Vhat, Vjhat)
    Ghat = rbind(Ghat, Gjhat)
}

C4hat = Gamma_hat %*% solve(Ghat) %*% Vhat %*% solve(Ghat) %*% t(Gamma_hat) # covariance matrix of n^{1/2}*vec(A - A0)

Ahat = est$A_est; Mhat = est$est
Shat = svd(Ahat)$u; That = svd(Ahat)$v; Lhat = svd(Ahat)$d

Deltahat = matrix(0, k*r, k*r)
for (j in 1:(r-1)) {
    for (alpha in (j+1):r) {
        Deltahat = Deltahat +
            (kronecker(That[,j], Shat[,alpha]) - kronecker(That[,alpha], Shat[,j])) %*% t(kronecker(That[,j], Shat[,alpha]) - kronecker(That[,alpha], Shat[,j])) / (Lhat[j]+Lhat[alpha])
    }
}

Jhat = matrix(0, r*(2*k-r-1)/2, k*r); e = diag(r)
Jhat[1,] = as.vector(Mhat[,1] %*% t(e[,2]) - Mhat[,2] %*% t(e[,1])) / sqrt(2) 
Jhat[2,] = as.vector(Mhat[,1] %*% t(e[,3]) - Mhat[,3] %*% t(e[,1])) / sqrt(2)
Jhat[3,] = as.vector(Mhat[,2] %*% t(e[,3]) - Mhat[,3] %*% t(e[,2])) / sqrt(2)

Sigmahat = Jhat %*% Deltahat %*% C4hat %*% t(Deltahat) %*% t(Jhat)

axial_bound_asym = array(0, dim = c(3,3,5000))
set.seed(20)
for (i in 1:5000) {
    u = rnorm(3) # sample from uniform distribution on the sphere
    u = u / sqrt(sum(u^2))
    
    v = sqrt(qchisq(0.95,3)) * sqrtm(Sigmahat) %*% u / sqrt(n)
    # recover the matrix on the tangent plane
    diff_tangent = v[1] * (Mhat[,1] %*% t(e[,2]) - Mhat[,2] %*% t(e[,1])) / sqrt(2) +
        v[2] * (Mhat[,1] %*% t(e[,3]) - Mhat[,3] %*% t(e[,1])) / sqrt(2) +
        v[3] * (Mhat[,2] %*% t(e[,3]) - Mhat[,3] %*% t(e[,2])) / sqrt(2)
    
    axial_bound_asym[,,i] = Mhat %*% expm(t(Mhat) %*% diff_tangent)
}

## perform bootstrap 
root_pivotal = rep(999,1000)
Sigmahat_pivotal = array(0, dim=c(3,3,1000))
for (b in 1:1000) {
    set.seed(b)
    id_ = sample(1:n, size = n, replace = TRUE)
    sign_ = ifelse(runif(n)>0.5, 1, -1)
    P_boot = sweep(P[,,id_], 3, sign_, `*`) # assign arbitrary signs
    
    ## bootstrap estimates
    est_boot = ex_median_axial(P_boot) 
    Ajhat_vec_boot = sapply(1:r, function(j){
        Aj = matrix(0,nrow = k, ncol = k)
        Aj[upper.tri(Aj, diag = T)] = est_boot$Aj_est[,j]
        Aj[lower.tri(Aj)] = t(Aj)[lower.tri(Aj)]
        as.vector(Aj)
    })
    
    Gamma_j_hat_boot_list = list()
    for (j in 1:r) {
        eig_Aj_boot = eigen(matrix(Ajhat_vec_boot[,j], nrow = k))
        Gamma_j_hat_boot = matrix(0, k, k*(k+1)/2)
        for (h in 2:k) {
            Gamma_j_hat_boot = Gamma_j_hat_boot + 
                eig_Aj_boot$vectors[,h] %*% t(kronecker(eig_Aj_boot$vectors[,1], eig_Aj_boot$vectors[,h])) %*% Dmat / (eig_Aj_boot$values[1] - eig_Aj_boot$values[h])
        }
        Gamma_j_hat_boot_list[[j]] = Gamma_j_hat_boot
    }
    Gamma_hat_boot = as.matrix(Matrix::bdiag(Gamma_j_hat_boot_list)) 
    
    chat_boot = sapply(1:n, function(i){
        Xi = P_boot[,,i]
        sum(sapply(1:r, function(ell){
            diff = matrix(Ajhat_vec_boot[,ell], nrow = k) - Xi[,ell] %*% t(Xi[,ell])
            sum(diff^2)}))
    }) 
    
    Vhat_boot = NULL; Ghat_boot = NULL
    for (j in 1:r) {
        Vjhat_boot = NULL; Gjhat_boot = NULL
        for (h in 1:r) {
            Vjh_hat_boot = matrix(rowMeans(sapply(1:n, function(i){
                Xi = P_boot[,,i]
                diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec_boot[,j], nrow = k))
                diff_h = v1(Xi[,h] %*% t(Xi[,h]) - matrix(Ajhat_vec_boot[,h], nrow = k))
                (diff_j %*% t(diff_h)) / chat_boot[i]
            })), nrow = k*(k+1)/2)
            if (h == j){
                Gjh_hat_boot = matrix(rowMeans(sapply(1:n, function(i){
                    Xi = P_boot[,,i]
                    diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec_boot[,j], nrow = k))
                    diag(k*(k+1)/2)/sqrt(chat_boot[i]) - diff_j %*% t(diff_j)/(chat_boot[i])^(3/2) 
                })), nrow = k*(k+1)/2)
            } else {
                Gjh_hat_boot = matrix(rowMeans(sapply(1:n, function(i){
                    Xi = P_boot[,,i]
                    diff_j = v1(Xi[,j] %*% t(Xi[,j]) - matrix(Ajhat_vec_boot[,j], nrow = k))
                    diff_h = v1(Xi[,h] %*% t(Xi[,h]) - matrix(Ajhat_vec_boot[,h], nrow = k))
                    -diff_j %*% t(diff_h) / (chat_boot[i])^(3/2)
                })), nrow = k*(k+1)/2)
            }
            Vjhat_boot = cbind(Vjhat_boot, Vjh_hat_boot)
            Gjhat_boot = cbind(Gjhat_boot, Gjh_hat_boot)
        }
        Vhat_boot = rbind(Vhat_boot, Vjhat_boot)
        Ghat_boot = rbind(Ghat_boot, Gjhat_boot)
    }
    
    C4hat_boot = Gamma_hat_boot %*% solve(Ghat_boot) %*% Vhat_boot %*% solve(Ghat_boot) %*% t(Gamma_hat_boot) 
    
    Ahat_boot = est_boot$A_est; Mhat_boot = est_boot$est
    Shat_boot = svd(Ahat_boot)$u; That_boot = svd(Ahat_boot)$v; Lhat_boot = svd(Ahat_boot)$d
    
    Deltahat_boot = matrix(0, k*r, k*r)
    for (j in 1:(r-1)) {
        for(alpha in (j+1):r){
            L_sum = Lhat_boot[j] + Lhat_boot[alpha]
            kron1 = kronecker(That_boot[,j], Shat_boot[,alpha])
            kron2 = kronecker(That_boot[,alpha], Shat_boot[,j])
            Deltahat_boot = Deltahat_boot + ((kron1 - kron2) %*% t(kron1 - kron2) / L_sum)
        }
    }
    Jhat_boot = matrix(0, r*(2*k-r-1)/2, k*r); e = diag(r)
    Jhat_boot[1,] = as.vector(Mhat_boot[,1] %*% t(e[,2]) - Mhat_boot[,2] %*% t(e[,1])) / sqrt(2) 
    Jhat_boot[2,] = as.vector(Mhat_boot[,1] %*% t(e[,3]) - Mhat_boot[,3] %*% t(e[,1])) / sqrt(2)
    Jhat_boot[3,] = as.vector(Mhat_boot[,2] %*% t(e[,3]) - Mhat_boot[,3] %*% t(e[,2])) / sqrt(2)
    Sigmahat_boot = Jhat_boot %*% Deltahat_boot %*% C4hat_boot %*% t(Deltahat_boot) %*% t(Jhat_boot)
    Sigmahat_pivotal[,,b] = Sigmahat_boot
    
    ## obtain root stat
    diff_tangent_boot = matrix(Deltahat_boot %*% as.vector(Ahat_boot - Ahat), nrow = k) 
    root_pivotal[b] = n * t(vec_PRV(diff_tangent_boot, Mhat)) %*% ginv(Sigmahat_boot) %*% vec_PRV(diff_tangent_boot, Mhat) # ginv is used to avoid singularity for n=20
}

root_pivotal_trunc = root_pivotal[root_pivotal<40] # truncate unusual root value
critical = sort(root_pivotal_trunc)[length(root_pivotal_trunc)*0.95]

## obtain ratio of eigenvalue of Sigmahat, for root > 40
ratio = sapply(which(root_pivotal>40), function(i){
    L = eigen(Sigmahat_pivotal[,,i])$values
    L[1]/L[3] })
ratio = sapply(1:1000, function(i){
    L = eigen(Sigmahat_pivotal[,,i])$values
    L[1]/L[3] })
hist(ratio[ratio<1000])
hist(ratio[root_pivotal<40])


## sample M0
axial_bound_pivotal = array(0, dim = c(3,3,5000))
set.seed(20)
for (i in 1:5000) {
    u = rnorm(3) # sample from uniform distribution on the sphere
    u = u / sqrt(sum(u^2))
    
    v = sqrt(critical) * sqrtm(Sigmahat) %*% u / sqrt(n)
    # recover the matrix on the tangent plane
    diff_tangent = v[1] * (Mhat[,1] %*% t(e[,2]) - Mhat[,2] %*% t(e[,1])) / sqrt(2) +
        v[2] * (Mhat[,1] %*% t(e[,3]) - Mhat[,3] %*% t(e[,1])) / sqrt(2) +
        v[3] * (Mhat[,2] %*% t(e[,3]) - Mhat[,3] %*% t(e[,2])) / sqrt(2)
    
    axial_bound_pivotal[,,i] = Mhat %*% expm(t(Mhat) %*% diff_tangent)
}

## first axial 
axial1 = t(P[,1,])

pdf(paste("../../figures/CI_axial1_n",n,".pdf", sep = ""), width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
plot(axial1[,2], axial1[,3], xlim = c(-.1,.1), ylim=c(-0.1,0.1),
     xlab = expression(m[12]), ylab = expression(m[13]), type="n",
     cex.lab = 1.4, cex.axis=1.4)
grid(col = adjustcolor("grey", alpha.f = 0.75))
hull_idx <- chull(axial_bound_asym[2,1,], axial_bound_asym[3,1,])
hull_idx <- c(hull_idx, hull_idx[1])
hx <- axial_bound_asym[2,1,hull_idx]
hy <- axial_bound_asym[3,1,hull_idx]
t <- seq_along(hx)
sx <- spline(t, hx)$y
sy <- spline(t, hy)$y
lines(sx, sy, col = "#0072B2", lwd = 2.5) # confidence region
hull_idx <- chull(axial_bound_pivotal[2,1,], axial_bound_pivotal[3,1,])
hull_idx <- c(hull_idx, hull_idx[1])
hx <- axial_bound_pivotal[2,1,hull_idx]
hy <- axial_bound_pivotal[3,1,hull_idx]
t <- seq_along(hx)
sx <- spline(t, hx)$y
sy <- spline(t, hy)$y
lines(sx, sy, col = "#009E73", lwd = 2, lty=2.5) # confidence region
legend("bottomright", legend = c("pivotal bootstrap","asymptotic"), 
       lty = c(2,1), col=c("#009E73","#0072B2"), cex=1.2, lwd=c(2.5,2.5))
dev.off()

## second axial
axial2 = t(P[,2,])

pdf(paste("../../figures/CI_axial2_n",n,".pdf", sep = ""), width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
plot(axial2[,1], axial2[,3], xlim = c(-.1,.1), ylim=c(-0.1,0.1),
     xlab = expression(m[21]), ylab = expression(m[23]), type="n",
     cex.lab = 1.4, cex.axis=1.4)
grid(col = adjustcolor("grey", alpha.f = 0.75))
hull_idx <- chull(axial_bound_asym[1,2,], axial_bound_asym[3,2,])
hull_idx <- c(hull_idx, hull_idx[1])
hx <- axial_bound_asym[1,2,hull_idx]
hy <- axial_bound_asym[3,2,hull_idx]
t <- seq_along(hx)
sx <- spline(t, hx)$y
sy <- spline(t, hy)$y
lines(sx, sy, col = "#0072B2", lwd = 2.5) # confidence region
hull_idx <- chull(axial_bound_pivotal[1,2,], axial_bound_pivotal[3,2,])
hull_idx <- c(hull_idx, hull_idx[1])
hx <- axial_bound_pivotal[1,2,hull_idx]
hy <- axial_bound_pivotal[3,2,hull_idx]
t <- seq_along(hx)
sx <- spline(t, hx)$y
sy <- spline(t, hy)$y
lines(sx, sy, col = "#009E73", lwd = 2, lty=2.5) # confidence region
legend("bottomright", legend = c("pivotal bootstrap","asymptotic"), 
       lty = c(2,1), col=c("#009E73","#0072B2"), cex=1.2, lwd=c(2.5,2.5))
dev.off()

## third axial
axial3 = t(P[,3,])

pdf(paste("../../figures/CI_axial3_n",n,".pdf", sep = ""), width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
plot(axial3[,2], axial3[,3], xlim = c(-.1,.1), ylim=c(-0.1,0.1),
     xlab = expression(m[31]), ylab = expression(m[32]), type="n",
     cex.lab = 1.4, cex.axis=1.4)
grid(col = adjustcolor("grey", alpha.f = 0.75))
hull_idx <- chull(axial_bound_asym[1,3,], axial_bound_asym[2,3,])
hull_idx <- c(hull_idx, hull_idx[1])
hx <- axial_bound_asym[1,3,hull_idx]
hy <- axial_bound_asym[2,3,hull_idx]
t <- seq_along(hx)
sx <- spline(t, hx)$y
sy <- spline(t, hy)$y
lines(sx, sy, col = "#0072B2", lwd = 2.5) # confidence region
hull_idx <- chull(axial_bound_pivotal[1,3,], axial_bound_pivotal[2,3,])
hull_idx <- c(hull_idx, hull_idx[1])
hx <- axial_bound_pivotal[1,3,hull_idx]
hy <- axial_bound_pivotal[2,3,hull_idx]
t <- seq_along(hx)
sx <- spline(t, hx)$y
sy <- spline(t, hy)$y
lines(sx, sy, col = "#009E73", lwd = 2, lty=2.5) # confidence region
legend("bottomright", legend = c("pivotal bootstrap","asymptotic"), 
       lty = c(2,1), col=c("#009E73","#0072B2"), cex=1.2, lwd=c(2.5,2.5))
dev.off()
