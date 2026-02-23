rm(list = ls())
source("simu2_fn.R")
library(expm)
library(MASS)

set.seed(1)

# n = 200; n_outlier = 90 #0 (0%), 20 (10%), 60 (30%), 90 (45%)
n = 50; n_outlier = 20 #0 (0%), 5 (10%), 15 (30%), 20 (40%)
B = 1000

# Kappa = c(5,5,5) # Case 1
# Kappa = c(25,5,5) # Case 2
Kappa = c(50,25,5) # Case 3

mu = diag(3)
outlier = Directional::rotation(c(1,0,0),c(1,1,1)/sqrt(3)) %*% mu 
U_mean = matrix(0, nrow = B, ncol = 3)
U_median = matrix(0, nrow = B, ncol = 3)

for (b in 1:B) {
    # generate sample
    P = rfWatson(n, mu, Kappa)
    # contamination
    id_ = sample(1:n, n_outlier)
    P[,,id_] = outlier
    # estimation
    U_mean_est= ex_mean_axial(P, U_init = outlier)$est 
    U_median_est = ex_median_axial(P, A_init = outlier)$est
    
    # save estimation error
    U_mean[b,] = c(acos(sum(abs(U_mean_est[,1]*mu[,1]))),
                   acos(sum(abs(U_mean_est[,2]*mu[,2]))),
                   acos(sum(abs(U_mean_est[,3]*mu[,3]))))
    U_median[b,] = c(acos(sum(abs(U_median_est[,1]*mu[,1]))),
                     acos(sum(abs(U_median_est[,2]*mu[,2]))),
                     acos(sum(abs(U_median_est[,3]*mu[,3]))))
}
# save.image(paste("simu2_1_outliers",n_outlier,"_n",n,".RData", sep = "")) # case 1
# save.image(paste("simu2_2_outliers",n_outlier,"_n",n,".RData", sep = "")) # case 2
save.image(paste("simu2_3_outliers",n_outlier,"_n",n,".RData", sep = "")) # case 3

# figure ####
rm(list = ls())

pdf("simu2_samples.pdf", width = 5, height = 5)
par(mfrow=c(3,3), mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
load("simu2_1_outliers0_n200.RData")
plot(P[2,1,], P[3,1,], asp = 1, xlim=c(-.2,.2), ylim = c(-.2,.2),
     xlab = expression(m[12]), ylab = expression(m[13]), 
     cex.lab = 1.2, cex.axis=1, col="#348ABD", pch=16)
plot(P[1,2,], P[3,2,], asp = 1, xlim=c(-.2,.2), ylim = c(-.2,.2),
     xlab = expression(m[21]), ylab = expression(m[23]), 
     cex.lab = 1.2, cex.axis=1, col="#348ABD", pch=16)
plot(P[1,3,], P[2,3,], asp = 1, xlim=c(-.2,.2), ylim = c(-.2,.2),
     xlab = expression(m[31]), ylab = expression(m[32]), 
     cex.lab = 1.2, cex.axis=1, col="#348ABD", pch=16)
load("simu2_2_outliers0_n200.RData")
plot(P[2,1,], P[3,1,], asp = 1, xlim=c(-.2,.2), ylim = c(-.2,.2),
     xlab = expression(m[12]), ylab = expression(m[13]), 
     cex.lab = 1.2, cex.axis=1, col="#A60628", pch=16)
plot(P[1,2,], P[3,2,], asp = 1, xlim=c(-.2,.2), ylim = c(-.2,.2),
     xlab = expression(m[21]), ylab = expression(m[23]),
     cex.lab = 1.2, cex.axis=1, col="#A60628", pch=16)
plot(P[1,3,], P[2,3,], asp = 1, xlim=c(-.2,.2), ylim = c(-.2,.2),
     xlab = expression(m[31]), ylab = expression(m[32]), 
     cex.lab = 1.2, cex.axis=1, col="#A60628", pch=16)
load("simu2_3_outliers0_n200.RData")
plot(P[2,1,], P[3,1,], asp = 1, xlim=c(-.2,.2), ylim = c(-.2,.2),
     xlab = expression(m[12]), ylab = expression(m[13]), 
     cex.lab = 1.2, cex.axis=1, col="#66C2A5", pch=16)
plot(P[1,2,], P[3,2,], asp = 1, xlim=c(-.2,.2), ylim = c(-.2,.2),
     xlab = expression(m[21]), ylab = expression(m[23]), 
     cex.lab = 1.2, cex.axis=1, col="#66C2A5", pch=16)
plot(P[1,3,], P[2,3,], asp = 1, xlim=c(-.2,.2), ylim = c(-.2,.2),
     xlab = expression(m[31]), ylab = expression(m[32]), 
     cex.lab = 1.2, cex.axis=1, col="#66C2A5", pch=16)
dev.off()

## confidence regions for case 1 ####
rm(list = ls())
# load("simu2_1_outliers20_n200.RData")
load("simu2_1_outliers5_n50.RData")
source("simu2_fn.R")
set.seed(10)
k = dim(P)[1]; r = dim(P)[2]; n = dim(P)[3]
## specify the duplication matrix
Dmat = matrix(0, k^2, k*(k+1)/2)
Dmat[1,] = c(1,0,0,0,0,0)
Dmat[5,] = c(0,0,0,1,0,0)
Dmat[9,] = c(0,0,0,0,0,1)
Dmat[2,] = Dmat[4,] = c(0, 1/sqrt(2), 0,0,0,0)
Dmat[3,] = Dmat[7,] = c(0,0, 1/sqrt(2),0,0,0)
Dmat[6,] = Dmat[8,] = c(0,0,0,0,1/sqrt(2),0)

est = ex_median_axial(P)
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

# KLH precalculate denominator elements of Vhat and Ghat:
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

C4hat = Gamma_hat %*% solve(Ghat) %*% Vhat %*% solve(Ghat) %*% t(Gamma_hat) # covariance matrix of vec(A)

## obtain Sigmahat, the sample covariance matrix of v4.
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

## perform bootstrap 
root_pivotal = rep(999,5000)
for (b in 1:5000) {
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
    
    ## obtain root stat
    diff_tangent_boot = matrix(Deltahat_boot %*% as.vector(Ahat_boot - Ahat), nrow = k) 
    root_pivotal[b] = n * t(vec_PRV(diff_tangent_boot, Mhat)) %*% ginv(Sigmahat_boot) %*% vec_PRV(diff_tangent_boot, Mhat) # ginv is used to avoid singularity for n=20
}
hist(root_pivotal) # extreme root statistics are produced
hist(root_pivotal[root_pivotal<40]) # distribution of root statistics after truncation

root_pivotal_trunc = root_pivotal[root_pivotal<40] # truncate unusual root value
critical = sort(root_pivotal_trunc)[length(root_pivotal_trunc)*0.95]

## sample v4, see Section S7.2 of the supplementary material for details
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

save(axial_bound_pivotal, root_pivotal, file = paste("simu2_pivotal_n", n, ".RData",sep=""))

## scatter plot
pdf(paste("simu2_m1_n",n,".pdf", sep=""), width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
plot(axial_bound_pivotal[2,1,], axial_bound_pivotal[3,1,], xlim = c(-.1,.1), ylim=c(-0.1,0.1),
     xlab = expression(m[12]), ylab = expression(m[13]), type="n",
     cex.lab = 1.4, cex.axis=1.4)
hull_idx <- chull(axial_bound_pivotal[2,1,], axial_bound_pivotal[3,1,])  # obtain the contours of confident region
hull_idx <- c(hull_idx, hull_idx[1])
hx <- axial_bound_pivotal[2,1,hull_idx]
hy <- axial_bound_pivotal[3,1,hull_idx]
t <- seq_along(hx)
sx <- spline(t, hx)$y
sy <- spline(t, hy)$y
lines(sx, sy, col = "red", lwd = 2) # confidence region
points(U_median_est[2,1], U_median_est[3,1],col="#D55E00",pch=17,cex=2)
points(U_mean_est[2,1], U_mean_est[3,1],col="#0072B2", pch=15,cex=2)
grid(col = adjustcolor("grey", alpha.f = 0.75))
legend("bottomright", legend = c("median","mean"),
       pch=c(17,15), col=c("#D55E00","#0072B2"),
       bty="n",cex=1.1)
dev.off()


pdf(paste("simu2_m2_n",n,".pdf", sep=""), width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
plot(axial_bound_pivotal[2,2,], axial_bound_pivotal[3,2,], xlim = c(-.1,.1), ylim=c(-0.1,0.1),
     xlab = expression(m[21]), ylab = expression(m[23]), type="n",
     cex.lab = 1.4, cex.axis=1.4)
hull_idx <- chull(axial_bound_pivotal[1,2,], axial_bound_pivotal[3,2,])  
hull_idx <- c(hull_idx, hull_idx[1])
hx <- axial_bound_pivotal[1,2,hull_idx]
hy <- axial_bound_pivotal[3,2,hull_idx]
t <- seq_along(hx)
sx <- spline(t, hx)$y
sy <- spline(t, hy)$y
lines(sx, sy, col = "red", lwd = 2) # confidence region
points(U_median_est[1,2], U_median_est[3,2],col="#D55E00",pch=17,cex=2)
points(U_mean_est[1,2], U_mean_est[3,2],col="#0072B2", pch=15,cex=2)
grid(col = adjustcolor("grey", alpha.f = 0.75))
legend("bottomright", legend = c("median","mean"),
       pch=c(17,15), col=c("#D55E00","#0072B2"),
       bty="n",cex=1.1)
dev.off()


pdf(paste("simu2_m3_n",n,".pdf", sep=""), width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
plot(axial_bound_pivotal[1,3,], axial_bound_pivotal[2,3,], xlim = c(-.1,.1), ylim=c(-0.1,0.1),
     xlab = expression(m[31]), ylab = expression(m[32]), type="n",
     cex.lab = 1.4, cex.axis=1.4)
hull_idx <- chull(axial_bound_pivotal[1,3,], axial_bound_pivotal[2,3,])  
hull_idx <- c(hull_idx, hull_idx[1])
hx <- axial_bound_pivotal[1,3,hull_idx]
hy <- axial_bound_pivotal[2,3,hull_idx]
t <- seq_along(hx)
sx <- spline(t, hx)$y
sy <- spline(t, hy)$y
lines(sx, sy, col = "red", lwd = 2) # confidence region
points(U_median_est[1,3], U_median_est[2,3],col="#D55E00",pch=17,cex=2)
points(U_mean_est[1,3], U_mean_est[2,3],col="#0072B2", pch=15,cex=2)
grid(col = adjustcolor("grey", alpha.f = 0.75))
legend("bottomright", legend = c("median","mean"),
       pch=c(17,15), col=c("#D55E00","#0072B2"),
       bty="n",cex=1.1)
dev.off()

# Table ####
## n=200
rm(list = ls())
result = NULL
for (n_outlier in c(0,20,60,90)) {
    load(paste("simu2_1_outliers",n_outlier,"_n200.RData", sep = ""))
    error = rbind(round(colMeans(U_mean), 4), round(apply(U_mean, 2, sd),4),
                  round(colMeans(U_median),4), round(apply(U_median, 2, sd),4))
    colnames(error) = c(paste(n_outlier,1:3, sep = "_"))
    row.names(error) = c("ex_mean", "ex_mean_sd", "ex_median", "ex_median_sd")
    result = cbind(result, error)
}
result

rm(list = ls())
result = NULL
for (n_outlier in c(0,20,60,90)) {
    load(paste("simu2_2_outliers",n_outlier,"_n200.RData", sep = ""))
    error = rbind(round(colMeans(U_mean), 4), round(apply(U_mean, 2, sd),4),
                  round(colMeans(U_median),4), round(apply(U_median, 2, sd),4))
    colnames(error) = c(paste(n_outlier,1:3, sep = "_"))
    row.names(error) = c("ex_mean", "ex_mean_sd", "ex_median", "ex_median_sd")
    result = cbind(result, error)
}
result

rm(list = ls())
result = NULL
for (n_outlier in c(0,20,60,90)) {
    load(paste("simu2_3_outliers",n_outlier,"_n200.RData", sep = ""))
    error = rbind(round(colMeans(U_mean), 4), round(apply(U_mean, 2, sd),4),
                  round(colMeans(U_median),4), round(apply(U_median, 2, sd),4))
    colnames(error) = c(paste(n_outlier,1:3, sep = "_"))
    row.names(error) = c("ex_mean", "ex_mean_sd", "ex_median", "ex_median_sd")
    result = cbind(result, error)
}
result

## n=50

rm(list = ls())
result = NULL
for (n_outlier in c(0,5,15,20)) {
    load(paste("simu2_1_outliers",n_outlier,"_n50.RData", sep = ""))
    error = rbind(round(colMeans(U_mean), 4), round(apply(U_mean, 2, sd),4),
                  round(colMeans(U_median),4), round(apply(U_median, 2, sd),4))
    colnames(error) = c(paste(n_outlier,1:3, sep = "_"))
    row.names(error) = c("ex_mean", "ex_mean_sd", "ex_median", "ex_median_sd")
    result = cbind(result, error)
}
result

rm(list = ls())
result = NULL
for (n_outlier in c(0,5,15,20)) {
    load(paste("simu2_2_outliers",n_outlier,"_n50.RData", sep = ""))
    error = rbind(round(colMeans(U_mean), 4), round(apply(U_mean, 2, sd),4),
                  round(colMeans(U_median),4), round(apply(U_median, 2, sd),4))
    colnames(error) = c(paste(n_outlier,1:3, sep = "_"))
    row.names(error) = c("ex_mean", "ex_mean_sd", "ex_median", "ex_median_sd")
    result = cbind(result, error)
}
result

rm(list = ls())
result = NULL
for (n_outlier in c(0,5,15,20)) {
    load(paste("simu2_3_outliers",n_outlier,"_n50.RData", sep = ""))
    error = rbind(round(colMeans(U_mean), 4), round(apply(U_mean, 2, sd),4),
                  round(colMeans(U_median),4), round(apply(U_median, 2, sd),4))
    colnames(error) = c(paste(n_outlier,1:3, sep = "_"))
    row.names(error) = c("ex_mean", "ex_mean_sd", "ex_median", "ex_median_sd")
    result = cbind(result, error)
}
result

