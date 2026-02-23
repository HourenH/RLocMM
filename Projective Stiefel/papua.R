rm(list = ls())

library(Directional)
library(MASS)
library(rgl)
library(expm)
# 1. pivotal bootstrap confidence region ####
load("axial.RData")
source("simu2_fn.R")
set.seed(10)

P = axial2 
rm(axial, axial1, axial2, axial3, axial4, axial5, axial6, axial7, axial8)
k = dim(P)[1]; r = dim(P)[2]; n = dim(P)[3]

## specify the duplication matrix
Dmat = matrix(0, k^2, k*(k+1)/2)
Dmat[1,] = c(1,0,0,0,0,0)
Dmat[5,] = c(0,0,0,1,0,0)
Dmat[9,] = c(0,0,0,0,0,1)
Dmat[2,] = Dmat[4,] = c(0, 1/sqrt(2), 0,0,0,0)
Dmat[3,] = Dmat[7,] = c(0,0, 1/sqrt(2),0,0,0)
Dmat[6,] = Dmat[8,] = c(0,0,0,0,1/sqrt(2),0)
# test_v1 = c(1,sqrt(2)*2, sqrt(2)*3, 4, sqrt(2)*5, 6)
# matrix(Dmat %*% test_v1,3) # recover to a symmetric matrix
# t(Dmat) %*% Dmat # should be identity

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

C4hat = Gamma_hat %*% solve(Ghat) %*% Vhat %*% solve(Ghat) %*% t(Gamma_hat) # covariance matrix of vec(A)

Jhat = matrix(0, r*(2*k-r-1)/2, k*r); e = diag(r)
Jhat[1,] = as.vector(Mhat[,1] %*% t(e[,2]) - Mhat[,2] %*% t(e[,1])) / sqrt(2) 
Jhat[2,] = as.vector(Mhat[,1] %*% t(e[,3]) - Mhat[,3] %*% t(e[,1])) / sqrt(2)
Jhat[3,] = as.vector(Mhat[,2] %*% t(e[,3]) - Mhat[,3] %*% t(e[,2])) / sqrt(2)
Sigmahat = Jhat %*% Deltahat %*% C4hat %*% t(Deltahat) %*% t(Jhat)

## perform bootstrap 
root_pivotal = rep(999,5000)
for (b in 1:5000) {
    set.seed(200+b)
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
hist(root_pivotal[root_pivotal<40], probability = T)
curve(dchisq(x, df = 3), 
      col = "red", lwd = 2, add = TRUE)

root_pivotal_trunc = root_pivotal[root_pivotal<40] # truncate unusual root value
critical = sort(root_pivotal_trunc)[length(root_pivotal_trunc)*0.95]

## sample M0, see Section S7.2 of the supplementary for details
count = total_count = 0
axial_bound_pivotal = array(0, dim = c(3,3,5000))
set.seed(20)
while (count<5000) {
    total_count = total_count + 1
    u = rnorm(3,0,1.5)
    
    if(sum(u^2) <= critical){
        # locate in the confidence region
        count = count + 1
        v = sqrtm(Sigmahat) %*% u / sqrt(n) # sample v4
        
        # recover the matrix on the tangent plane
        diff_tangent = v[1] * (Mhat[,1] %*% t(e[,2]) - Mhat[,2] %*% t(e[,1])) / sqrt(2) +
            v[2] * (Mhat[,1] %*% t(e[,3]) - Mhat[,3] %*% t(e[,1])) / sqrt(2) +
            v[3] * (Mhat[,2] %*% t(e[,3]) - Mhat[,3] %*% t(e[,2])) / sqrt(2)
        
        axial_bound_pivotal[,,count] = Mhat %*% expm(t(Mhat) %*% diff_tangent)
    }
}
count/total_count

# save(axial_bound_pivotal, root_pivotal, file = "papua_axial_bound.RData")


# 2. analyze axial data in region 2 (outliers 5,11,18,20) ####
rm(list = ls())
load("axial.RData")
source("simu2_fn.R")
set.seed(200)
P = axial2
# remove the first and third outliers
P_sub = P[,,-c(5,18)]
# contaminate data by doubling the second and fourth outliers
P_cont = array(0, dim = c(3,3,23))
P_cont[,,1:19] = P_sub
P_cont[,,20:21] = P[,,11]; P_cont[,,22:23] = P[,,20]

rm(axial, axial1, axial2, axial3, axial4, axial5, axial6, axial7, axial8)


# column vectors stands for t, b, p axes
M_mean_subset = ex_mean_axial(P_sub)$est # remove outliers
M_mean = ex_mean_axial(P)$est
M_mean_cont = ex_mean_axial(P_cont)$est

M_median_subset = ex_median_axial(P_sub)$est # remove outliers
M_median = ex_median_axial(P)$est
M_median_cont = ex_median_axial(P_cont)$est

# bootstrap to derive the standard error
set.seed(300)
M_mean_subset_boot = M_mean_boot = M_mean_cont_boot = M_median_subset_boot = M_median_boot = M_median_cont_boot = array(0, dim = c(3,3,1000))
for (b in 1:1000) {
    id_sub = sample(1:19, 19, replace = T); id_ = sample(1:21, 21, replace = T); id_cont = sample(1:23, 23, replace = T)
    P_sub_boot = P_sub[,,id_sub]; P_boot = P[,,id_]; P_cont_boot = P_cont[,,id_cont]
    # sample mean 
    M_mean_subset_boot[,,b] = ex_mean_axial(P_sub_boot)$est 
    M_mean_boot[,,b] = ex_mean_axial(P_boot)$est
    M_mean_cont_boot[,,b] = ex_mean_axial(P_cont_boot)$est
    
    # spatial median
    M_median_subset_boot[,,b] = ex_median_axial(P_sub_boot)$est
    M_median_boot[,,b] = ex_median_axial(P_boot)$est
    M_median_cont_boot[,,b] = ex_median_axial(P_cont_boot)$est
}
save(M_mean_boot, M_mean_subset_boot, M_mean_cont_boot,
     M_median_boot, M_median_subset_boot, M_median_cont_boot,
     file = "papua_se.RData")
# load("papua_se.RData") # skip the bootstrap procedure

# table 3 
boot_se <- function(M, boot_array){
    # compute the standard error of angular distance for the sample mean and spatial median via bootstrap estimates
    errors = sapply(1:dim(boot_array)[3], function(i){
        est_boot = boot_array[,,i]
        sapply(1:dim(M)[2], function(j){
            acos(abs(sum(est_boot[,j] * M[,j])))
        })
    })
    apply(errors, 1, sd)
}

as.vector(round(M_mean,3)) # up to sign
se_mean = boot_se(M_mean, M_mean_boot)
round(se_mean,4)

as.vector(round(M_median,3))
se_median = boot_se(M_median, M_median_boot)
round(se_median, 4)

as.vector(round(M_mean_subset,3))
se_mean_sub = boot_se(M_mean_subset, M_mean_subset_boot)
round(se_mean_sub,4)

as.vector(round(M_median_subset,3))
se_median_sub = boot_se(M_median_subset, M_median_subset_boot)
round(se_median_sub,4)

as.vector(round(M_mean_cont,3))
se_mean_cont = boot_se(M_mean_cont, M_mean_cont_boot)
round(se_mean_cont,4)

as.vector(round(M_median_cont,3))
se_median_cont = boot_se(M_median_cont, M_median_cont_boot)
round(se_median_cont,4)

# 3. aerial plot for each axes ####
load("papua_axial_bound.RData")
## T axis ####
T_axis = P[,1,]
T_axis = t(apply(T_axis, 2, function(Ti){
    ifelse(acos(sum(Ti * M_median[,1])) > pi/2, -1, 1) * Ti
    })) # move to the same hemisphere
R = rotation(M_median[,1],c(1,0,0)) # rotate coordinate 
T_rot = T_axis %*% t(R)
T_rot[20,] = - T_rot[20,] # match sign for plots
T_mean_rot = - R %*% M_mean[,1] # match sign with M_median_sub
T_mean_subset_rot = - R %*% M_mean_subset[,1]
T_mean_cont_rot = - R %*% M_mean_cont[,1]

T_median_rot = R %*% M_median[,1]
T_median_subset_rot = R %*% M_median_subset[,1]
T_median_cont_rot = R %*% M_median_cont[,1]

T_bound_rot = t(R %*% axial_bound_pivotal[,1,])

pdf("figures/papua_T.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
plot(T_rot[,2], T_rot[,3], xlim = c(-.25,.25), ylim=c(-0.25,0.25),
     xlab = expression(T[2]), ylab = expression(T[3]), 
     cex.lab = 1.4, cex.axis=1.4, pch=15)
grid(col = adjustcolor("grey", alpha.f = 0.75))
# generate the contour of confidence regions
hull_idx = chull(T_bound_rot[,2], T_bound_rot[,3])  
hull_idx = c(hull_idx, hull_idx[1])
hull_idx = hull_idx[-c(3,21)] # make the contour smoother
hx = T_bound_rot[hull_idx, 2]
hy = T_bound_rot[hull_idx, 3]
t = seq_along(hx)
sx = spline(t, hx, n = 50)$y
sy = spline(t, hy, n = 50)$y
lines(sx, sy, col = "red", lwd = 2) # confidence region

points(T_mean_rot[2], T_mean_rot[3],col="#0072B2",pch=16,cex=2)
points(T_mean_subset_rot[2], T_mean_subset_rot[3],col="#8C510A", pch=16,cex=2)
points(T_mean_cont_rot[2], T_mean_cont_rot[3], col="#009E73",pch=16,cex=2)

points(T_median_rot[2], T_median_rot[3],col="#D55E00",pch=17,cex=2)
points(T_median_subset_rot[2], T_median_subset_rot[3],col="#F0E442",pch=17,cex=2)
points(T_median_cont_rot[2], T_median_cont_rot[3],col="#CC79A7",pch=17, cex=2)

legend("bottomright", legend = c("mean","mean_sub","mean_cont","median","median_sub","median_cont"),
       pch=c(rep(16,3), rep(17,3)),
       col=c("#0072B2","#8C510A","#009E73","#D55E00","#F0E442","#CC79A7"), 
       bty="n",cex=1.5,ncol =2)
dev.off()

rgl.open()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.7)
points3d(T_rot, col="#666666", size=4, depth_mask = F)
points3d(T_bound_rot, alpha=0.2, col="grey70", size=5, depth_mask = F)
legend3d("topright", legend = c("mean","mean_sub","mean_cont","median","median_sub","median_cont"),
         pch=c(rep(16,3), rep(17,3)),
         col=c("#0072B2","#8C510A","#009E73","#D55E00","#F0E442","#CC79A7"),
         bty="n", cex=1, ncol =3, pt.cex = 1.5)
viewMatrix = matrix(c(-0.003378993, -0.031737365,  0.999490380,  0,
                    0.997712135,  0.067377582,  0.005512496,  0,
                    -0.067518175, 0.997222722,  0.031437084,  0,
                    0,  0,  0,  1), nrow = 4)
rgl.viewpoint(zoom = 0.7, userMatrix = viewMatrix)
par3d(ignoreExtent=T)
pch3d(t(T_mean_rot)*1.05, col="#0072B2", 
      pch = 16, radius = 0.035, depth_mask = F)
pch3d(t(T_mean_subset_rot)*1.05, col="#8C510A",
      pch = 16, radius = 0.035)
pch3d(t(T_mean_cont_rot)*1.05, color = "#009E73", 
      pch = 16, radius = 0.035)

pch3d(t(T_median_rot)*1.1,col="#D55E00", 
      pch = 17, radius = 0.035)
pch3d(t(T_median_subset_rot)*1.1,col="#F0E442",
      pch = 17, radius = 0.035)
pch3d(t(T_median_cont_rot)*1.1,col="#CC79A7", 
      pch = 17, radius = 0.035)
pch3d(T_rot[c(5,11,18,20),], pch=1, color = "red", cex = 0.5, alpha=0.5)
text3d(T_rot[c(5,18),]*1.1+c(-0.05,0.1,0), texts=c(1,3), cex=0.8, col="red", lit=F)
text3d(T_rot[c(11,20),]*1.15, texts=c(2,4), cex=0.8, col="red", lit=F)
rgl.snapshot("figures/papua3D_T.png")


## B axis ####
B_axis = P[,2,]
B_axis = t(apply(B_axis, 2, function(Bi){
    ifelse(acos(sum(Bi * M_median[,2])) > pi/2, -1, 1) * Bi
})) # move to the same hemisphere
R = rotation(M_median[,2],c(1,0,0)) # rotate coordinate
B_rot = B_axis %*% t(R)
B_mean_rot = -R %*% M_mean[,2]
B_mean_subset_rot = -R %*% M_mean_subset[,2]
B_mean_cont_rot = -R %*% M_mean_cont[,2]

B_median_rot = R %*% M_median[,2]
B_median_subset_rot = R %*% M_median_subset[,2]
B_median_cont_rot = R %*% M_median_cont[,2]

B_bound_rot = t(R %*% axial_bound_pivotal[,2,])

pdf("figures/papua_B.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
plot(B_rot[,2], B_rot[,3], xlim = c(-.25,.25), ylim=c(-0.25,0.25),
     xlab = expression(B[2]), ylab = expression(B[3]), 
     cex.lab = 1.4, cex.axis=1.4, pch=15)
grid(col = adjustcolor("grey", alpha.f = 0.75))
# generate the contour of confidence region
hull_idx = chull(B_bound_rot[,2], B_bound_rot[,3])  
hull_idx = c(hull_idx, hull_idx[1])
hull_idx = hull_idx[-16] # smoothen the contour 
hx = B_bound_rot[hull_idx, 2]
hy = B_bound_rot[hull_idx, 3]
t = seq_along(hx)
sx = spline(t, hx)$y
sy = spline(t, hy)$y
lines(sx, sy, col = "red", lwd = 2)
points(B_mean_rot[2], B_mean_rot[3],col="#0072B2",pch=16,cex=2)
points(B_mean_subset_rot[2], B_mean_subset_rot[3],col="#8C510A", pch=16,cex=2)
points(B_mean_cont_rot[2], B_mean_cont_rot[3],col="#009E73",pch=16,cex=2)

points(B_median_rot[2], B_median_rot[3],col="#D55E00",pch=17,cex=2)
points(B_median_subset_rot[2], B_median_subset_rot[3],col="#F0E442",pch=17,cex=2)
points(B_median_cont_rot[2], B_median_cont_rot[3],col="#CC79A7",pch=17,cex=2)
legend("bottomright", legend = c("mean","mean_sub","mean_cont","median","median_sub","median_cont"),
       pch=c(rep(16,3), rep(17,3)),
       col=c("#0072B2","#8C510A","#009E73","#D55E00","#F0E442","#CC79A7"), 
       bty="n",cex=1.5,ncol =2)
dev.off()


rgl.open()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.7)
points3d(B_rot, col="#666666", size=4, depth_mask = F)
points3d(B_bound_rot, alpha=0.2, col="grey70", size=5, depth_mask = F)
legend3d("topright", legend = c("mean","mean_sub","mean_cont","median","median_sub","median_cont"),
         pch=c(rep(16,3), rep(17,3)),
         col=c("#0072B2","#8C510A","#009E73","#D55E00","#F0E442","#CC79A7"),
         bty="n", cex=1, ncol =3, pt.cex = 1.5)
viewMatrix = matrix(c(0.01645437, 0.01451300, 0.99975920, 0,
                      0.99240077, 0.12170836, -0.01810006, 0,
                      -0.12194180, 0.99245954, -0.01240008, 0,
                      0, 0, 0, 1), 4)
rgl.viewpoint(zoom = 0.7, userMatrix = viewMatrix)
par3d(ignoreExtent=T)
pch3d(t(B_mean_rot)*1.1, col="#0072B2", 
      pch = 16, radius = 0.035)
pch3d(t(B_mean_subset_rot)*1.1, col="#8C510A",
      pch = 16, radius = 0.035)
pch3d(t(B_mean_cont_rot)*1.1, col="#009E73", 
      pch = 16, radius = 0.035)

pch3d(t(B_median_rot)*1.1,col="#D55E00", 
      pch = 17, radius = 0.035)
pch3d(t(B_median_subset_rot)*1.1,col="#F0E442",
      pch = 17, radius = 0.035)
pch3d(-t(B_median_cont_rot)*1.1,col="#CC79A7", 
      pch = 17, radius = 0.035)
pch3d(B_rot[c(5,11,18,20),], pch=1, color = "red",cex = 0.5, alpha=0.5)
text3d(B_rot[c(11,18,20),]*1.1, texts=2:4, cex=0.8, col="red", lit=F)
text3d(B_rot[5,]+c(0.15,0.1,-0.1), texts = 1, cex = 0.8, col="red", lit=F)
rgl.snapshot("figures/papua3D_B.png")


## P axis ####
P_axis = P[,3,]
P_axis = t(apply(P_axis, 2, function(Pi){
    ifelse(acos(sum(Pi * M_median[,3])) > pi/2, -1, 1) * Pi
})) # move to the same hemisphere
R = rotation(M_median[,3],c(1,0,0)) # rotate coordinate
P_rot = P_axis %*% t(R)

P_mean_rot = R %*% M_mean[,3]
P_mean_subset_rot = R %*% M_mean_subset[,3]
P_mean_cont_rot = R %*% M_mean_cont[,3]

P_median_rot = R %*% M_median[,3]
P_median_subset_rot = R %*% M_median_subset[,3]
P_median_cont_rot = R %*% M_median_cont[,3]

P_bound_rot = t(R %*% axial_bound_pivotal[,3,])

pdf("figures/papua_P.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
plot(P_rot[,2], P_rot[,3], xlim = c(-.25,.25), ylim=c(-0.25,0.25),
     xlab = expression(P[2]), ylab = expression(P[3]), 
     cex.lab = 1.4, cex.axis=1.4, pch=15)
grid(col = adjustcolor("grey", alpha.f = 0.75))
# generate the contour of confidence regions
hull_idx <- chull(P_bound_rot[,2], P_bound_rot[,3])  
hull_idx <- c(hull_idx, hull_idx[1])
hx <- P_bound_rot[hull_idx, 2]
hy <- P_bound_rot[hull_idx, 3]
t <- seq_along(hx)
sx <- spline(t, hx)$y
sy <- spline(t, hy)$y
lines(sx, sy, col = "red", lwd = 2)
points(P_mean_rot[2], P_mean_rot[3],col="#0072B2",pch=16,cex=2)
points(P_mean_subset_rot[2], P_mean_subset_rot[3],col="#8C510A", pch=16,cex=2)
points(P_mean_cont_rot[2], P_mean_cont_rot[3],col="#009E73", pch=16,cex=2)

points(P_median_rot[2], P_median_rot[3],col="#D55E00",pch=17,cex=2)
points(P_median_subset_rot[2], P_median_subset_rot[3],col="#F0E442",pch=17,cex=2)
points(P_median_cont_rot[2], P_median_cont_rot[3],col="#CC79A7",pch=17,cex=2)
legend("bottomright", legend = c("mean","mean_sub","mean_cont","median","median_sub","median_cont"),
       pch=c(rep(16,3), rep(17,3)),
       col=c("#0072B2","#8C510A","#009E73","#D55E00","#F0E442","#CC79A7"), 
       bty="n",cex=1.5,ncol =2)
dev.off()
      
rgl.open()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.7)
points3d(P_rot, col="#666666", size=4)
points3d(P_bound_rot, alpha=0.2, col="grey70", size=5)
legend3d("topright", legend = c("mean","mean_sub","mean_cont","median","median_sub","median_cont"),
         pch=c(rep(16,3), rep(17,3)),
         col=c("#0072B2","#8C510A","#009E73","#D55E00","#F0E442","#CC79A7"),
         bty="n", cex=1, ncol =3, pt.cex = 1.5)
viewMatrix = matrix(c(0.01732519, 0.04099900, 0.99900883, 0,
                      0.98590761, 0.16557534, -0.02389303, 0,
                      -0.16639090, 0.98534447, -0.03755261, 0,
                      0, 0, 0, 1), 4)
rgl.viewpoint(zoom = 0.7, userMatrix = viewMatrix)
par3d(ignoreExtent=T)
pch3d(t(P_mean_rot)*1.1, col="#0072B2", pch = 16, radius = 0.035)
pch3d(t(P_mean_subset_rot)*1.1, col="#8C510A",
      pch = 16, radius = 0.035)
pch3d(t(P_mean_cont_rot)*1.1,  col="#009E73", pch = 16, radius = 0.035)

pch3d(t(P_median_rot)*1.1,col="#D55E00", pch = 17, radius = 0.035)
pch3d(t(P_median_subset_rot)*1.1,col="#F0E442",pch = 17, radius = 0.035)
pch3d(t(P_median_cont_rot)*1.1,col="#CC79A7", pch = 17, radius = 0.035)
pch3d(P_rot[c(5,11,18,20),], pch=1, color = "red", cex = 0.5, alpha=0.5)
text3d(P_rot[c(5,11,18,20),]*1.15, texts=1:4, cex=0.8, col="red", lit=F)
rgl.snapshot("figures/papua3D_P.png")

# 4. 3D plots for bootstrap estimates of axes ####
rm(list = ls())
load("papua_se.RData")

## T axis ####
T_median_boot = t(M_median_cont_boot[,1,])
T_median_boot = t(apply(T_median_boot, 1, function(r){
    ifelse(acos(sum(r * T_median_boot[1,])) > pi/2, -1, 1) * r # match signs
}))


T_mean_boot = t(M_mean_cont_boot[,1,]) # match signs with median
T_mean_boot = t(apply(T_mean_boot, 1, function(r){
    ifelse(acos(sum(r * T_median_boot[1,])) > pi/2, -1, 1) * r # match signs with the median estimate
}))


viewMatrix = matrix(c(-0.9252766, 0.04639682, 0.3764445, 0,
                      -0.2138236, 0.75594103, -0.6187345, 0,
                      -0.3132772, -0.65299332, -0.6895338 , 0,
                      0, 0, 0, 1), 4, byrow = T)
rgl.open()
bg3d("white")
par3d(windowRect = c(0,0,200,200))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.7)
legend3d("topright", legend = c("mean_cont"), pch=16, col="#0072B2", bty="n", cex=1, pt.cex = 1.5)
rgl.viewpoint(zoom = 0.7, userMatrix = viewMatrix)
par3d(ignoreExtent=T)
pch3d(T_mean_boot, color = "#0072B2", pch = 16, radius = 0.035)
rgl.snapshot("figures/papua3D_T_mean_boot.png")

rgl.open()
bg3d("white")
par3d(windowRect = c(0,0,200,200))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.7)
legend3d("topright", legend = c("median_cont"), pch=17, col="#D55E00", bty="n", cex=1, pt.cex = 1.5)
rgl.viewpoint(zoom = 0.7, userMatrix = viewMatrix)
par3d(ignoreExtent=T)
pch3d(T_median_boot, color = "#D55E00", pch = 17, radius = 0.035)
rgl.snapshot("figures/papua3D_T_median_boot.png")


## B axis ####
B_median_boot = t(M_median_cont_boot[,2,])
B_median_boot = t(apply(B_median_boot, 1, function(r){
    ifelse(acos(pmin(sum(r * B_median_boot[1,]),1)) > pi/2, -1, 1) * r # match signs
}))

B_mean_boot = t(M_mean_cont_boot[,2,]) 
B_mean_boot = t(apply(B_mean_boot, 1, function(r){
    ifelse(acos(sum(r * B_median_boot[1,])) > pi/2, -1, 1) * r # match signs with the median estimate
}))

viewMatrix = matrix(c(-0.2217201, -0.5704567, -0.7908344, 0,
                      -0.5603282, 0.7382851, -0.3754560, 0,
                      0.7980428, 0.3598809, -0.4833356, 0,
                      0, 0, 0, 1), 4, byrow = T)
rgl.open()
bg3d("white")
par3d(windowRect = c(0,0,200,200))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.7)
legend3d("topright", legend = c("mean_cont"), pch=16, col="#0072B2", bty="n", cex=1, pt.cex = 1.5)
rgl.viewpoint(zoom = 0.7, userMatrix = viewMatrix)
par3d(ignoreExtent=T)
pch3d(B_mean_boot, color = "#0072B2", pch = 16, radius = 0.035)
rgl.snapshot("figures/papua3D_B_mean_boot.png")

rgl.open()
bg3d("white")
par3d(windowRect = c(0,0,200,200))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.7)
legend3d("topright", legend = c("median_cont"), pch=17, col="#D55E00", bty="n", cex=1, pt.cex = 1.5)
rgl.viewpoint(zoom = 0.7, userMatrix = viewMatrix)
par3d(ignoreExtent=T)
pch3d(B_median_boot, color = "#D55E00", pch = 17, radius = 0.035)
rgl.snapshot("figures/papua3D_B_median_boot.png")

## P axis ####
P_median_boot = t(M_median_cont_boot[,3,])
P_median_boot = t(apply(P_median_boot, 1, function(r){
    ifelse(acos(pmin(sum(r * P_median_boot[1,]),1)) > pi/2, -1, 1) * r # match signs
}))

P_mean_boot = t(M_mean_cont_boot[,3,]) 
P_mean_boot = t(apply(P_mean_boot, 1, function(r){
    ifelse(acos(sum(r * P_median_boot[1,])) > pi/2, -1, 1) * r # match signs with the median estimate
}))

viewMatrix = matrix(c(-0.4156879, -0.6096952, -0.6748889, 0,
                      0.7574866, 0.1786302, -0.6279373, 0,
                      0.5034057, -0.7722455, 0.3875816, 0,
                      0, 0, 0, 1), 4, byrow = T)

rgl.open()
bg3d("white")
par3d(windowRect = c(0,0,200,200))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.7)
legend3d("topright", legend = c("mean_cont"), pch=16, col="#0072B2", bty="n", cex=1, pt.cex = 1.5)
rgl.viewpoint(zoom = 0.7, userMatrix = viewMatrix)
par3d(ignoreExtent=T)
pch3d(P_mean_boot, color = "#0072B2", pch = 16, radius = 0.035)
rgl.snapshot("figures/papua3D_P_mean_boot.png")

rgl.open()
bg3d("white")
par3d(windowRect = c(0,0,200,200))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.7)
legend3d("topright", legend = c("median_cont"), pch=17, col="#D55E00", bty="n", cex=1, pt.cex = 1.5)
rgl.viewpoint(zoom = 0.7, userMatrix = viewMatrix)
par3d(ignoreExtent=T)
pch3d(P_median_boot, color = "#D55E00", pch = 17, radius = 0.035)
rgl.snapshot("figures/papua3D_P_median_boot.png")
