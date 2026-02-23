library(R.matlab)
rm(list = ls())
# import the hand shape data after removing translation, scale and rotation. 
# Both transformed data and raw data can be accessed in https://github.com/DrewLazar/RobustManifold. 
# Also see Flectcher et al. 2008 CVPR, and Lin et al. 2024. Statistica Sinica.
source("simu1_fn.R")
DH = readMat("HandsCS.mat")$DH

# figure for hand shape ####
pdf("hand.pdf", width = 5, height = 2.5)
par(mar=c(0,0,0,0))
plot(NA, xlim = c(0.25, 2.6), ylim = c(0.25, 1.35), type = "n", axes = FALSE, xlab = "", ylab = "")
for (r_ in 1:3) {
    for (c_ in 1:6) {
        lines(Re(DH[,r_*c_])+.4*c_, -Im(DH[,r_*c_])+.4*r_, col = "#348ABD", lwd=2.5)
    }
}

dev.off()


# figure for outliers ####
# add outlier
set.seed(3)
Outlier = handoutlier(12) # also consider 6 and 12 outliers

pdf("hand_outliers.pdf", width = 5, height = 2.5)
par(mar=c(0,0,0,0))
plot(NA, xlim = c(0.25, 2.6), ylim = c(0.25, 1.35), type = "n", axes = FALSE, xlab = "", ylab = "")
for (r_ in 1:2) {
    for (c_ in 1:6) {
        lines(Re(c(Outlier[,r_*c_],Outlier[1,r_*c_]))+.4*c_, 
              -Im(c(Outlier[,r_*c_], Outlier[1,r_*c_]))+.55*r_, 
              col = "#348ABD", lwd=2.5)
    }
}
dev.off()

# estimate ####
## transform to Kendall's shape space
H = shapes::defh(72-1) # Hermitian submatrix
z0 = t(H %*% DH)

z_init = colMeans(z0)# normalized sample mean
z_init = z_init / sqrt(sum(Mod(z_init)^2))
A_init = z_init %*% t(Conj(z_init))
# vectorize initial points
A_init = vec_hermitian(A_init)
z_init = c(Re(z_init), Im(z_init))
    
# estimate without outliers
z0_int_mean = in_mean_Kendall(z0, z_init)$est
z0_int_median = in_median_Kendall(z0, z_init)$est
z0_ex_median = ex_median_Kendall(z0, A_init)$est

set.seed(3)
id_ = cut(sample(18), breaks = 7, labels=F) # split 7 subsets

MoM_mean1 = in_mean_Kendall(z0[id_==1,], z_init)$est
MoM_mean2 = in_mean_Kendall(z0[id_==2,], z_init)$est
MoM_mean3 = in_mean_Kendall(z0[id_==3,], z_init)$est
MoM_mean4 = in_mean_Kendall(z0[id_==4,], z_init)$est
MoM_mean5 = in_mean_Kendall(z0[id_==5,], z_init)$est
MoM_mean6 = in_mean_Kendall(z0[id_==6,], z_init)$est
MoM_mean7 = in_mean_Kendall(z0[id_==7,], z_init)$est

z0_MoM = in_median_Kendall(rbind(MoM_mean1,MoM_mean2, MoM_mean3, MoM_mean4, MoM_mean5, MoM_mean6, MoM_mean7))$est

# estimate with outliers
set.seed(12)
z_int_mean = matrix(0+0*1i, nrow = 71, ncol = 3)
z_int_median = matrix(0+0*1i, nrow = 71, ncol = 3)
z_ex_median = matrix(0+0*1i, nrow = 71, ncol = 3)
z_MoM = matrix(0+0*1i, nrow = 71, ncol = 3)
n_outlier = c(3,6,12)

for (J in 1:3) {
    Outlier = handoutlier(n_outlier[J]) # consider 3,6 and 12 outliers
    DO = cbind(DH, Outlier) # include outliers
    N = dim(DO)[2]
    # convert to Kendall shape coordinate
    z = t(H %*% DO)
    
    z_int_mean[,J] = in_mean_Kendall(z, z_init)$est
    z_int_median[,J] = in_median_Kendall(z, z_init)$est
    z_ex_median[,J] = ex_median_Kendall(z, A_init)$est
    
    id_ = cut(sample(N), breaks = 7, labels=F) # split 7 subsets
    MoM_mean1 = in_mean_Kendall(z[id_==1,], z_init)$est
    MoM_mean2 = in_mean_Kendall(z[id_==2,], z_init)$est
    MoM_mean3 = in_mean_Kendall(z[id_==3,], z_init)$est
    MoM_mean4 = in_mean_Kendall(z[id_==4,], z_init)$est
    MoM_mean5 = in_mean_Kendall(z[id_==5,], z_init)$est
    MoM_mean6 = in_mean_Kendall(z[id_==6,], z_init)$est
    MoM_mean7 = in_mean_Kendall(z[id_==7,], z_init)$est
    z_MoM[,J] = in_median_Kendall(rbind(MoM_mean1,MoM_mean2, MoM_mean3, MoM_mean4, MoM_mean5, MoM_mean6, MoM_mean7))$est
}

save.image("handshape.RData")

# table for estimation errors ####
# load("handshape.RData")
results = matrix(999, nrow = 4, ncol = 3)
for (J in 1:3) {
    results[1,J] = acos(abs(t(Conj(z0_ex_median)) %*% z_ex_median[,J])) # extrinsic median
    results[2,J] = acos(abs(t(Conj(z0_int_mean)) %*% z_int_mean[,J])) # intrinsic mean
    results[3,J] = acos(abs(t(Conj(z0_int_median)) %*% z_int_median[,J])) # intrinsic median 
    results[4,J] = acos(abs(t(Conj(z0_MoM)) %*% z_MoM[,J])) # intrinsic MoM
}

colnames(results) <- c("3", "6", "12")
rownames(results) <- c("EMedian", "IMean", "IMedian", "MoM")
round(results,4)

# figure for estimate ####
## convert to shape configurations, set s0_int_median as the base shape
s0_int_median = t(H) %*% z0_int_median
bs = s0_int_median
s0_ex_median = t(H) %*% z0_ex_median
s0_ex_median = s0_ex_median * exp(-1i * Arg(sum(Conj(bs) * s0_ex_median))) # rotate to the base shape
s0_int_mean = t(H) %*% z0_int_mean
s0_int_mean = s0_int_mean * exp(-1i * Arg(sum(Conj(bs) * s0_int_mean))) 
s0_MoM = t(H) %*% z0_MoM
s0_MoM = s0_MoM * exp(-1i * Arg(sum(Conj(bs) * s0_MoM)))


pdf("hand_est.pdf", width = 6, height = 4)
par(mar=c(0,0,0,0))
plot(NA, xlim = c(-0.25, 1.8), ylim = c(-0.25, 1.3), type = "n", axes = FALSE, xlab = "", ylab = "")
lines(Re(s0_ex_median), -Im(s0_ex_median)+1.2, col = "#348ABD", lwd = 2.5) 
lines(Re(s0_int_mean), -Im(s0_int_mean)+0.8, col = "#A60628", lwd = 2.5) 
lines(Re(s0_int_median), -Im(s0_int_median)+0.4, col = "#7A68A6", lwd = 2.5)
lines(Re(s0_MoM), -Im(s0_MoM), col = "#467821", lwd = 2.5)

for (c_ in 1:3) {
    s_ex_median = t(H) %*%  z_ex_median[,c_]
    s_ex_median = s_ex_median * exp(-1i * Arg(sum(Conj(bs) * s_ex_median)))
    s_int_mean = t(H) %*% z_int_mean[,c_]
    s_int_mean = s_int_mean * exp(-1i * Arg(sum(Conj(bs) * s_int_mean)))
    s_int_median = t(H) %*% z_int_median[,c_]
    s_int_median = s_int_median * exp(-1i * Arg(sum(Conj(bs) * s_int_median)))
    s_MoM = t(H) %*% z_MoM[,c_]
    s_MoM = s_MoM * exp(-1i * Arg(sum(Conj(bs) * s_MoM)))
    
    lines(Re(s_ex_median)+.4*c_, -Im(s_ex_median)+1.2, col = "#348ABD", lwd=2.5)
    lines(Re(s_int_mean)+.4*c_, -Im(s_int_mean)+0.8, col = "#A60628", lwd=2.5)
    lines(Re(s_int_median)+.4*c_, -Im(s_int_median)+0.4, col = "#7A68A6", lwd = 2.5)
    lines(Re(s_MoM)+.4*c_, -Im(s_MoM), col = "#467821", lwd = 2.5)
}
text(0,-.25,"0 Outliers", font=2, cex=1.2)
text(0.4,-.25,"3 Outliers", font=2, cex=1.2)
text(0.8,-.25,"6 Outliers", font=2, cex=1.2)
text(1.2,-.25,"12 Outliers", font=2, cex=1.2)
legend("bottomright", legend = c("EMedian", "IMean", "IMedian", "MoM"), lwd = rep(2.5,4), 
       col = c("#348ABD","#A60628","#7A68A6","#467821"), bty = "n")
dev.off()
