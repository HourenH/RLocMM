# simulation on Kendall shape space ####
rm(list = ls())

library(Directional)
library(shapes)
source("simu1_fn.R")

B = 500; n = 200

# KLH: choose number of outliers
n_outlier = 90 #20 (10%), 40(20%) 90(45%)
# KLH: choose configuration and concentration
# s0 = c(1-1i, 1+1i, 0.3-0.3i, -1-1i) #KLH: wonky right-angled triangle with 4 landmarks
# k = length(s0) 
# lambda = c(-150, rep(0,k-2))

# s0 = c(1-0i, 0.5+0.15i, 0+1.5i, -1+0i, 0-1.5i, 0.5-0.15i) #KLH: manta-ray shape with 6 landmarks
# k = length(s0) 
# lambda = c(-150, rep(0,k-2))

s0 = c(-1.2+1.1i, -0.75+1.25i, -0.35+1i, -.25+ 0.5i, -0.5+0.25i, -0.75 + 0i,
       -1-0.1i,
       -0.75-0.1i, -0.5-0.35i, -0.25-0.6i, -0.35-1.1i, -0.75-1.35i,-1.2-1.2i) #KLH: "three" shape with 13 landmarks
k = length(s0) 
lambda = c(-200, rep(0,k-2))

s0 = s0 - mean(s0)
s0 = s0/ sqrt(sum(Mod(s0)^2)) # centered pre-shape

H = shapes::defh(k-1) # Hermitian submatrix
z0 = H %*% s0 # pre-shape under Kendall coordinate, k-1 * 1 vector
z0 = z0 / sqrt(sum(Mod(z0)^2)) # avoid floating-point round off error

ex_median_est = matrix(0+0i, nrow = B, ncol = k-1); error_ex_median = rep(1, B)
in_mean_est = matrix(0+0i, nrow = B, ncol = k-1); error_in_mean = rep(1,B)
in_median_est = matrix(0+0i, nrow = B, ncol = k-1); error_in_median = rep(1, B)
MoM_est = matrix(0+0i, nrow = B, ncol = k-1); error_MoM = rep(1,B)
# est_time = matrix(0, nrow = B, ncol = 4)
# colnames(est_time) <- c("ex_median",  "in_mean", "in_median", "MoM")

set.seed(4)

# obtain perpendicular initial point
P_perp = (diag(k-1) - z0 %*% t(Conj(z0))) # projection matrix
z_init = rnorm(k-1) + 1i * rnorm(k-1)
z_init = P_perp %*% z_init
z_init = z_init / sqrt(sum(Mod(z_init)^2))
A_init = vec_hermitian(z_init %*% t(Conj(z_init))) # convert to a Hermitian matrix
z_init = c(Re(z_init), Im(z_init))

for (m in 1:B) {
    z = rcomBingham(n, z0, lambda)
    Theta = runif(n, 0, 2*pi)
    z = z * exp(-1i * Theta) # random planar rotation to substantiate that the estimator is invariant to planar rotations
    ## generate outliers ####
    # perpendicular outlier
    z_outlier = matrix(0+0i, nrow = n_outlier, ncol = k-1) 
    P_perp = (diag(k-1) - z0 %*% t(Conj(z0))) # projection matrix
    for (j in 1:n_outlier) {
        v <- rnorm(k-1) + 1i * rnorm(k-1)
        v_proj <- P_perp %*% v
        z_outlier[j,] <- v_proj / sqrt(sum(Mod(v_proj)^2))
    }

    # contamination
    z_cont = z
    z_id = sample(1:n, n_outlier)
    z_cont[z_id,] = z_outlier

    # extrinsic median estimate ####
    z_ex = ex_median_Kendall(z_cont, A_init)
    ex_median_est[m,] = z_ex$est * exp(-1i * Arg(sum(Conj(z0) * z_ex$est)))
    error_ex_median[m] = acos(abs(t(z0) %*% Conj(z_ex$est)))

    # intrinsic estimate ####
    ## intrinsic mean
    z_in_mean = in_mean_Kendall(z_cont, z_init)
    in_mean_est[m,] = z_in_mean$est * exp(-1i * Arg(sum(Conj(z0) * z_in_mean$est))) 
    error_in_mean[m] = acos(abs(t(z0) %*% Conj(z_in_mean$est)))
    ## intrinsic median
    z_in = in_median_Kendall(z_cont, z_init)
    in_median_est[m,] = z_in$est * exp(-1i * Arg(sum(Conj(z0) * z_in$est))) 
    error_in_median[m] = acos(abs(t(z0) %*% Conj(z_in$est)))
    ## intrinsic MoM estimate
    z_cont = z_cont[sample(n),]
    id_ = cut(sample(n), breaks = 7, labels=F) # split 7 subsets

    MoM_mean1 = in_mean_Kendall(z_cont[id_==1,], z_init)$est
    MoM_mean2 = in_mean_Kendall(z_cont[id_==2,], z_init)$est
    MoM_mean3 = in_mean_Kendall(z_cont[id_==3,], z_init)$est
    MoM_mean4 = in_mean_Kendall(z_cont[id_==4,], z_init)$est
    MoM_mean5 = in_mean_Kendall(z_cont[id_==5,], z_init)$est
    MoM_mean6 = in_mean_Kendall(z_cont[id_==6,], z_init)$est
    MoM_mean7 = in_mean_Kendall(z_cont[id_==7,], z_init)$est

    z_MoM_median = in_median_Kendall(rbind(MoM_mean1,MoM_mean2, MoM_mean3, MoM_mean4, MoM_mean5, MoM_mean6, MoM_mean7))$est
    MoM_est[m,] = z_MoM_median * exp(-1i * Arg(sum(Conj(z0) * z_MoM_median))) 
    error_MoM[m] = acos(abs(t(z0) %*% Conj(z_MoM_median)))
}

save.image(paste("simu1_","k",k,"_outliers",n_outlier,".RData", sep = ""))

# figures ####
# figure 1 ####
rm(list = ls())
source("simu1_fn.R")
s1 = c(1-1i, 1+1i, 0.3-0.3i, -1-1i)
s1 = s1 - mean(s1)
s1 = s1/ sqrt(sum(Mod(s1)^2))
s2 = c(1-0i, 0.5+0.15i, 0+1.5i, -1+0i, 0-1.5i, 0.5-0.15i)
s2 = s2 - mean(s2)
s2 = s2/ sqrt(sum(Mod(s2)^2))
s3 = c(-1.2+1.1i, -0.75+1.25i, -0.35+1i, -.25+ 0.5i, -0.5+0.25i, -0.75 + 0i,
       -1-0.1i,
       -0.75-0.1i, -0.5-0.35i, -0.25-0.6i, -0.35-1.1i, -0.75-1.35i,-1.2-1.2i)
s3 = s3 - mean(s3)
s3 = s3/ sqrt(sum(Mod(s3)^2))

H1 = shapes::defh(3) # Hermitian submatrix
H2 = shapes::defh(5)
H3 = shapes::defh(12)

z1 = H1 %*% s1; z1 = z1 / sqrt(sum(Mod(z1)^2))
z2 = H2 %*% s2; z2 = z2 / sqrt(sum(Mod(z2)^2))
z3 = H3 %*% s3; z3 = z3 / sqrt(sum(Mod(z3)^2))

set.seed(3)
z1_sample = rcomBingham(10, z1, c(-150,rep(0,2)))
z2_sample = rcomBingham(10, z2, c(-150,rep(0,4)))
z3_sample = rcomBingham(10, z3, c(-200,rep(0,11)))

s1_sample = z1_sample %*% H1
s2_sample = z2_sample %*% H2
s3_sample = z3_sample %*% H3

pdf("simu1_shapes.pdf", width = 5, height = 3) #KLH produced figure in this directory
par(mar=c(0,0,0,0))
plot(NA, xlim = c(-2, 2), ylim = c(-.6, 2.1), type = "n", axes = FALSE, asp=1, xlab = "", ylab = "")
points(Re(s1)-1.5, Im(s1)+1.5, pch=15, col="red")
lines(Re(c(s1,s1[1]))-1.5, Im(c(s1,s1[1]))+1.5, lwd=1.5)
text(Re(s1)-1.5, Im(s1)+1.5, labels=1:4, pos = 4, offset = 0.7, font = 2)

points(Re(s2), Im(s2)+1.5, pch=15, col="red")
lines(Re(c(s2,s2[1])), Im(c(s2,s2[1]))+1.5, lwd=1.5)
text(Re(s2)[c(1,3:5)], Im(s2)[c(1,3:5)]+1.5, labels=c(1,3:5), pos = 4, offset = 0.7, font = 2)
text(Re(s2)[2], Im(s2)[2]+1.5, labels = 2, pos = 3, offset = 0.7, font = 2)
text(Re(s2)[6], Im(s2)[6]+1.5, labels = 6, pos = 1, offset = 0.7, font = 2)

points(Re(s3)+1.5, Im(s3)+1.5, pch=15, col="red")
lines(Re(s3)+1.5, Im(s3)+1.5, lwd=1.5)
text(Re(s3)[c(1,13)]+1.5, Im(s3)[c(1,13)]+1.5, labels=c(1,13), pos = 2, offset = 0.7, font = 2)
text(Re(s3)[c(3,4,10,11)]+1.5, Im(s3)[c(3,4,10,11)]+1.5, labels=c(3,4,10,11), pos = 4, offset = 0.3, font = 2)
text(Re(s3)[12]+1.5, Im(s3)[12]+1.5, labels=12, pos = 1, offset = 0.5, font = 2)

for (j in 1:5) {
    sj = s1_sample[j,] * exp(-1i * Arg(sum(Conj(s1) * s1_sample[j,])))# rotate to base shape
    lines(Re(c(sj,sj[1]))-1.5, Im(c(sj,sj[1])))
}

for (j in 1:5) {
    sj = s2_sample[j,] * exp(-1i * Arg(sum(Conj(s2) * s2_sample[j,])))
    lines(Re(c(sj,sj[1])), Im(c(sj,sj[1])))
}

for (j in 1:5) {
    sj = s3_sample[j,] * exp(-1i * Arg(sum(Conj(s3) * s3_sample[j,])))
    lines(Re(sj)+1.5, Im(sj))
}

dev.off()

## figure 2 ####
rm(list = ls())
pdf("simu1_estimates.pdf", width = 5, height = 3)
par(mar=c(0,0,0,0))
plot(NA, xlim = c(-2.5, 2), ylim = c(-2, 1.5), type = "n", axes = FALSE, xlab = "", ylab = "")
load("simu1_k4_outliers90.RData")
s_ex = t(H) %*% (z_ex$est * exp(-1i * Arg(sum(Conj(z0) * z_ex$est))))
lines(Re(c(s_ex,s_ex[1]))-2, Im(c(s_ex,s_ex[1]))+1, col = "#E24A33", lwd = 2)
s_in_mean = t(H) %*% (z_in_mean$est * exp(-1i * Arg(sum(Conj(z0) * z_in_mean$est))))
lines(Re(c(s_in_mean, s_in_mean[1]))-.8, Im(c(s_in_mean, s_in_mean[1]))+1, col = "#988ED5", lwd = 2)
s_in = t(H) %*%  (z_in$est * exp(-1i * Arg(sum(Conj(z0) * z_in$est))))
lines(Re(c(s_in, s_in[1]))+.4, Im(c(s_in, s_in[1]))+1, col = "#348ABD", lwd = 2)
s_mom = t(H) %*% (z_MoM_median * exp(-1i * Arg(sum(Conj(z0) * z_MoM_median))))
lines(Re(c(s_mom, s_mom[1]))+1.6, Im(c(s_mom, s_mom[1]))+1, col = "#70AD47", lwd = 2)

load("simu1_k6_outliers90.RData")
s_ex = t(H) %*% (z_ex$est * exp(-1i * Arg(sum(Conj(z0) * z_ex$est))))
lines(Re(c(s_ex,s_ex[1]))-2, Im(c(s_ex,s_ex[1])), col = "#E24A33", lwd = 2)
s_in_mean = t(H) %*% (z_in_mean$est * exp(-1i * Arg(sum(Conj(z0) * z_in_mean$est))))
lines(Re(c(s_in_mean, s_in_mean[1]))-.8, Im(c(s_in_mean, s_in_mean[1])), col = "#988ED5", lwd = 2)
s_in = t(H) %*% (z_in$est * exp(-1i * Arg(sum(Conj(z0) * z_in$est))))
lines(Re(c(s_in, s_in[1]))+.4, Im(c(s_in, s_in[1])), col = "#348ABD", lwd = 2)
s_mom = t(H) %*% (z_MoM_median * exp(-1i * Arg(sum(Conj(z0) * z_MoM_median))))
lines(Re(c(s_mom, s_mom[1]))+1.6, Im(c(s_mom, s_mom[1])), col = "#70AD47", lwd = 2)

load("simu1_k13_outliers90.RData")
s_ex = t(H) %*% (z_ex$est * exp(-1i * Arg(sum(Conj(z0) * z_ex$est))))
lines(Re(s_ex)-2, Im(s_ex)-1.2, col = "#E24A33", lwd = 2)
s_in_mean = t(H) %*% (z_in_mean$est * exp(-1i * Arg(sum(Conj(z0) * z_in_mean$est))))
lines(Re(s_in_mean)-.8, Im(s_in_mean)-1.2, col = "#988ED5", lwd = 2)
s_in = t(H) %*% (z_in$est * exp(-1i * Arg(sum(Conj(z0) * z_in$est))))
lines(Re(s_in)+.4, Im(s_in)-1.2, col = "#348ABD", lwd = 2)
s_mom = t(H) %*% (z_MoM_median * exp(-1i * Arg(sum(Conj(z0) * z_MoM_median))))
lines(Re(s_mom)+1.6, Im(s_mom)-1.2, col = "#70AD47", lwd = 2)

legend("bottomleft",
       legend = c("EMedian", "IMean", "IMedian", "MoM"),
       fill = c("#E24A33","#988ED5","#348ABD","#70AD47"), ncol = 4, cex=0.85, text.width = 0.75, bty="n")

dev.off()

## figure 3 ####
rm(list = ls())
load("simu1_k4_outliers20.RData")
pdf("simu1_boxplot.pdf", width = 5, height = 3.5)
par(mar=c(1.5, 2.5, 0.5,0.5), mgp=c(1.5,0.3,0))
boxplot(log(error_ex_median), log(error_in_mean), log(error_in_median), log(error_MoM),
        xlab = "", ylab = "Log of estimation errors",
        names = c("EMedian", "IMean", "IMedian", "MoM"),
        cex.lab=1.2, cex.names=1.2, boxwex = 0.4,
        col = c("#E8A09A", "#C2B8E3", "#A6CEE3", "#A8D08D"))

legend("bottomright",
       legend = c("EMedian", "IMean",
                  "IMedian", "MoM"),
       fill = c("#E8A09A", "#C2B8E3", "#A6CEE3", "#A8D08D"), ncol = 2, cex=0.75, text.width = 0.85, bty="n")

dev.off()

# table ####
rm(list = ls())

est_error = NULL
est_error_sd = NULL
for (k in c(4,6,13)) {
    for (outlier in c(20,40,90)) {
        load(paste("simu1_k", k, "_outliers", outlier, ".RData", sep = ""))
        est_error = cbind(est_error,
                          round(c(median(error_ex_median), median(error_in_mean), median(error_in_median), median(error_MoM)),4))
        est_error_sd = cbind(est_error_sd,
                             round(c(sd(error_ex_median), sd(error_in_mean), sd(error_in_median), sd(error_MoM)),4))
        colnames(est_error)[ncol(est_error)] = paste(k,outlier,sep="_")
    }
}
colnames(est_error_sd) = colnames(est_error)
est_error
est_error_sd
