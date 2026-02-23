# obtain axial data ####
rm(list = ls())
# input data
papua3=read.table(file="papua3.csv",header=T,sep=",")
n = nrow(papua3)

library("ggplot2")
library("sf")
library("rnaturalearth")
library("rnaturalearthdata")
library("rgl")

world <- ne_countries(scale = "medium", returnclass = "sf")
locs <- sf::st_as_sf(papua3, coords = c("Longitude", "Latitude"))
sf::st_crs(locs) <- 4326 #I guess that coords are the same as GPS coords
ptmatrix <- function(xmin, xmax, ymin, ymax){
    matrix(c(xmin, ymax,
             xmax, ymax,
             xmax, ymin,
             xmin, ymin,
             xmin, ymax), byrow = TRUE, ncol = 2)
}
regions <- st_sfc(st_polygon(list(ptmatrix(141, 144,-4,-2))),
                  st_polygon(list(ptmatrix(144, 147.3,-4,-2))),
                  st_polygon(list(ptmatrix(147.3, 150.3,-4,-2.5))),
                  st_polygon(list(ptmatrix(150.3, 152.5,-4.1,-3))),
                  st_polygon(list(ptmatrix(146.1, 151.5,-7.1,-5.7))),
                  st_polygon(list(ptmatrix(151.5, 153.5,-6.8,-4.7))),
                  st_polygon(list(ptmatrix(153.5, 156.7,-8.5,-5))),
                  st_polygon(list(ptmatrix(156.7, 159,-10,-8))),
                  crs = 4326)
regions <- st_sf(region = 1:8, geom = regions)
locs <- sf::st_join(locs, regions, join = st_within) # add region id
region_labels <- sf::st_as_sf(data.frame(
    region = 1:8,
    Longitude = c(143.7, 147, 150, 152.2, 146.3, 153.3, 156.5, 158.8),
    Latitude = c(-2.25, -2.25, -2.75, -3.25, -6.8, -6.6, -5.25, -8.25)),
    coords = c("Longitude", "Latitude"), crs = 4326)

set.seed(1)
axial = array(0, dim = c(3, 3, n))
V = matrix(0, n, 3)
for (j in 1:n)
{
    M=matrix(0,3,3)
    M[1,1] = papua3[j,"Mrr"]
    M[1,2] = papua3[j,"Mrt"]
    M[1,3] = papua3[j,"Mrf"]
    M[2,1] = papua3[j,"Mrt"]
    M[2,2] = papua3[j,"Mtt"]
    M[2,3] = papua3[j,"Mtf"]
    M[3,1] = papua3[j,"Mrf"]
    M[3,2] = papua3[j,"Mtf"]
    M[3,3] = papua3[j,"Mff"]

    #fix the rounding error for the zeros, trace(M)=0
    M[3,3] = -(M[2,2]+M[1,1])
    mag = sqrt(sum(diag(t(M)%*%M)))
    G = M/mag

    V[j,] = eigen(G)$values
    U = eigen(G)$vectors
    U1 = U[,1]
    U2 = U[,2]
    U3 = U[,3]

    sign_switch1=runif(1,0,1)
    axial[,1,j] = ifelse(sign_switch1 > 0.5,  -1, 1) * U1
    sign_switch2=runif(1,0,1)
    axial[,2,j] = ifelse(sign_switch2 > 0.5, -1, 1) * U2
    sign_switch3=runif(1,0,1)
    axial[,3,j] = ifelse(sign_switch3 > 0.5, -1, 1) * U3
}
# divide into 8 regions
axial1 = axial[,,which(locs$region == 1)]
V1 = V[which(locs$region == 1),]
axial2 = axial[,,which(locs$region == 2)]
V2 = V[which(locs$region == 2),]
axial3 = axial[,,which(locs$region == 3)]
V3 = V[which(locs$region == 3),]
axial4 = axial[,,which(locs$region == 4)]
V4 = V[which(locs$region == 4),]
axial5 = axial[,,which(locs$region == 5)]
V5 = V[which(locs$region == 5),]
axial6 = axial[,,which(locs$region == 6)]
V6 = V[which(locs$region == 6),]
axial7 = axial[,,which(locs$region == 7)]
V7 = V[which(locs$region == 7),]
axial8 = axial[,,which(locs$region == 8)]
V8 = V[which(locs$region == 8),]

# save(axial, axial1, axial2, axial3, axial4, axial5, axial6, axial7, axial8, file = "axial.RData")

region2_outliers <- locs[which(locs$region == 2)[c(5,11,18,20)],]

fig <- ggplot(locs) +
    geom_sf(data = world) +
    geom_sf(aes(col = Depth)) +
    scale_color_viridis_c() +
    geom_sf(data = region2_outliers, color = "red", shape = 15, size=1.8)+
    ggtitle("") +
    geom_sf(data = regions, fill = NA, col = "red") +
    coord_sf(xlim = c(141.0, 158.4), ylim = c(-10.0,-2)) +
    geom_sf_text(data = region_labels, aes(label = region), size = 5, col = "red", fontface = "bold") +
    theme_minimal() +
    theme(plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm")) +
    labs(x = NULL, y = NULL) # sf::st_bbox(locs)
ggsave("figures/papua.pdf", plot = fig, width = 8, height = 3.7)

# generate 3D plots for T, P axes ####``
## region 2
rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.8)
U1 = axial2[,1,]# T axis
U1 = t(apply(U1, 2, function(u){ifelse(u[1]>0,1,-1) * u})) # change the first component to be positive
U2 = axial2[,2,]# B axis
U2 = t(apply(U2, 2, function(u){ifelse(u[1]>0,1,-1) * u})) 
U3 = axial2[,3,]# P axis
U3 = t(apply(U3, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
points3d(U1, col="#0072B2", size=5) 
points3d(U2, col="#009E73", size=5) 
points3d(U3, col="#D55E00", size=5) 
pch3d(U1[c(5,11,18,20),], pch=1, color = "red", cex = 1)
pch3d(U2[c(5,11,18,20),], pch=1, color = "red", cex = 1)
pch3d(U3[c(5,11,18,20),], pch=1, color = "red", cex = 1)
text3d(U1[c(5,11,18,20),]*1.18, texts=1:4, col = "#0072B2", cex = 0.8)
text3d(U2[c(5,11,18,20),]*1.18, texts=1:4, col = "#009E73", cex = 0.8)
text3d(U3[c(5,11,18,20),]*1.18, texts=1:4, col = "#D55E00", cex = 0.8)
legend3d("topright", legend=c("T axis", "B axis", "P axis"),
         pch = 16, col = c("#0072B2", "#009E73", "#D55E00"), cex = 1.2)
view3d(theta = 100, phi = -10, zoom = 0.5)
rgl.snapshot("figures/axes_region2.png")

pdf("figures/lambda1_region2.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V2[,1], xlab = expression(lambda[1]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda2_region2.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V2[,2], xlab = expression(lambda[2]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

#  plot for other regions (unused)
## region 1
rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.8)
U1 = axial1[,1,]# T axis
U1 = t(apply(U1, 2, function(u){ifelse(u[1]>0,1,-1) * u})) # change the first component to be positive
U2 = axial1[,2,]# B axis
U2 = t(apply(U2, 2, function(u){ifelse(u[1]>0,1,-1) * u})) 
U3 = axial1[,3,]# P axis
U3 = t(apply(U3, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
points3d(U1, col="#0072B2", size=5) 
points3d(U2, col="#009E73", size=5) 
points3d(U3, col="#D55E00", size=5) 
legend3d("topright", legend=c("T axis", "B axis", "P axis"),
         pch = 16, col = c("#0072B2", "#009E73", "#D55E00"), cex = 1.2)
rgl.viewpoint(theta = 90, phi = 0, zoom = 0.8)
rgl.snapshot("figures/axes_region1.png")

pdf("figures/lambda1_region1.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V1[,1], xlab = expression(lambda[1]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda2_region1.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V1[,2], xlab = expression(lambda[2]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

## region 3
rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.8)
U1 = axial3[,1,]# T axis
U1 = t(apply(U1, 2, function(u){ifelse(u[1]>0,1,-1) * u})) # change the first component to be positive
U2 = axial3[,2,]# B axis
U2 = t(apply(U2, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
U3 = axial3[,3,]# P axis
U3 = t(apply(U3, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
points3d(U1, col="#0072B2", size=5) 
points3d(U2, col="#009E73", size=5) 
points3d(U3, col="#D55E00", size=5) 
legend3d("topright", legend=c("T axis", "B axis", "P axis"),
         pch = 16, col = c("#0072B2", "#009E73", "#D55E00"), cex = 1.2)
rgl.viewpoint(theta = 100, phi = -30, zoom = 0.8)
rgl.snapshot("figures/axes_region3.png")

pdf("figures/lambda1_region3.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V3[,1], xlab = expression(lambda[1]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda2_region3.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V3[,2], xlab = expression(lambda[2]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

## region 4
rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.8)
U1 = axial4[,1,]# T axis
U1 = t(apply(U1, 2, function(u){ifelse(u[1]>0,1,-1) * u})) # change the first component to be positive
U2 = axial4[,2,]# B axis
U2 = t(apply(U2, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
U3 = axial4[,3,]# P axis
U3 = t(apply(U3, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
points3d(U1, col="#0072B2", size=5) 
points3d(U2, col="#009E73", size=5) 
points3d(U3, col="#D55E00", size=5) 
legend3d("topright", legend=c("T axis", "B axis", "P axis"),
         pch = 16, col = c("#0072B2", "#009E73", "#D55E00"), cex = 1.2)
rgl.viewpoint(theta = 100, phi = -30, zoom = 0.8)
rgl.snapshot("figures/axes_region4.png")

pdf("figures/lambda1_region4.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V4[,1], xlab = expression(lambda[1]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda2_region4.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V4[,2], xlab = expression(lambda[2]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

## region 5
rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.8)
U1 = axial5[,1,]# T axis
U1 = t(apply(U1, 2, function(u){ifelse(u[1]>0,1,-1) * u})) # change the first component to be positive
U2 = axial5[,2,]# B axis
U2 = t(apply(U2, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
U3 = axial5[,3,]# P axis
U3 = t(apply(U3, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
points3d(U1, col="#0072B2", size=5) 
points3d(U2, col="#009E73", size=5) 
points3d(U3, col="#D55E00", size=5) 
legend3d("topright", legend=c("T axis", "B axis", "P axis"),
         pch = 16, col = c("#0072B2", "#009E73", "#D55E00"), cex = 1.2)
rgl.viewpoint(theta = 100, phi = -30, zoom = 0.8)
rgl.snapshot("figures/axes_region5.png")

pdf("figures/lambda1_region5.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V5[,1], xlab = expression(lambda[1]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda2_region5.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V5[,2], xlab = expression(lambda[2]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

## region 6
rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.8)
U1 = axial6[,1,]# T axis
U1 = t(apply(U1, 2, function(u){ifelse(u[1]>0,1,-1) * u})) # change the first component to be positive
U2 = axial6[,2,]# B axis
U2 = t(apply(U2, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
U3 = axial6[,3,]# P axis
U3 = t(apply(U3, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
points3d(U1, col="#0072B2", size=5) 
points3d(U2, col="#009E73", size=5) 
points3d(U3, col="#D55E00", size=5) 
legend3d("topright", legend=c("T axis", "B axis", "P axis"),
         pch = 16, col = c("#0072B2", "#009E73", "#D55E00"), cex = 1.2)
rgl.viewpoint(theta = 100, phi = -30, zoom = 0.8)
rgl.snapshot("figures/axes_region6.png")

pdf("figures/lambda1_region6.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V6[,1], xlab = expression(lambda[1]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda2_region6.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V6[,2], xlab = expression(lambda[2]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

## region 7
rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.8)
U1 = axial7[,1,]# T axis
U1 = t(apply(U1, 2, function(u){ifelse(u[1]>0,1,-1) * u})) # change the first component to be positive
U2 = axial7[,2,]# B axis
U2 = t(apply(U2, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
U3 = axial7[,3,]# P axis
U3 = t(apply(U3, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
points3d(U1, col="#0072B2", size=5) 
points3d(U2, col="#009E73", size=5) 
points3d(U3, col="#D55E00", size=5) 
legend3d("topright", legend=c("T axis", "B axis", "P axis"),
         pch = 16, col = c("#0072B2", "#009E73", "#D55E00"), cex = 1.2)
rgl.viewpoint(theta = 100, phi = -30, zoom = 0.8)
rgl.snapshot("figures/axes_region7.png")

pdf("figures/lambda1_region7.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V7[,1], xlab = expression(lambda[1]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda2_region7.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V7[,2], xlab = expression(lambda[2]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

## region 8
rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.8)
U1 = axial8[,1,]# T axis
U1 = t(apply(U1, 2, function(u){ifelse(u[1]>0,1,-1) * u})) # change the first component to be positive
U2 = axial8[,2,]# B axis
U2 = t(apply(U2, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
U3 = axial8[,3,]# P axis
U3 = t(apply(U3, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
points3d(U1, col="#0072B2", size=5) 
points3d(U2, col="#009E73", size=5) 
points3d(U3, col="#D55E00", size=5) 
legend3d("topright", legend=c("T axis", "B axis", "P axis"),
         pch = 16, col = c("#0072B2", "#009E73", "#D55E00"), cex = 1.2)
rgl.viewpoint(theta = 90, phi = -30, zoom = 0.8)
rgl.snapshot("figures/axes_region8.png")

pdf("figures/lambda1_region8.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V8[,1], xlab = expression(lambda[1]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda2_region8.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V8[,2], xlab = expression(lambda[2]), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

## region 7, depth > or < 20km ####
### T axis
U1.deep = axial[,1,which(locs$region==7 & locs$Depth > 20)] # T axis
U1.deep = t(apply(U1.deep, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
U1.shallow = axial[,1,which(locs$region==7 & locs$Depth < 20)]
U1.shallow = t(apply(U1.shallow, 2, function(u){ifelse(u[1]>0,1,-1) * u}))

rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.8)
points3d(U1.deep, col="#0072B2", size=5) 
points3d(U1.shallow, col="#D55E00", size=5) 
legend3d("topright", legend=c("depth>20", "depth<20"),
         pch = 16, col = c("#0072B2", "#D55E00"), cex = 1.2)
rgl.viewpoint(theta = 100, phi = 0, zoom = 0.8)
rgl.snapshot("figures/axes_region7_depth_T.png")

pdf("figures/lambda1_region7_shallow.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V[which(locs$region==7 & locs$Depth < 20),1], 
     xlab = expression(paste(lambda[1], ", depth<20")), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda1_region7_deep.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V[which(locs$region==7 & locs$Depth > 20),1], 
     xlab = expression(paste(lambda[1], ", depth>20")), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

### P axis
U3.deep = axial[,3,which(locs$region==7 & locs$Depth > 20)] # P axis
U3.deep = t(apply(U3.deep, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
U3.shallow = axial[,3,which(locs$region==7 & locs$Depth < 20)]
U3.shallow = t(apply(U3.shallow, 2, function(u){ifelse(u[1]>0,1,-1) * u}))

rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.8)
points3d(U3.deep, col="#0072B2", size=5) 
points3d(U3.shallow, col="#D55E00", size=5) 
legend3d("topright", legend=c("depth>20", "depth<20"),
         pch = 16, col = c("#0072B2", "#D55E00"), cex = 1.2)
rgl.viewpoint(theta =45, phi = -45, zoom = 0.8)
rgl.snapshot("figures/axes_region7_depth_P.png")


pdf("figures/lambda3_region7_shallow.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V[which(locs$region==7 & locs$Depth < 20),3], 
     xlab = expression(paste(lambda[3], ", depth<20")), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda3_region7_deep.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V[which(locs$region==7 & locs$Depth > 20),3], 
     xlab = expression(paste(lambda[3], ", depth>20")), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

### B axis
U2.deep = axial[,2,which(locs$region==7 & locs$Depth > 20)] # B axis
U2.deep = t(apply(U2.deep, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
U2.shallow = axial[,2,which(locs$region==7 & locs$Depth < 20)]
U2.shallow = t(apply(U2.shallow, 2, function(u){ifelse(u[1]>0,1,-1) * u}))

rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.3)
points3d(U2.deep, col="#0072B2", size=5) 
points3d(U2.shallow, col="#D55E00", size=5) 
legend3d("topright", legend=c("depth>20", "depth<20"),
         pch = 16, col = c("#0072B2", "#D55E00"), cex = 1.2)
rgl.viewpoint(theta = 50, phi = 35, zoom = 0.8)
rgl.snapshot("figures/axes_region7_depth_B.png")

pdf("figures/lambda2_region7_shallow.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V[which(locs$region==7 & locs$Depth < 20),2], 
     xlab = expression(paste(lambda[2], ", depth<20")), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda2_region7_deep.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V[which(locs$region==7 & locs$Depth > 20),2], 
     xlab = expression(paste(lambda[2], ", depth>20")), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

## region 6, depth > or < 20km ####
### T axis
U1.deep = axial[,1,which(locs$region==6 & locs$Depth > 20)] # T axis
U1.deep = t(apply(U1.deep, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
U1.shallow = axial[,1,which(locs$region==6 & locs$Depth < 20)]
U1.shallow = t(apply(U1.shallow, 2, function(u){ifelse(u[1]>0,1,-1) * u}))

rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.8)
points3d(U1.deep, col="#0072B2", size=5) 
points3d(U1.shallow, col="#D55E00", size=5) 
legend3d("topright", legend=c("depth>20", "depth<20"),
         pch = 16, col = c("#0072B2", "#D55E00"), cex = 1.2)
rgl.viewpoint(theta = 100, phi = 0, zoom = 0.8)
rgl.snapshot("figures/axes_region6_depth_T.png")

pdf("figures/lambda1_region6_shallow.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V[which(locs$region==6 & locs$Depth < 20),1], 
     xlab = expression(paste(lambda[1], ", depth<20")), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda1_region6_deep.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V[which(locs$region==6 & locs$Depth > 20),1], 
     xlab = expression(paste(lambda[1], ", depth>20")), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

### P axis
U3.deep = axial[,3,which(locs$region==6 & locs$Depth > 20)] # P axis
U3.deep = t(apply(U3.deep, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
U3.shallow = axial[,3,which(locs$region==6 & locs$Depth < 20)]
U3.shallow = t(apply(U3.shallow, 2, function(u){ifelse(u[1]>0,1,-1) * u}))

rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.8)
points3d(U3.deep, col="#0072B2", size=5) 
points3d(U3.shallow, col="#D55E00", size=5) 
legend3d("topright", legend=c("depth>20", "depth<20"),
         pch = 16, col = c("#0072B2", "#D55E00"), cex = 1.2)
rgl.viewpoint(theta =45, phi = -45, zoom = 0.8)
rgl.snapshot("figures/axes_region6_depth_P.png")


pdf("figures/lambda3_region6_shallow.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V[which(locs$region==6 & locs$Depth < 20),3], 
     xlab = expression(paste(lambda[3], ", depth<20")), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda3_region6_deep.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V[which(locs$region==6 & locs$Depth > 20),3], 
     xlab = expression(paste(lambda[3], ", depth>20")), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

### B axis
U2.deep = axial[,2,which(locs$region==6 & locs$Depth > 20)] # B axis
U2.deep = t(apply(U2.deep, 2, function(u){ifelse(u[1]>0,1,-1) * u}))
U2.shallow = axial[,2,which(locs$region==6 & locs$Depth < 20)]
U2.shallow = t(apply(U2.shallow, 2, function(u){ifelse(u[1]>0,1,-1) * u}))

rgl.clear()
bg3d("white")
par3d(windowRect = c(0,0,300,300))
spheres3d(0,0,0,radius=1.00,lit=FALSE,color="grey90",alpha=.3)
points3d(U2.deep, col="#0072B2", size=5) 
points3d(U2.shallow, col="#D55E00", size=5) 
legend3d("topright", legend=c("depth>20", "depth<20"),
         pch = 16, col = c("#0072B2", "#D55E00"), cex = 1.2)
rgl.viewpoint(theta = 50, phi = 35, zoom = 0.8)
rgl.snapshot("figures/axes_region6_depth_B.png")

pdf("figures/lambda2_region6_shallow.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V[which(locs$region==6 & locs$Depth < 20),2], 
     xlab = expression(paste(lambda[2], ", depth<20")), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()

pdf("figures/lambda2_region6_deep.pdf", width = 5, height = 5)
par(mar=c(3.5,3.5,0.5,0.5), mgp=c(2,0.5,0))
hist(V[which(locs$region==6 & locs$Depth > 20),2], 
     xlab = expression(paste(lambda[2], ", depth>20")), main = "", cex.lab=1.5, cex.axis=1.5)
dev.off()




