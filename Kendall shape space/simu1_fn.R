rcomBingham <- function(n, z0, lam){
# generate random samples from the complex Bingham distribution; 
# a sample from the real Bingham distribution will first be drawn, which is further converted into a complex unit vector. 
# see also Dryden and Mardia (2016) Section 10.2.3 for the equivalence between the complex and real Bingham distribution.
# input:
#       n, number of sample to be generated
#       z0, k*1 complex unit vector representing the base shape under Kendall coordinate
#       lam, k*1 real vector representing concentration parameter
# output:
#       z, n*k complex sample matrix
    
    k = length(z0)
    # KLH: Generate the Q matrix in the Bingham density. It will have first column of z0 and the remaining columns from Gram-Schmidt orthogonalisation of multivariate normal vectors.
    Q = matrix(0, nrow = k, ncol = k)
    Q[,1] = z0
    for (j in 2:(k)) {
        v <- rnorm(k) + 1i * rnorm(k)  
        for (i in 1:(j-1)) {
            v <- v - Q[,i] * sum(Conj(Q[,i]) * v)  # orthogonize
        }
        Q[,j] <- v / sqrt(sum(Mod(v)^2))  # standardize
    }
    
    L = diag(lam) # k
    
    A = Q %*% L %*% t(Conj(Q))
    
    # sample from real Bingham distribution
    u = as.vector(t(cbind(Re(z0), Im(z0))))
    
    B = matrix(0, 2*(k), 2*(k))
    for (h in 1:(k)){
        for (j in 1:(k)) {
            alpha = Mod(A[h,j])
            theta = -Arg(A[h,j])
            block = alpha * matrix(c(cos(theta), -sin(theta), sin(theta), cos(theta)), byrow = T)
            B[(2*h-1):(2*h), (2*j-1):(2*j)] = block
        }
    }
    
    s = Directional::rbingham(n, B)
    
    # convert to complex pre-shape under Kendall coordinate
    z = t(apply(s, 1, function(xi){
        yi = matrix(xi, ncol=2, byrow = T) # k * 2
        yi[,1] + 1i*yi[,2]
    }))
    
    # Procrustes rotate to z0
    z = t(apply(z, 1, function(xi){
        xi * exp(-1i * Arg(sum(Conj(z0) * xi)))
    }))
    return(z)
}

vec_hermitian <- function(A){
    # Transform a K*K complex Hermitian matrix to a real vector. 
    # input:
    #       A, K*K complex Hermitian. 
    # output:
    #       v, K^2 * 1 real vector.
    A_real = Re(A)
    A_im = Im(A)
    v_real = as.vector(A_real[upper.tri(A_real, diag = T)])
    v_im = as.vector(A_im[upper.tri(A_im)])
    return(c(v_real, v_im))
}

mat_hermitian <- function(v, K){
    # Transform a real vector into a K*K complex Hermitian matrix. The inverse of vec_hermitian().
    # input: 
    #       v, k^2 * 1 real vector. First K(K+1)/2 components are entries for the real part, remaining K(K-1)/2 for the imaginary part.
    #       K, scalar as the dimension of the complex Hermitian matrix
    # output:
    #       A, K*K complex Hermitian matrix
    A_real = matrix(0, nrow = K, ncol = K)
    A_im = matrix(0, nrow = K, ncol = K)
    
    A_real[upper.tri(A_real, diag = T)] = v[1:(K*(K+1)/2)]
    A_real[lower.tri(A_real)] = t(A_real)[lower.tri(A_real)]
    
    A_im[upper.tri(A_im)] = v[(1+(K*(K+1)/2)):K^2]
    A_im[lower.tri(A_im)] = -t(A_im)[lower.tri(A_im)]
    return(A_real + 1i * A_im)
}

ex_median_Kendall <- function(P, A_init = NULL){
    # Finds the ambient median for complex 2D shape data under Kendall's coordinate using nlm.
    # input:
    #       P, N*(k-1) complex matrices, representing 2D shape data with k landmarks 
    #       A_init, (k-1)^2*1 dimensional real vector, representing a vectorized complex Hermitian matrix, as the start of the nlm optimisation.
    # output:
    #       est, (k-1)*1 complex unit vector
    
    N <- dim(P)[1]; K <- dim(P)[2]
    
    if (is.null(A_init)) {
        A_init = vec_hermitian(diag(1,K))
    }
    
    # define objective
    obj <- function(A_vec){
        # transform to complex Grassmann manifold
        A = mat_hermitian(A_vec, K)
        
        sum(sapply(1:N, function(j){
            D = P[j,] %*% t(Conj(P[j,])) - A
            norm(D,"F")
        }))
    }
    
    result = nlm(f = obj, p = A_init)
    # convert estimate to a complex Hermitian matrix
    A_est = mat_hermitian(result$est, K)
    est = eigen(A_est)$vec[,1]
    return(list("est" = est,
                "A" = A_est,
                "minimum" = result$minimum,
                "gradient" = result$gradient,
                "iter" = result$iterations))
}


in_median_Kendall <- function(P, A_init = NULL){
# Finds the Frechet median for complex 2D shape data under Kendall's coordinate using nlm.
# input:
#       P, N*(k-1) complex matrices, representing 2D shape data with k landmarks
#       A_init, 2*(k-1) dimensional real vector, representing the real and imaginary part of an initial point. 
# output:
#       est, (k-1)*1 complex unit vector
    Pdim <- dim(P)
    if (is.null(A_init)) {
        # initial guess (extrinsic mean)
        # A_init = colMeans(P)
        # A_init = A_init / sqrt(sum(Mod(A_init)^2))
        # A_init = c(Re(A_init), Im(A_init)) # take out imaginary part to use nlm
        A_init = rep(0, 2*Pdim[2])
        A_init[1] = 1
    }
    
    # define objective
    obj <- function(A_vec){
        A_real = matrix(A_vec, ncol = 2)[,1]
        A_im = matrix(A_vec, ncol = 2)[,2]
        A = A_real + 1i * A_im
        
        A = A / sqrt(sum(Mod(A)^2))
        D = abs(Conj(P) %*% A)
        D = pmin(pmax(D, 0), 1) # constrain intrinsic distance into [0,1]
        sum(abs(acos(D)))
    }
    
    result = nlm(f = obj, p = A_init)
    A_est = matrix(result$estimate, ncol = 2)[,1] + 1i * matrix(result$estimate, ncol = 2)[,2]
    A_est = A_est / sqrt(sum(Mod(A_est)^2))
    return(list("est" = A_est,
                "minimum" = result$minimum,
                "gradient" = result$gradient,
                "iter" = result$iterations))
}

in_mean_Kendall <- function(P, A_init = NULL){
# Finds the Frechet mean for complex 2D shape data under Kendall's coordinate using nlm.
# input:
#       P, N*(k-1) complex matrices, representing 2D shape data with k landmarks
#       A_init, 2*(k-1) dimensional real vector, representing the real and imaginary part of an initial point. 
# output:
#       est, (k-1)*1 complex unit vector
    Pdim <- dim(P)
    if (is.null(A_init)) {
        # initial guess (extrinsic mean)
        # A_init = colMeans(P)
        # A_init = A_init / sqrt(sum(Mod(A_init)^2))
        # A_init = c(Re(A_init), Im(A_init)) # take out imaginary part to use nlm
        A_init = rep(0, 2*Pdim[2])
        A_init[1] = 1
    }
    
    # define objective
    obj <- function(A_vec){
        A_real = matrix(A_vec, ncol = 2)[,1]
        A_im = matrix(A_vec, ncol = 2)[,2]
        A = A_real + 1i * A_im
        
        A = A / sqrt(sum(Mod(A)^2))
        D = abs(Conj(P) %*% A)
        D = pmin(pmax(D, 0), 1) # constrain intrinsic distance into [0,1]
        sum(acos(D)^2)
    }
    
    result = nlm(f = obj, p = A_init)
    A_est = matrix(result$estimate, ncol = 2)[,1] + 1i * matrix(result$estimate, ncol = 2)[,2]
    A_est = A_est / sqrt(sum(Mod(A_est)^2))
    return(list("est" = A_est,
                "minimum" = result$minimum,
                "gradient" = result$gradient,
                "iter" = result$iterations))
}

handoutlier <- function(n){
    # Generate ellipse as outliers for the hand shape data. See Fletcher 2008 CVPR.
    # This function is adapted from https://github.com/DrewLazar/RobustManifold, also see Lin et al. 2024.
    # input: n, number of outliers generated.
    # output: 72 * n complex matrix
    out = matrix(0+0i, nrow = 72, ncol = n)
    for (J in 1:n) {
        a = runif(1, 0.5, 1); b = runif(1, 0.5, 1)
        for (I in 0:71) {
            out[I+1, J] = a * cos(I * pi / 36) + 1i * b * sin(I * pi / 36)
        }
    }
    # standardize
    for (J in 1:n) {
        out[,J] = out[,J] - sum(out[,J]) / 72 # centering the columns
        out[,J] = out[,J] / sqrt(sum(Mod(out[,J])^2))
    }
    return(out)
}
