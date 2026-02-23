ex_median_axial <- function(P, A_init = NULL){
# Finds orthogonal axial frame (up to sign) using the ambient spatial median
# input: 
#       P, k*r*N 3D array of k*r matrices; r no larger than k                                                                                 
# output:
#       M, k*r matrix in Projective Stiefel manifold
    k <- dim(P)[1]; r <- dim(P)[2]; N <- dim(P)[3]
    
    if (is.null(A_init)) {
        A_init <- diag(k)[,1:r] 
    }
    # expand each axis to a symmetric matrix and vectorize it
    upper_idx <- upper.tri(matrix(0,k,k), diag = T)
    lower_idx <- lower.tri(matrix(0,k,k))
    A_vec_init <- sapply(1:r, function(j) {
        Aj <- A_init[, j] %*% t(A_init[, j])
        Aj[upper_idx]
    })
    A_vec_init <- as.vector(A_vec_init) # k(k+1)r/2 vector
    
    obj <- function(A_vec){
        A <- matrix(A_vec, ncol = r) # k(k+1)/2 * r, column vector stands for vectorized symmetric matrix  
        loss <- 0
        
        for (m in 1:N) {
            D <- sapply(1:r, function(j){
                # recover the symmetric matrix
                Aj = matrix(0, nrow = k, ncol = k)
                Aj[upper_idx] = A[,j]
                Aj[lower_idx] = t(Aj)[lower_idx]
                sum((P[,j,m] %*% t(P[,j,m]) - Aj)^2)
            })
            
            loss <- loss + sqrt(sum(D))
        }
        return(loss)
    }
    
    result <- nlm(obj, A_vec_init)
    Aj_est <- matrix(result$est, ncol = r)
    A_est <- sapply(1:r, function(j){
        Aj = matrix(0, k, k)
        Aj[upper_idx] = Aj_est[,j]
        Aj[lower_idx] = t(Aj)[lower_idx] # recover symmetric matrix Aj
        eigen(Aj)$vectors[,1] # return leading eigenvector with the largest eigenvalue
    })
    
    # project back to projective Stiefel manifold
    U = svd(A_est)$u; V = svd(A_est)$v; M = U %*% t(V)
    
    return(list("est" = M,
                "A_est" = A_est,
                "Aj_est" = Aj_est,
                "minimum" = result$minimum,
                "gradient" = result$gradient,
                "iter" = result$iterations))
}


ex_mean_axial <- function(P, U_init = NULL){
# Finds the sample mean of orthogonal axial frames using method proposed in Arnold and Jupp (2013), Biometrika
# input:
#       P, k*r*N 3D array of k*r orthogonal axial frames; r no larger than k
# output:
#       U_est, k*r matrix in Projective Stiefel manifold
    k = dim(P)[1]; r <- dim(P)[2]; N <- dim(P)[3]
    Tbar = array(0, dim=c(k,k,r))
    for (n_ in 1:N) {
        for (r_ in 1:r) {
            Tbar[,,r_] = Tbar[,,r_] + P[,r_,n_] %*% t(P[,r_,n_]) - diag(3) / 3
        }
    }
    Tbar = Tbar / N  
    
    if (is.null(U_init)) {
        U_init = diag(k)[,1:r]
    }
    
    obj <- function(U_vec){
        U = matrix(U_vec, nrow = k, ncol = r)
        # Gram-Schmidt orthonormal
        U = qr.Q(qr(U))[,1:r]
        
        -sum(sapply(1:r, function(j){t(U[,j]) %*% Tbar[,,j] %*% U[,j]}))
    }
    result = nlm(obj, as.vector(U_init))
    U_est = matrix(result$estimate, k, r)
    U_est = qr.Q(qr(U_est))[,1:r]
    return(list("est" = U_est,
                "minimum" = result$minimum,
                "gradient" = result$gradient,
                "iter" = result$iterations))
}

rfWatson <- function(n, mu, kappa){
# generate 3*3 axial samples from the frame Watson distribution under high concentration. 
# see Arnold and Jupp 2013. Biometrika. pp.579-580
# input:
#       n, number of samples
#       mu, SO(3) orthogonal basis
#       kappa, 3D vector for concentration
# output:
#       3*3*n array of samples
    ksum = sum(kappa)
    
    zs = array(0, dim = c(3,3,n))
    for (s in 1:n) {
        v1 = rnorm(1, 0, 1/(2*(ksum - kappa[1])))
        v2 = rnorm(1, 0, 1/(2*(ksum - kappa[2])))
        v3 = rnorm(1, 0, 1/(2*(ksum - kappa[3])))
        
        S = matrix(0, nrow = 3, ncol = 3) # skew-symmetric matrix
        S[1,2] = -v3; S[1,3] = v2; 
        S[2,1] = v3; S[2,3] = -v1;
        S[3,1] = -v2; S[3,2] = v1
        
        u1 = ifelse(runif(1, min = 0, max = 1)>0.5, 1, -1) * Matrix::expm(S) %*% mu[,1]
        u2 = ifelse(runif(1, min = 0, max = 1)>0.5, 1, -1) * Matrix::expm(S) %*% mu[,2]
        u3 = ifelse(runif(1, min = 0, max = 1)>0.5, 1, -1) * Matrix::expm(S) %*% mu[,3]
        
        zs[,,s] = as.matrix(cbind(u1,u2,u3))
    }
    return(zs)
}

vec_PRV <- function(P,M){
    # vectorization for projective Stiefel manifold, v4, that maps a matrix P in the tangent plane of M to a vector.
    # input: 
    #       P, k*r matrix in the tangent plane at M; rank r > 1.
    #       M, k*r matrix on Stiefel manifolds.
    # output:
    #       v, r(2k-r-1) vector.
    k = dim(P)[1]; r = dim(P)[2]
    e = diag(r)
    id_pairs = combn(r,2)
    v = apply(id_pairs, 2, function(id){
        alpha = id[1]
        beta = id[2]
        diff = t(M[,alpha]) %*% P %*% e[,beta] - t(M[,beta]) %*% P %*% e[,alpha]
        diff / sqrt(2)
    })
    
    
    if(r<k){
        # obtain basis of the orthogonal complement 
        M_perp = qr.Q(qr(M), complete = TRUE)[,(r+1):k]
        for (alpha in 1:r) {
            for(beta in 1:(k-r)){
                v = c(v, t(M_perp[,beta]) %*% P %*% e[,alpha])
            }
        }
    } 
    return(v)
}

v1 = function(A){
    B = A
    B[lower.tri(B)] = sqrt(2) * B[lower.tri(B)]
    as.vector(B[lower.tri(B, diag = T)])
}
