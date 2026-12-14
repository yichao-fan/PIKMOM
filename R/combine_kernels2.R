combine.kernels2 <- function(X, scale = TRUE,
                            method = c("full-UMKL", "STATIS-UMKL", "sparse-UMKL"),
                            knn = 5, rho = 20) {
  # X <- list(...)          # legacy: X is expected in the calling environment
  method <- match.arg(method)
  
  if (!is.logical(scale)) {
    stop("scale must be either TRUE or FALSE")
  }
  if (!is.list(X)) {
    stop("X must be a list")
  }
  if (!is.numeric(knn) || knn < 1 || !is.finite(knn)) {
    stop("invalid value for 'knn'.", call. = FALSE)
  }
  if (!is.numeric(rho) || rho < 1 || !is.finite(rho)) {
    stop("invalid value for 'rho'.", call. = FALSE)
  }
  
  # ---- Step 1: per-kernel normalization --------------------------------
  if (scale) {
    X.scaled <- lapply(X, function(x) {
      # Cosine similarity: divide columns then rows by sqrt(diag(K))
      x.cosinus <- sweep(sweep(x$kernel, 2, sqrt(diag(x$kernel)), "/"),
                         1, sqrt(diag(x$kernel)), "/")
      # Double-centering
      t(t(x.cosinus - colSums(x.cosinus) / nrow(x.cosinus)) -
          rowSums(x.cosinus) / nrow(x.cosinus)) +
        sum(x.cosinus) / nrow(x.cosinus)^2
    })
  } else {
    X.scaled <- list()
    for (i in 1:length(X)) {
      X.scaled[[i]] <- X[[i]][["kernel"]]
    }
  }
  
  # Initial weight = 1 / number of kernels
  beta <- 1 / length(X.scaled)
  
  # ---- Step 2: solve for kernel weights --------------------------------
  if (method == "STATIS-UMKL") {
    similarities <- outer(
      1:length(X.scaled), 1:length(X.scaled),
      FUN = Vectorize(function(i, j) {
        tr(X.scaled[[i]] %*% X.scaled[[j]]) /
          (norm(X.scaled[[i]], type = "F") * norm(X.scaled[[j]], type = "F"))
      })
    )
    weights <- eigen(similarities, symmetric = TRUE)$vectors[, 1]
    weights <- weights / sum(weights)
    
  } else {
    # ---- Shared pre-computation for sparse-UMKL and full-UMKL ----------
    # Per-kernel kNN adjacency graph
    all.adjacency <- lapply(X.scaled, function(x) {
      adjacency.x <- apply(x, 1, function(row) {
        adjacency.row <- rank(row)
        adjacency.row[which(adjacency.row < length(adjacency.row) - knn)] <- 0
        adjacency.row[which(adjacency.row > 0)] <- 1
        adjacency.row
      })
      diag(adjacency.x) <- 0
      adjacency.x + t(adjacency.x)
    })
    # Fused graph: sum of per-kernel adjacency matrices
    graph.weights <- Reduce("+", all.adjacency)
    
    # Pairwise kernel dissimilarity weighted by the fused graph
    C.matrix <- outer(
      1:length(X.scaled), 1:length(X.scaled),
      FUN = Vectorize(function(i, j) {
        sum(graph.weights *
              apply(X.scaled[[i]], 1, function(rowi) {
                apply(X.scaled[[i]], 1, function(rowj) {
                  sum(abs(rowi - rowj))
                })
              }) %*%
              apply(X.scaled[[j]], 1, function(rowi) {
                apply(X.scaled[[j]], 1, function(rowj) {
                  sum(abs(rowi - rowj))
                })
              }))
      })
    )
    C.matrix <- matrix(unlist(C.matrix), nrow = length(X.scaled))
    
    if (method == "sparse-UMKL") {
      dvec <- rep(0, length(X.scaled))
      C.matrix.n <- sweep(sweep(C.matrix, 2, sqrt(diag(C.matrix)), "/"),
                          1, sqrt(diag(C.matrix)), "/")
      Dmat <- 2 * C.matrix.n
      Amat <- matrix(data = 1, nrow = nrow(Dmat), ncol = 1)
      Amat <- cbind(Amat, diag(1, nrow = nrow(Dmat), ncol = nrow(Dmat)))
      bvec <- rep(0, length(X.scaled) + 1)
      bvec[1] <- 1
      weights <- solve.QP(Dmat, dvec, Amat, bvec, meq = 1)$solution
      
    } else {
      # full-UMKL: ADMM
      k <- 1
      Z <- rep(1 / sqrt(length(X.scaled)), length(X.scaled))
      Y <- rep(0, length(X.scaled))
      threshold <- 10^(-2)
      C.matrix.n <- sweep(sweep(C.matrix, 2, sqrt(diag(C.matrix)), "/"),
                          1, sqrt(diag(C.matrix)), "/")
      Dmat <- C.matrix.n + diag(rho / 2, ncol = length(X.scaled),
                                nrow = length(X.scaled))
      Dmat <- 2 * Dmat
      Amat <- diag(1, nrow = dim(Dmat)[1], ncol = dim(Dmat)[1])
      bvec <- rep(0, length(X.scaled))
      repeat {
        dvec <- rho * Z - Y
        X.ADMM <- solve.QP(Dmat, dvec, Amat, bvec, meq = 0)$solution
        newZ <- X.ADMM / norm(matrix(X.ADMM), "2")
        if (k != 1 && norm(matrix(Z - newZ)) < threshold) break
        Z <- newZ
        Y <- Y + rho * (X.ADMM - Z)
        k <- k + 1
      }
      weights <- Z / norm(matrix(Z))
    }
  }
  
  # ---- Step 3: build meta-kernel ---------------------------------------
  meta.kernel <- lapply(as.list(1:length(X.scaled)), function(x) {
    X.scaled[[x]] * weights[x]
  })
  meta.kernel <- Reduce("+", meta.kernel)
  
  cl <- match.call()
  cl[[1]] <- as.name("combine.kernels2")
  result <- list(call = cl, kernel = meta.kernel, X = X, weights = weights)
  class(result) <- c("kernel", "metaKernel")
  return(invisible(result))
}