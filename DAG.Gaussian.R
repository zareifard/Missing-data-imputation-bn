# ---------------------------------------------------------------------------
# Gaussian Directed Graphical Model
# ---------------------------------------------------------------------------

library(MASS)
library(mice)

DAG <- function(XOB, simulate, burnin, Break,
                b.m = NULL, I.B = 0.00001, l.s = 0.1,
                c.s1 = 1e-6, c.s2 = 1e-6) {

  # ---------------------------------------------------------------------------
  # Data and missingness
  # ---------------------------------------------------------------------------
  X.m<-as.vector(apply(XOB.ok,2,mean))    
  XOB <- as.data.frame(XOB)
  n <- nrow(XOB)
  K <- ncol(XOB)

  Na <- list()
  Miss.Mat <- matrix(FALSE, nrow = n, ncol = K)

  for (i in 1:n) {
    Na[[i]] <- which(is.na(XOB[i, ]))
    Miss.Mat[i, Na[[i]]] <- TRUE
  }

  # ---------------------------------------------------------------------------
  # MICE initialization
  # ---------------------------------------------------------------------------

  pred <- matrix(0, nrow = K, ncol = K)
  colnames(pred) <- colnames(XOB)
  rownames(pred) <- colnames(XOB)

  k <- 5

  for (j in 1:K) {
    cors <- sapply(1:K, function(i) {
      cor(XOB[[j]], XOB[[i]], use = "pairwise.complete.obs")
    })

    cors[j] <- NA
    best <- head(order(abs(cors), decreasing = TRUE, na.last = NA), k)
    pred[j, best] <- 1
  }

  imp <- mice(
    XOB, m = 1, method = "pmm", predictorMatrix = pred,
    maxit = 20, printFlag = FALSE, seed = 123
  )

  XOB.ok <- complete(imp, 1)

  # ---------------------------------------------------------------------------
  # Initial values and prior parameters
  # ---------------------------------------------------------------------------
  X.m<-as.vector(apply(XOB.ok,2,mean))    
  beta <- X.m
  if (is.null(b.m)) b.m <- X.m
  if (!is.matrix(I.B)) I.B <- diag(rep(I.B, K))

  sig2 <- 1 / as.vector(apply(XOB.ok, 2, var))

  P <- G <- diag(rep(2, K))
  L <- diag(rep(1, K))

  D.s <- diag(sig2)
  Q <- t(L) %*% D.s %*% L

  # ---------------------------------------------------------------------------
  # Storage
  # ---------------------------------------------------------------------------

  D.sig2 <- S.sig2 <- M.sig2 <- c()
  D.beta <- S.beta <- M.beta <- c()
  D.Lv <- S.Lv <- M.Lv <- c()
  D.G <- D.P <- c()
  S.XNA <- NULL
  XNA <- vector("list", n)
  R1 <- 0
  sim <- 0
  start_time <- Sys.time()

  # ---------------------------------------------------------------------------
  # Gibbs sampler
  # ---------------------------------------------------------------------------

  for (R in 1:simulate) {

    # -------------------------------------------------------------------------
    # Full conditional of beta
    # -------------------------------------------------------------------------

    S <- solve(n * Q + I.B)
    M <- S %*% (n * Q %*% X.m + I.B %*% b.m)
    beta <- as.vector(mvrnorm(1, as.vector(M), S))

    X.B <- XOB.ok - rep(1, n) %x% t(beta)

    # -------------------------------------------------------------------------
    # Full conditional of sig2
    # -------------------------------------------------------------------------

    # sig2 contains conditional precisions; c.s2 is the Gamma rate.
    ep <- L %*% t(X.B)

    for (i in 1:K) {
      sig2[i] <- rgamma(
        1, shape = c.s1 + n / 2,
        rate = 0.5 * (t(ep[i, ]) %*% ep[i, ]) + c.s2
      )
    }

    D.s <- diag(sig2)
    Q <- t(L) %*% D.s %*% L

    # -------------------------------------------------------------------------
    # Updates for L, G, and P
    # -------------------------------------------------------------------------

    # G[i, j] = 1 indicates an absent edge.
    for (i in 2:K) {
      for (j in 1:(i - 1)) {
        o <- t(L[i, -j]) %*% t(X.B[, -j])
        bb <- sig2[i] * sum(o * X.B[, j])
        aa <- l.s + sig2[i] * sum(X.B[, j]^2)

        if (R > 1) {
          ff <- exp(0.5 * bb^2 / aa)
          r.v <- sqrt(l.s / aa)
          if (ff == Inf) ff <- 10^250

          g <- sample(c(0, 1), 1, prob = c(r.v * ff, 1))
          if (g == 0) P[i, j] <- rbeta(1, 1, 2)
          if (g == 1) P[i, j] <- rbeta(1, 2, 1)

          G[i, j] <- sample(
            c(0, 1), 1, prob = c(r.v * ff * (1 - P[i, j]), P[i, j])
          )
        }

        if (G[i, j] == 1) L[i, j] <- 0
        if (G[i, j] == 0) L[i, j] <- rnorm(1, -bb / aa, sqrt(1 / aa))
      }
    }

    Q <- t(L) %*% D.s %*% L

    # -------------------------------------------------------------------------
    # Full conditional of missing entries
    # -------------------------------------------------------------------------

    for (i in 1:n) {
      Nai <- Na[[i]]

      if (length(Nai) > 0) {
        Si <- solve(Q[Nai, Nai, drop = FALSE])
        Mi <- beta[Nai] -
          Si %*% Q[Nai, -Nai, drop = FALSE] %*%
          (unlist(XOB.ok[i, -Nai]) - beta[-Nai])

        XNA[[i]] <- as.vector(mvrnorm(1, as.vector(Mi), Si))
        XOB.ok[i, Nai] <- XNA[[i]]
      }
    }

    X.m <- as.vector(apply(XOB.ok, 2, mean))

    # -------------------------------------------------------------------------
    # Save every Break-th draw after burn-in
    # -------------------------------------------------------------------------

    if (R > burnin) {
      R1 <- R1 + 1

      if (R1 == Break) {
        sim <- sim + 1

        D.beta <- rbind(D.beta, beta)
        D.sig2 <- rbind(D.sig2, sig2)
        D.Lv <- rbind(D.Lv, as.vector(t(L)))
        D.G <- rbind(D.G, as.vector(t(G)))
        D.P <- rbind(D.P, as.vector(t(P)))

        S.XNA <- if (is.null(S.XNA)) XNA else Map("+", S.XNA, XNA)

        R1 <- 0
      }
    }
  }

  # ---------------------------------------------------------------------------
  # Posterior summaries
  # ---------------------------------------------------------------------------

  E.beta <- apply(D.beta, 2, mean)
  E.sig2 <- apply(D.sig2, 2, mean)
  E.L <- matrix(apply(D.Lv, 2, mean), K, K, byrow = TRUE)
  E.P <- matrix(apply(D.P, 2, mean), K, K, byrow = TRUE)
  E.G <- matrix(apply(D.G, 2, mean), K, K, byrow = TRUE)

  Q <- t(E.L) %*% diag(E.sig2) %*% E.L

  # ---------------------------------------------------------------------------
  # Estimated DAG
  # ---------------------------------------------------------------------------

  Dag <- matrix(0, K, K)

  for (i in 2:K) {
    for (j in 1:(i - 1)) {
      if (E.G[i, j] < 0.5) Dag[i, j] <- 1
    }
  }

  end_time <- Sys.time()
  time <- end_time - start_time

  # ---------------------------------------------------------------------------
  # Imputation results for missing entries only
  # ---------------------------------------------------------------------------

  E.XNA <- lapply(S.XNA, "/", sim)
  Ximp <- matrix(NA, nrow = n, ncol = K)

  for (i in 1:n) {
    Nai <- Na[[i]]
    if (length(Nai) > 0) Ximp[i, Nai] <- E.XNA[[i]]
  }

  X_mice_imp <- matrix(NA, nrow = n, ncol = K)
  X_mice_imp[Miss.Mat] <- as.matrix(complete(imp, 1))[Miss.Mat]

  # ---------------------------------------------------------------------------
  # Return results
  # ---------------------------------------------------------------------------

  return(list(
    E.beta = E.beta,
    E.sig2 = E.sig2,
    E.L = E.L,
    E.P = E.P,
    E.G = E.G,
    Q = Q,
    Dag = Dag,
    Ximp = Ximp,
    X_mice_imp = X_mice_imp))
}

