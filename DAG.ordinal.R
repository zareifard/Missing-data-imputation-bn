# ---------------------------------------------------------------------------
# Ordinal Directed Graphical Model
# ---------------------------------------------------------------------------

library(MASS)
library(tmvtnorm)
library(bayesm)
library(mice)
library(readxl)
library(writexl)

DAG.ordinal <- function(YOB, simulate, burnin, Break,
                        b.m = NULL, I.B = 0.00001, l.s = 0.1) {

  # ---------------------------------------------------------------------------
  # Data and missingness
  # ---------------------------------------------------------------------------

  # Code ordinal categories as 1, 2, ..., and missing values as NA.
  YOB <- as.data.frame(YOB)
  n <- nrow(YOB)
  K <- ncol(YOB)

  Na <- list()
  Miss.Mat <- matrix(FALSE, nrow = n, ncol = K)

  for (i in 1:n) {
    Na[[i]] <- which(is.na(YOB[i, ]))
    Miss.Mat[i, Na[[i]]] <- TRUE
  }

  # ---------------------------------------------------------------------------
  # MICE initialization
  # ---------------------------------------------------------------------------

  YOB_df <- as.data.frame(YOB)

  for (j in 1:K) {
    levs <- sort(unique(YOB[, j]))
    YOB_df[[j]] <- factor(YOB_df[[j]], levels = levs, ordered = TRUE)
  }

  pred <- matrix(0, nrow = K, ncol = K)
  colnames(pred) <- colnames(YOB_df)
  rownames(pred) <- colnames(YOB_df)

  k <- 3
  YOB_num <- as.data.frame(lapply(YOB_df, as.numeric))

  for (j in 1:K) {
    cors <- sapply(1:K, function(i) {
      cor(YOB_num[[j]], YOB_num[[i]], use = "pairwise.complete.obs")
    })

    cors[j] <- NA
    valid_cors <- which(!is.na(cors))
    k_eff <- min(k, length(valid_cors))

    if (k_eff > 0) {
      best <- order(abs(cors), decreasing = TRUE, na.last = NA)[1:k_eff]
      pred[j, best] <- 1
    }
  }

  methods <- rep("", K)

  for (j in 1:K) {
    if (length(levels(YOB_df[[j]])) == 2) {
      methods[j] <- "logreg"
    } else {
      methods[j] <- "polr"
    }
  }

  imp <- mice(
    YOB_df, m = 1, method = methods, predictorMatrix = pred,
    maxit = 20, printFlag = FALSE, seed = 123
  )

  Y_mice_comp_df <- complete(imp, 1)
  Y_mice_imp_full <- matrix(NA, nrow = n, ncol = K)

  for (j in 1:K) {
    Y_mice_imp_full[, j] <- as.numeric(as.character(Y_mice_comp_df[[j]]))
  }

  YOB.ok <- Y_mice_imp_full

  # ---------------------------------------------------------------------------
  # Initial values and prior parameters
  # ---------------------------------------------------------------------------

  Level <- apply(YOB.ok, 2, max)
  kappa <- list()
  beta <- rep(0, K)

  for (j in 1:K) {
    if (Level[j] > 2) {
      probit <- rordprobitGibbs(
        Data = list(X = cbind(rep(1, n)), y = YOB.ok[, j], k = Level[j]),
        Mcmc = list(R = 2000, keep = 5)
      )
      kappa[[j]] <- c(-Inf, apply(probit$cutdraw, 2, mean), Inf)
      beta[j] <- mean(probit$betadraw)
    }

    if (Level[j] == 2) {
      probit <- rbprobitGibbs(
        Data = list(X = cbind(rep(1, n)), y = YOB.ok[, j] - 1),
        Mcmc = list(R = 2000, keep = 5)
      )
      kappa[[j]] <- c(-Inf, 0, Inf)
      beta[j] <- mean(probit$betadraw)
    }
  }

  if (is.null(b.m)) b.m <- beta
  if (!is.matrix(I.B)) I.B <- diag(rep(I.B, K))  # Prior precision of beta

  sig2 <- rep(1, K)
  D.s <- diag(sig2)

  P = G <- diag(rep(2, K))
  L <- diag(rep(1, K))
  Q <- t(L) %*% L
  IL <- solve(L)
  S <- IL %*% t(IL)
  X <- matrix(NA, n, K)

  # ---------------------------------------------------------------------------
  # Storage
  # ---------------------------------------------------------------------------

  D.kappa <- list()
  for (j in 1:K) D.kappa[[j]] <- kappa[[j]]

  D.beta = S.beta = M.beta <- c()
  D.Lv = S.Lv = M.Lv <- c()
  D.G = D.P <- c()
  S.YNA <- matrix(0, nrow = n, ncol = K)
  XNA <- vector("list", n)

  R1 <- 0
  sim <- 0
  start_time <- Sys.time()

  # ---------------------------------------------------------------------------
  # Gibbs sampler
  # ---------------------------------------------------------------------------

  for (R in 1:simulate) {

    # -------------------------------------------------------------------------
    # Latent variables for observed entries
    # -------------------------------------------------------------------------

    Lo = Up <- rep(0, K)

    for (i in 1:n) {
      Nai <- Na[[i]]

      for (j in 1:K) {
        for (r in 1:Level[j]) {
          if (YOB.ok[i, j] == r) {
            Lo[j] <- kappa[[j]][r]
            Up[j] <- kappa[[j]][r + 1]
          }
        }
      }

      if (length(Nai) == 0) {
        X[i, ] <- as.vector(rtmvnorm(
          1, mean = beta, sigma = S, lower = Lo, upper = Up,
          algorithm = "gibbs", burn.in.samples = 100
        ))
      } else {
        X[i, -Nai] <- as.vector(rtmvnorm(
          1, mean = beta[-Nai], sigma = as.matrix(S[-Nai, -Nai]),
          lower = Lo[-Nai], upper = Up[-Nai],
          algorithm = "gibbs", burn.in.samples = 100
        ))
      }
    }

    # -------------------------------------------------------------------------
    # Latent variables and category assignments for missing entries
    # -------------------------------------------------------------------------

    for (i in 1:n) {
      Nai <- Na[[i]]

      if (length(Nai) > 0) {
        Si <- solve(Q[Nai, Nai])
        Mi <- beta[Nai] -
          Si %*% Q[Nai, -Nai] %*% (X[i, -Nai] - beta[-Nai])

        XNA[[i]] <- as.vector(mvrnorm(1, as.vector(Mi), Si))
        X[i, Nai] <- XNA[[i]]
      }
    }

    X.m <- as.vector(apply(X, 2, mean))
    X.B <- X - rep(1, n) %x% t(beta)

    for (i in 1:n) {
      Nai <- Na[[i]]

      if (length(Nai) > 0) {
        for (j in Nai) {
          C <- kappa[[j]]

          for (r in 1:(length(C) - 1)) {
            if (X[i, j] > C[r] & X[i, j] <= C[r + 1]) {
              YOB.ok[i, j] <- r
              break
            }
          }
        }
      }
    }

    # -------------------------------------------------------------------------
    # Cutoff updates: the first finite cutoff stays fixed
    # -------------------------------------------------------------------------

    for (j in 1:K) {
      if (Level[j] > 2) {
        for (r in 3:Level[j]) {
          kappa[[j]][r] <- runif(
            1,
            max(max(X[YOB.ok[, j] == r - 1, j]), kappa[[j]][r - 1]),
            min(min(X[YOB.ok[, j] == r, j]), kappa[[j]][r + 1])
          )
        }
      }
    }

    # -------------------------------------------------------------------------
    # Full conditional of beta
    # -------------------------------------------------------------------------

    S_beta <- solve(n * Q + I.B)
    M_beta <- S_beta %*% (n * Q %*% X.m + I.B %*% b.m)
    beta <- as.vector(mvrnorm(1, as.vector(M_beta), S_beta))

    X.B <- X - rep(1, n) %x% t(beta)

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

    Q <- t(L) %*% L
    IL <- solve(L)
    S <- IL %*% t(IL)

    # -------------------------------------------------------------------------
    # Save every Break-th draw after burn-in
    # -------------------------------------------------------------------------

    if (R > burnin) {
      R1 <- R1 + 1

      if (R1 == Break) {
        sim <- sim + 1

        D.beta <- rbind(D.beta, beta)
        D.Lv <- rbind(D.Lv, as.vector(t(L)))
        D.G <- rbind(D.G, as.vector(t(G)))
        D.P <- rbind(D.P, as.vector(t(P)))

        for (j in 1:K) D.kappa[[j]] <- rbind(D.kappa[[j]], kappa[[j]])

        S.YNA[Miss.Mat] <- S.YNA[Miss.Mat] + YOB.ok[Miss.Mat]
        R1 <- 0
      }
    }
  }

  # ---------------------------------------------------------------------------
  # Posterior summaries
  # ---------------------------------------------------------------------------

  E.beta <- apply(D.beta, 2, mean)

  E.kappa <- lapply(D.kappa, function(kappa) {
    apply(kappa[-1, , drop = FALSE], 2, mean)
  })

  E.L <- matrix(apply(D.Lv, 2, mean), K, K, byrow = TRUE)
  E.P <- matrix(apply(D.P, 2, mean), K, K, byrow = TRUE)
  E.G <- matrix(apply(D.G, 2, mean), K, K, byrow = TRUE)

  Q <- t(E.L) %*% E.L

  end_time <- Sys.time()
  time <- end_time - start_time

  # ---------------------------------------------------------------------------
  # Estimated DAG
  # ---------------------------------------------------------------------------

  Dag <- matrix(0, K, K)

  for (i in 2:K) {
    for (j in 1:(i - 1)) {
      if (E.G[i, j] < 0.5) Dag[i, j] <- 1
    }
  }

  # ---------------------------------------------------------------------------
  # Imputation results for missing entries only
  # ---------------------------------------------------------------------------

  Yimp <- matrix(NA, nrow = n, ncol = K)
  Y_mice_imp <- matrix(NA, nrow = n, ncol = K)

  Yimp[Miss.Mat] <- round(S.YNA[Miss.Mat] / sim)
  for (j in 1:K) Yimp[, j] <- pmin(pmax(Yimp[, j], 1), Level[j])

  Y_mice_imp[Miss.Mat] <- Y_mice_imp_full[Miss.Mat]

  # ---------------------------------------------------------------------------
  # Return results
  # ---------------------------------------------------------------------------

  return(list(
    E.beta = E.beta,
    E.kappa = E.kappa,
    E.L = E.L,
    E.P = E.P,
    E.G = E.G,
    Q = Q,
    Dag = Dag,
    Yimp = Yimp,
    Y_mice_imp = Y_mice_imp,
    time = time
  ))
}

# ---------------------------------------------------------------------------
# Example usage
# ---------------------------------------------------------------------------

# YOB <- read_excel("BreastCancer_19Variables_Ordered.xlsx")
#
# fit <- DAG.ordinal(
#   YOB, simulate = 100, burnin = 20, Break = 5,
#   b.m = NULL, I.B = 0.00001, l.s = 0.1
# )
#
# fit$Dag
# fit$E.kappa[[2]]
