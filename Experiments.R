
# Table 1: Standard error of the MC, AV, CV, LHS, and QMC methods with the Faure 
# sequence under three GBM constructions (RW, BB, PCA) for the valuation of 
# fixed-strike, backward-start, discrete-time arithmetic Asian European call options, 
# compared with the standard error reported by \citet{Boyle1977-kz}.
# Parameters: K = 100; r = 0.10; T = 0.2; 
# S0 ∈ {90, 100, 110}; sigma ∈ {0.2, 0.4, 0.6}; 
# n = 100; m = 10,000; k = 50.

K <- 100; r <- 0.10; T <- 0.2; k <- 50; n <- 100; m <- 10000; dt <- T / k
simulate_paths_bb <- function(S0, sigma, Z) {
  t <- seq(dt, T, length.out = k)
  W_T <- rnorm(nrow(Z), mean = 0, sd = sqrt(T))
  W <- matrix(0, nrow = nrow(Z), ncol = k)
  for (i in 1:k) {
    t_i <- t[i]
    mean_cond <- (t_i / T) * W_T
    var_cond <- t_i * (1 - t_i / T)
    W[, i] <- mean_cond + sqrt(var_cond) * Z[, i]
  }
  drift <- (r - 0.5 * sigma^2) * t
  diffusion <- sigma * W
  S <- S0 * exp(drift + diffusion)
  return(S)
}
simulate_paths_pca <- function(S0, sigma, Z) {
  time_grid <- seq(dt, T, length.out = k)
  cov_W <- outer(time_grid, time_grid, FUN = pmin)
  eig <- eigen(cov_W, symmetric = TRUE)
  Q <- eig$vectors
  L_sqrt <- diag(sqrt(eig$values))
  Z <- matrix(rnorm(n * k), nrow = n, ncol = k)
  W <- Z %*% L_sqrt %*% t(Q)
  drift <- outer((r - 0.5 * sigma^2) * time_grid, rep(1, n))
  diffusion <- sigma * t(W)
  S <- S0 * exp(drift + diffusion)
  return(t(S))
}
simulate_paths_rw <- function(S0, sigma, Z) {
  dt_vec <- rep(dt, k)
  t_vec <- cumsum(dt_vec)
  W <- matrix(0, nrow = nrow(Z), ncol = k)
  W[, 1] <- sqrt(dt_vec[1]) * Z[, 1]
  for (j in 2:k) {
    W[, j] <- W[, j - 1] + sqrt(dt_vec[j]) * Z[, j]
  }
  X <- (r - 0.5 * sigma^2) * t_vec + sigma * W
  return(S0 * exp(X))
}
simulate_MC <- function(S0, sigma, method = "bb") {
  Z <- matrix(rnorm(n * k), nrow = n)
  paths <- switch(method,
                  "bb" = simulate_paths_bb(S0, sigma, Z),
                  "pca" = simulate_paths_pca(S0, sigma, Z),
                  "rw"  = simulate_paths_rw(S0, sigma, Z),
                  stop("Método inválido"))
  A <- rowMeans(paths)
  mean(exp(-r * T) * pmax(A - K, 0))
}
simulate_VA <- function(S0, sigma, method = "bb") {
  Z_half <- matrix(rnorm((n / 2) * k), nrow = n / 2)
  Z_full <- rbind(Z_half, -Z_half)
  paths <- switch(method,
                  "bb" = simulate_paths_bb(S0, sigma, Z_full),
                  "pca" = simulate_paths_pca(S0, sigma, Z_full),
                  "rw"  = simulate_paths_rw(S0, sigma, Z_full),
                  stop("Método inválido"))
  A <- rowMeans(paths)
  mean(exp(-r * T) * pmax(A - K, 0))
}
geom_asian_price <- function(S0, sigma) {
  sigma_g <- sigma * sqrt((k + 1) * (2 * k + 1) / (6 * k^2))
  mu_g <- (r - 0.5 * sigma^2) * (k + 1) / (2 * k) + 0.5 * sigma_g^2
  d1 <- (log(S0 / K) + (mu_g + 0.5 * sigma_g^2) * T) / (sigma_g * sqrt(T))
  d2 <- d1 - sigma_g * sqrt(T)
  price <- exp(-r * T) * (S0 * exp(mu_g * T) * pnorm(d1) - K * pnorm(d2))
  return(price)
}
simulate_VC <- function(S0, sigma, method = "bb") {
  Z <- matrix(rnorm(n * k), nrow = n)
  paths <- switch(method,
                  "bb" = simulate_paths_bb(S0, sigma, Z),
                  "pca" = simulate_paths_pca(S0, sigma, Z),
                  "rw"  = simulate_paths_rw(S0, sigma, Z),
                  stop("Método inválido"))
  A <- rowMeans(paths)
  G <- exp(rowMeans(log(paths)))
  payoff_arith <- exp(-r * T) * pmax(A - K, 0)
  payoff_geom <- exp(-r * T) * pmax(G - K, 0)
  P_G <- geom_asian_price(S0, sigma)
  mean(payoff_arith + (P_G - payoff_geom))
}
generate_lhs <- function(n, d) {
  U <- matrix(runif(n * d), nrow = n, ncol = d)
  lhs <- matrix(0, nrow = n, ncol = d)
  for (j in 1:d) {
    perm <- sample(1:n)
    lhs[, j] <- (perm - 1 + U[, j]) / n
  }
  return(lhs)
}
simulate_LHS <- function(S0, sigma, method = "bb") {
  U <- generate_lhs(n, k)
  Z <- qnorm(U)
  paths <- switch(method,
                  "bb" = simulate_paths_bb(S0, sigma, Z),
                  "pca" = simulate_paths_pca(S0, sigma, Z),
                  "rw"  = simulate_paths_rw(S0, sigma, Z),
                  stop("Método inválido"))
  A <- rowMeans(paths)
  mean(exp(-r * T) * pmax(A - K, 0))
}
S0_ratios <- c(0.9, 1.0, 1.1); sigmas <- c(0.2, 0.4, 0.6); metodos <- c("bb", "pca", "rw")
for (metodo in metodos) {
  cat("\n--- Método:", toupper(metodo), "---\n")
  for (sigma in sigmas) {
    for (S0_ratio in S0_ratios) {
      S0 <- K * S0_ratio
      set.seed(123)
      cat(sprintf("S0 = %.1f, sigma = %.1f\n", S0, sigma))
      mc <- replicate(m, simulate_MC(S0, sigma, metodo))
      va <- replicate(m, simulate_VA(S0, sigma, metodo))
      vc <- replicate(m, simulate_VC(S0, sigma, metodo))
      lhs <- replicate(m, simulate_LHS(S0, sigma, metodo))
      cat(sprintf("  MC:   %.4f\n", sd(mc)))
      cat(sprintf("  VA:   %.4f\n", sd(va)))
      cat(sprintf("  VC:   %.4f\n", sd(vc)))
      cat(sprintf("  LHS:  %.4f\n", sd(lhs)))
    }
  }
}
library(numbers)
library(stats)
library(ggplot2)
B_ARY <- function(k, b) {
  if (k > 0) {
    jmax <- floor(log(k) / log(b))
    a <- rep(0, jmax + 1)
    q <- floor(b^jmax)
    for (j in 1:(jmax + 1)) {
      a[j] <- floor(k / q)
      k <- k - q * a[j]
      q <- q / b
    }
    return(a)
  } else {
    return(0)
  }
}
NEXTB_ARY <- function(ain, b) {
  m <- length(ain)
  aout <- ain
  carry <- TRUE
  for (i in m:1) {
    if (carry) {
      if (ain[i] == b - 1) {
        aout[i] <- 0
      } else {
        aout[i] <- ain[i] + 1
        carry <- FALSE
      }
    } else {
      aout[i] <- ain[i]
    }
  }
  if (carry) {
    aout <- c(1, aout)
  }
  return(aout)
}
FAUREMAT <- function(r, i) {
  C <- matrix(0, nrow = r, ncol = r)
  C[1,1] <- 1
  
  if (r >= 2) {
    for (m in 2:r) {
      C[m, m] <- 1
      C[1, m] <- i * C[1, m - 1]
    }
    if (r >= 3) {
      for (n in 3:r) {
        for (m in 2:(n - 1)) {
          C[m, n] <- C[m -1, n -1] + i * C[m, n -1]
        }
      }
    }
  }
  return(C)
}
FAUREPTS <- function(no, npts, d, b) {
  nmax <- no + npts - 1
  rmax <- 1 + floor(log(nmax) / log(b))
  P <- matrix(0, nrow = npts, ncol = d)
  y <- rep(0, rmax)
  r <- 1 + floor(log(max(1, no -1)) / log(b))
  qnext <- b
  a <- B_ARY(no -1, b)
  C_list <- list()
  for (i in 1:(d -1)) {
    C_list[[i]] <- FAUREMAT(rmax, i)
  }
  bpwrs <- b^(-(1:rmax))
  for (k in no:nmax) {
    a <- NEXTB_ARY(a, b)
    if (k == qnext) {
      r <- r +1
      qnext <- b * qnext
    }
    for (j in 1:r) {
      P[k - no +1, 1] <- P[k - no +1, 1] + bpwrs[j] * a[r - j +1]
    }
    for (i in 2:d) {
      C <- C_list[[i -1]]
      for (m in 1:r) {
        for (n in 1:r) {
          y[m] <- y[m] + C[m, n] * a[r - n +1]
        }
        y[m] <- y[m] %% b
      }
      for (m in 1:r) {
        P[k - no +1, i] <- P[k - no +1, i] + bpwrs[m] * y[m]
        y[m] <- 0
      }
    }
  }
  return(P)
}
simulate_paths_rw <- function(S0, sigma, r, T, k, Z)  {
  dt <- T / k
  dt_vec <- rep(dt, k)
  t_vec <- cumsum(dt_vec)
  W <- matrix(0, nrow = nrow(Z), ncol = k)
  W[, 1] <- sqrt(dt_vec[1]) * Z[, 1]
  for (j in 2:k) {
    W[, j] <- W[, j - 1] + sqrt(dt_vec[j]) * Z[, j]
  }
  X <- (r - 0.5 * sigma^2) * t_vec + sigma * W
  return(S0 * exp(X))
}
simulate_paths_bb <- function(S0, sigma, r, T, k, Z) {
  n <- nrow(Z)
  t <- seq(T / k, T, length.out = k)
  W_T <- rnorm(n, 0, sqrt(T))
  W <- matrix(0, n, k)
  for (i in 1:k) {
    mean_cond <- (t[i] / T) * W_T
    var_cond <- t[i] * (1 - t[i] / T)
    W[, i] <- mean_cond + sqrt(var_cond) * Z[, i]
  }
  drift <- (r - 0.5 * sigma^2) * t
  S <- S0 * exp(matrix(drift, n, k, byrow = TRUE) + sigma * W)
  return(S)
}
simulate_paths_pca <- function(S0, sigma, r, T, k, Z) {
  n <- nrow(Z)
  time_grid <- seq(T / k, T, length.out = k)
  cov_W <- outer(time_grid, time_grid, FUN = pmin)
  eig <- eigen(cov_W, symmetric = TRUE)
  Q <- eig$vectors
  L_sqrt <- diag(sqrt(eig$values))
  W <- Z %*% L_sqrt %*% t(Q)
  drift <- outer((r - 0.5 * sigma^2) * time_grid, rep(1, n))
  diffusion <- sigma * t(W)
  S <- S0 * exp(drift + diffusion)
  return(t(S))
}
S0_ratios <- c(0.9,1.0,1.1); sigmas <- c(0.2,0.4,0.6); metodos <- c("bb","pca","rw"); K <- 100; r <- 0.10; T <- 0.2; k <- 50; n <- 100; m <- 10000
results <- data.frame(
  S0 = numeric(),
  Sigma = numeric(),
  Method = character(),
  MeanPrice = numeric(),
  StdError = numeric(),
  stringsAsFactors = FALSE
)
for (S0 in S0_ratios * K) {
  for (sigma in sigmas) {
    for (metodo in metodos) {
      cat("\n--- S0:", S0, "Sigma:", sigma, "Method:", toupper(metodo), "---\n")
      prices <- replicate(m, {
        Z <- matrix(rnorm(n * k), nrow = n)
        paths <- switch(metodo,
                        "bb" = simulate_paths_bb(S0, sigma, r, T, k, Z),
                        "pca" = simulate_paths_pca(S0, sigma, r, T, k, Z),
                        "rw" = simulate_paths_rw(S0, sigma, r, T, k, Z),
                        stop("Método inválido"))
        A <- rowMeans(paths)
        payoff <- exp(-r * T) * pmax(A - K, 0)
        mean(payoff)
      })
      mean_price <- mean(prices)
      std_error <- sd(prices) / sqrt(m)
      results <- rbind(results, data.frame(
        S0 = S0,
        Sigma = sigma,
        Method = toupper(metodo),
        MeanPrice = mean_price,
        StdError = std_error
      ))
      
      cat(sprintf("Mean Price: %.4f, Std Error: %.6f\n", mean_price, std_error))
    }
  }
}


# Figure: Evolution of the standard error in the valuation of fixed-strike, 
# backward-start, discrete-time arithmetic Asian European call options as 
# a function of the number of time steps (k), for MC, AV, CV, and LHS, 
# using trajectories generated via BB and PCA. 
# Parameters: K = 100; r = 0.10; T = 0.2; S0 = 100; sigma = 0.2; 
# n = 100; m = 10,000; and k ∈ {5, 10, …, 100}.

library(ggplot2)
library(tidyr)
library(dplyr)
K <- 100; r <- 0.10; T <- 0.2; n <- 100; m <- 10000; S0 <- 100; sigma <- 0.2; ks <- seq(5, 100, by = 5)
simulate_bb_paths <- function(S0, sigma, k, Z) {
  dt <- T / k
  times <- seq(dt, T, length.out = k)
  W_T <- rnorm(nrow(Z), mean = 0, sd = sqrt(T))
  W <- matrix(0, nrow = nrow(Z), ncol = k)
  for (i in 1:k) {
    t_i <- times[i]
    mean_cond <- (t_i / T) * W_T
    var_cond <- t_i * (1 - t_i / T)
    W[, i] <- Z[, i] * sqrt(var_cond) + mean_cond
  }
  drift <- (r - 0.5 * sigma^2) * times
  diffusion <- sigma * W
  S0 * exp(drift + diffusion)
}
evaluate_bb_errors <- function(k) {
  dt <- T / k
  mc_vals <- replicate(m, {
    Z <- matrix(rnorm(n * k), nrow = n)
    paths <- simulate_bb_paths(S0, sigma, k, Z)
    A <- rowMeans(paths)
    mean(exp(-r * T) * pmax(A - K, 0))
  })
  anti_vals <- replicate(m, {
    Z_half <- matrix(rnorm((n / 2) * k), nrow = n / 2)
    Z_full <- rbind(Z_half, -Z_half)
    paths <- simulate_bb_paths(S0, sigma, k, Z_full)
    A <- rowMeans(paths)
    mean(exp(-r * T) * pmax(A - K, 0))
  })
  ctrl_vals <- replicate(m, {
    Z <- matrix(rnorm(n * k), nrow = n)
    paths <- simulate_bb_paths(S0, sigma, k, Z)
    A <- rowMeans(paths)
    G <- exp(rowMeans(log(paths)))
    payoff_arith <- exp(-r * T) * pmax(A - K, 0)
    payoff_geom <- exp(-r * T) * pmax(G - K, 0)
    sigma_g <- sigma * sqrt((k + 1) * (2 * k + 1) / (6 * k^2))
    mu_g <- (r - 0.5 * sigma^2) * (k + 1) / (2 * k) + 0.5 * sigma_g^2
    d1 <- (log(S0 / K) + (mu_g + 0.5 * sigma_g^2) * T) / (sigma_g * sqrt(T))
    d2 <- d1 - sigma_g * sqrt(T)
    P_G <- exp(-r * T) * (S0 * exp(mu_g * T) * pnorm(d1) - K * pnorm(d2))
    mean(payoff_arith + (P_G - payoff_geom))
  })
  lhs_vals <- replicate(m, {
    U <- matrix(runif(n * k), nrow = n)
    lhs <- matrix(0, nrow = n, ncol = k)
    for (j in 1:k) {
      perm <- sample(1:n)
      lhs[, j] <- (perm - 1 + U[, j]) / n
    }
    Z <- qnorm(lhs)
    paths <- simulate_bb_paths(S0, sigma, k, Z)
    A <- rowMeans(paths)
    mean(exp(-r * T) * pmax(A - K, 0))
  })
  data.frame(
    k = k,
    MC = sd(mc_vals),
    Antiteticas = sd(anti_vals),
    Control = sd(ctrl_vals),
    LHS = sd(lhs_vals)
  )
}
bb_results <- do.call(rbind, lapply(ks, evaluate_bb_errors))
bb_long <- pivot_longer(bb_results, cols = -k, names_to = "Técnica", values_to = "Error")
for (tec in unique(bb_long$Técnica)) {
  df_tec <- filter(bb_long, Técnica == tec)
  p <- ggplot(df_tec, aes(x = k, y = Error)) +
    geom_line(color = "blue", linewidth = 1) +
    geom_point(color = "red") +
    labs(title = paste("BB - Error vs k (", tec, ")"), x = "k (pasos)", y = "Error estándar") +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 16),
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 14),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12)
    )
  print(p)
}
simulate_pca_paths <- function(S0, sigma, k, Z) {
  dt <- T / k
  t <- seq(dt, T, length.out = k)
  cov_W <- outer(t, t, FUN = pmin)
  eig <- eigen(cov_W, symmetric = TRUE)
  Q <- eig$vectors
  L <- diag(sqrt(pmax(eig$values, 0)))
  W <- Z %*% L %*% t(Q)
  drift <- outer((r - 0.5 * sigma^2) * t, rep(1, nrow(Z)))
  diffusion <- sigma * t(W)
  S0 * exp(drift + diffusion)
}

evaluate_pca_errors <- function(k) {
  mc_vals <- replicate(m, {
    Z <- matrix(rnorm(n * k), nrow = n)
    paths <- simulate_pca_paths(S0, sigma, k, Z)
    A <- rowMeans(paths)
    mean(exp(-r * T) * pmax(A - K, 0))
  })
  anti_vals <- replicate(m, {
    Z_half <- matrix(rnorm((n / 2) * k), nrow = n / 2)
    Z_full <- rbind(Z_half, -Z_half)
    paths <- simulate_pca_paths(S0, sigma, k, Z_full)
    A <- rowMeans(paths)
    mean(exp(-r * T) * pmax(A - K, 0))
  })
  ctrl_vals <- replicate(m, {
    Z <- matrix(rnorm(n * k), nrow = n)
    paths <- simulate_pca_paths(S0, sigma, k, Z)
    A <- rowMeans(paths)
    G <- exp(rowMeans(log(paths)))
    payoff_arith <- exp(-r * T) * pmax(A - K, 0)
    payoff_geom <- exp(-r * T) * pmax(G - K, 0)
    sigma_g <- sigma * sqrt((k + 1) * (2 * k + 1) / (6 * k^2))
    mu_g <- (r - 0.5 * sigma^2) * (k + 1) / (2 * k) + 0.5 * sigma_g^2
    d1 <- (log(S0 / K) + (mu_g + 0.5 * sigma_g^2) * T) / (sigma_g * sqrt(T))
    d2 <- d1 - sigma_g * sqrt(T)
    P_G <- exp(-r * T) * (S0 * exp(mu_g * T) * pnorm(d1) - K * pnorm(d2))
    mean(payoff_arith + (P_G - payoff_geom))
  })
  lhs_vals <- replicate(m, {
    U <- matrix(runif(n * k), nrow = n)
    lhs <- matrix(0, nrow = n, ncol = k)
    for (j in 1:k) {
      perm <- sample(1:n)
      lhs[, j] <- (perm - 1 + U[, j]) / n
    }
    Z <- qnorm(lhs)
    paths <- simulate_pca_paths(S0, sigma, k, Z)
    A <- rowMeans(paths)
    mean(exp(-r * T) * pmax(A - K, 0))
  })
  data.frame(
    k = k,
    MC = sd(mc_vals),
    Antiteticas = sd(anti_vals),
    Control = sd(ctrl_vals),
    LHS = sd(lhs_vals)
  )
}
pca_results <- do.call(rbind, lapply(ks, evaluate_pca_errors))
pca_long <- pivot_longer(pca_results, cols = -k, names_to = "Técnica", values_to = "Error")
for (tec in unique(pca_long$Técnica)) {
  df_tec <- filter(pca_long, Técnica == tec)
  p <- ggplot(df_tec, aes(x = k, y = Error)) +
    geom_line(color = "darkgreen", linewidth = 1) +
    geom_point(color = "orange") +
    labs(title = paste("PCA - Error vs k (", tec, ")"), x = "k (pasos)", y = "Error estándar") +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 16),
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 14),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12)
    )
  print(p)
}


# Table 2: Estimated prices of fixed-strike, backward-start, discrete-time arithmetic 
# Asian European call options using MC, AV, CV, LHS, and QMC methods with the 
# Faure sequence under three GBM constructions (RW, BB, PCA), compared with 
# those of \citet{Turnbull1991-rw} (TW).
# Parameters: K ∈ {90, 95, 100, 105, 110}; r = 0.09; T = 60/365; S0 = 100; 
# sigma ∈ {0.2, 0.3}; n = 10,000; k = 120.


S0 <- 100; r <- 0.09; T <- 60/365; k_total <- 120; k_future <- 60; n <- 10000; Ks <- c(90,95,100,105,110); sigmas <- c(0.2,0.3); past_prices <- rep(S0,60)
simulate_paths_rw <- function(S0, sigma, Z) {
  dt <- T / k_future
  t_vec <- seq(dt, T, dt)
  W <- matrix(0, nrow(Z), k_future)
  W[,1] <- sqrt(dt) * Z[,1]
  for (j in 2:k_future) {
    W[,j] <- W[,j-1] + sqrt(dt) * Z[,j]
  }
  S0 * exp((r - 0.5 * sigma^2) * t_vec + sigma * W)
}
simulate_paths_bb <- function(S0, sigma, Z) {
  t <- seq(T / k_future, T, length.out = k_future)
  W_T <- rnorm(nrow(Z), 0, sqrt(T))
  W <- matrix(0, nrow(Z), k_future)
  for (i in 1:k_future) {
    mean_cond <- (t[i]/T) * W_T
    var_cond <- t[i] * (1 - t[i]/T)
    W[,i] <- mean_cond + sqrt(var_cond) * Z[,i]
  }
  S0 * exp((r - 0.5 * sigma^2) * t + sigma * W)
}
simulate_paths_pca <- function(S0, sigma, Z) {
  time_grid <- seq(T / k_future, T, length.out = k_future)
  cov_W <- outer(time_grid, time_grid, pmin)
  eig <- eigen(cov_W, symmetric = TRUE)
  Q <- eig$vectors
  L_sqrt <- diag(sqrt(eig$values))
  W <- Z %*% L_sqrt %*% t(Q)
  t(S0 * exp(outer((r - 0.5 * sigma^2) * time_grid, rep(1, nrow(Z))) + sigma * t(W)))
}
simulate_MC <- function(S0, sigma, method, K) {
  Z <- matrix(rnorm(n * k_future), n, k_future)
  paths <- switch(method,
                  "BB" = simulate_paths_bb(S0, sigma, Z),
                  "PCA" = simulate_paths_pca(S0, sigma, Z),
                  "RW" = simulate_paths_rw(S0, sigma, Z),
                  stop("Método inválido"))
  A <- rowMeans(cbind(matrix(past_prices, n, 60, byrow=TRUE), paths))
  mean(exp(-r * T) * pmax(A - K, 0))
}
simulate_VA <- function(S0, sigma, method, K) {
  Z_half <- matrix(rnorm((n/2) * k_future), n/2, k_future)
  Z <- rbind(Z_half, -Z_half)
  paths <- switch(method,
                  "BB" = simulate_paths_bb(S0, sigma, Z),
                  "PCA" = simulate_paths_pca(S0, sigma, Z),
                  "RW" = simulate_paths_rw(S0, sigma, Z),
                  stop("Método inválido"))
  A <- rowMeans(cbind(matrix(past_prices, n, 60, byrow=TRUE), paths))
  mean(exp(-r * T) * pmax(A - K, 0))
}
geom_asian_price <- function(S0, sigma, K) {
  sigma_g <- sigma * sqrt((k_total +1)*(2*k_total +1)/(6*k_total^2))
  mu_g <- (r -0.5*sigma^2)*(k_total +1)/(2*k_total) +0.5*sigma_g^2
  d1 <- (log(S0/K) + (mu_g +0.5*sigma_g^2)*T)/(sigma_g*sqrt(T))
  d2 <- d1 - sigma_g*sqrt(T)
  exp(-r*T)*(S0*exp(mu_g*T)*pnorm(d1) - K*pnorm(d2))
}
simulate_VC <- function(S0, sigma, method, K) {
  Z <- matrix(rnorm(n * k_future), n, k_future)
  paths <- switch(method,
                  "BB" = simulate_paths_bb(S0, sigma, Z),
                  "PCA" = simulate_paths_pca(S0, sigma, Z),
                  "RW" = simulate_paths_rw(S0, sigma, Z),
                  stop("Método inválido"))
  A <- rowMeans(cbind(matrix(past_prices, n, 60, byrow=TRUE), paths))
  G <- exp(rowMeans(log(cbind(matrix(past_prices, n, 60, byrow=TRUE), paths))))
  payoff_arith <- exp(-r * T) * pmax(A - K, 0)
  payoff_geom <- exp(-r * T) * pmax(G - K, 0)
  P_G <- geom_asian_price(S0, sigma, K)
  mean(payoff_arith + (P_G - payoff_geom))
}
generate_lhs <- function(n, d) {
  U <- matrix(runif(n * d), n, d)
  lhs <- matrix(0, n, d)
  for (j in 1:d) {
    perm <- sample(1:n)
    lhs[,j] <- (perm - 1 + U[,j]) / n
  }
  lhs
}
simulate_LHS <- function(S0, sigma, method, K) {
  U <- generate_lhs(n, k_future)
  Z <- qnorm(U)
  paths <- switch(method,
                  "BB" = simulate_paths_bb(S0, sigma, Z),
                  "PCA" = simulate_paths_pca(S0, sigma, Z),
                  "RW" = simulate_paths_rw(S0, sigma, Z),
                  stop("Método inválido"))
  A <- rowMeans(cbind(matrix(past_prices, n, 60, byrow=TRUE), paths))
  mean(exp(-r * T) * pmax(A - K, 0))
}
results <- data.frame(Sigma=numeric(), K=numeric(), Method=character(), Technique=character(), Price=numeric())
set.seed(123)
methods <- c("RW", "BB", "PCA")
for (sigma in sigmas) {
  for (K in Ks) {
    for (method in methods) {
      cat("\n--- Sigma:", sigma, "K:", K, "Method:", method, "---\n")
      mc  <- simulate_MC(S0, sigma, method, K)
      va  <- simulate_VA(S0, sigma, method, K)
      vc  <- simulate_VC(S0, sigma, method, K)
      lhs <- simulate_LHS(S0, sigma, method, K)
      results <- rbind(results, data.frame(Sigma=sigma, K=K, Method=method, Technique="MC", Price=mc))
      results <- rbind(results, data.frame(Sigma=sigma, K=K, Method=method, Technique="VA", Price=va))
      results <- rbind(results, data.frame(Sigma=sigma, K=K, Method=method, Technique="VC", Price=vc))
      results <- rbind(results, data.frame(Sigma=sigma, K=K, Method=method, Technique="LHS", Price=lhs))
    }
  }
}
options(scipen=999)
results$Price <- round(results$Price, 4)
print(results)
library(numbers)
library(stats)
library(ggplot2)
B_ARY <- function(k, b) {
  if (k > 0) {
    jmax <- floor(log(k) / log(b))
    a <- rep(0, jmax + 1)
    q <- floor(b^jmax)
    for (j in 1:(jmax + 1)) {
      a[j] <- floor(k / q)
      k <- k - q * a[j]
      q <- q / b
    }
    return(a)
  } else {
    return(0)
  }
}
NEXTB_ARY <- function(ain, b) {
  m <- length(ain)
  aout <- ain
  carry <- TRUE
  
  for (i in m:1) {
    if (carry) {
      if (ain[i] == b - 1) {
        aout[i] <- 0
      } else {
        aout[i] <- ain[i] + 1
        carry <- FALSE
      }
    } else {
      aout[i] <- ain[i]
    }
  }
  if (carry) {
    aout <- c(1, aout)
  }
  return(aout)
}
FAUREMAT <- function(r, i) {
  C <- matrix(0, nrow = r, ncol = r)
  C[1,1] <- 1
  if (r >= 2) {
    for (m in 2:r) {
      C[m, m] <- 1
      C[1, m] <- i * C[1, m - 1]
    }
    if (r >= 3) {
      for (n in 3:r) {
        for (m in 2:(n - 1)) {
          C[m, n] <- C[m -1, n -1] + i * C[m, n -1]
        }
      }
    }
  }
  return(C)
}
FAUREPTS <- function(no, npts, d, b) {
  nmax <- no + npts - 1
  rmax <- 1 + floor(log(nmax) / log(b))
  P <- matrix(0, nrow = npts, ncol = d)
  y <- rep(0, rmax)
  r <- 1 + floor(log(max(1, no -1)) / log(b))
  qnext <- b
  a <- B_ARY(no -1, b)
  C_list <- list()
  for (i in 1:(d -1)) {
    C_list[[i]] <- FAUREMAT(rmax, i)
  }
  bpwrs <- b^(-(1:rmax))
  for (k in no:nmax) {
    a <- NEXTB_ARY(a, b)
    if (k == qnext) {
      r <- r +1
      qnext <- b * qnext
    }
    for (j in 1:r) {
      P[k - no +1, 1] <- P[k - no +1, 1] + bpwrs[j] * a[r - j +1]
    }
    for (i in 2:d) {
      C <- C_list[[i -1]]
      for (m in 1:r) {
        for (n in 1:r) {
          y[m] <- y[m] + C[m, n] * a[r - n +1]
        }
        y[m] <- y[m] %% b
      }
      for (m in 1:r) {
        P[k - no +1, i] <- P[k - no +1, i] + bpwrs[m] * y[m]
        y[m] <- 0
      }
    }
  }
  
  return(P)
}
simulate_paths_rw <- function(S0, sigma, r, T, k, Z)  {
  dt <- T / k
  dt_vec <- rep(dt, k)
  t_vec <- cumsum(dt_vec)
  W <- matrix(0, nrow = nrow(Z), ncol = k)
  W[, 1] <- sqrt(dt_vec[1]) * Z[, 1]
  for (j in 2:k) {
    W[, j] <- W[, j - 1] + sqrt(dt_vec[j]) * Z[, j]
  }
  X <- (r - 0.5 * sigma^2) * t_vec + sigma * W
  return(S0 * exp(X))
}
simulate_paths_bb <- function(S0, sigma, r, T, k, Z) {
  n <- nrow(Z)
  t <- seq(T / k, T, length.out = k)
  W_T <- rnorm(n, 0, sqrt(T))
  W <- matrix(0, n, k)
  for (i in 1:k) {
    mean_cond <- (t[i] / T) * W_T
    var_cond <- t[i] * (1 - t[i] / T)
    W[, i] <- mean_cond + sqrt(var_cond) * Z[, i]
  }
  drift <- (r - 0.5 * sigma^2) * t
  S <- S0 * exp(matrix(drift, n, k, byrow = TRUE) + sigma * W)
  return(S)
}
simulate_paths_pca <- function(S0, sigma, r, T, k, Z) {
  n <- nrow(Z)
  time_grid <- seq(T / k, T, length.out = k)
  cov_W <- outer(time_grid, time_grid, FUN = pmin)
  eig <- eigen(cov_W, symmetric = TRUE)
  Q <- eig$vectors
  L_sqrt <- diag(sqrt(eig$values))
  W <- Z %*% L_sqrt %*% t(Q)
  drift <- outer((r - 0.5 * sigma^2) * time_grid, rep(1, n))
  diffusion <- sigma * t(W)
  S <- S0 * exp(drift + diffusion)
  return(t(S))
} 
S0 <- 100; r <- 0.09; T <- 60/365; k_total <- 120; k_future <- 60; n <- 10000; Ks <- c(90,95,100,105,110); sigmas <- c(0.2,0.3); b <- 127; past_prices <- rep(S0,60)
results <- data.frame(
  Sigma = numeric(),
  K = numeric(),
  Method = character(),
  Price = numeric(),
  stringsAsFactors = FALSE
)
for (sigma in sigmas) {
  cat("\n--- Sigma:", sigma, "---\n")
  faure_points <- FAUREPTS(1, n, k_future, b)
  Z_faure <- qnorm(faure_points)
  for (K in Ks) {
    cat("K:", K, "\n")
    paths_rw <- simulate_paths_rw(S0, sigma, r, T, k_future, Z_faure)
    avg_rw <- rowMeans(cbind(matrix(past_prices, n, 60, byrow = TRUE), paths_rw))
    payoff_rw <- pmax(avg_rw - K, 0)
    price_rw <- exp(-r * T) * mean(payoff_rw)
    results <- rbind(results, data.frame(Sigma = sigma, K = K, Method = "RW", Price = price_rw))
    paths_bb <- simulate_paths_bb(S0, sigma, r, T, k_future, Z_faure)
    avg_bb <- rowMeans(cbind(matrix(past_prices, n, 60, byrow = TRUE), paths_bb))
    payoff_bb <- pmax(avg_bb - K, 0)
    price_bb <- exp(-r * T) * mean(payoff_bb)
    results <- rbind(results, data.frame(Sigma = sigma, K = K, Method = "BB", Price = price_bb))
    
    # PCA
    paths_pca <- simulate_paths_pca(S0, sigma, r, T, k_future, Z_faure)
    avg_pca <- rowMeans(cbind(matrix(past_prices, n, 60, byrow = TRUE), paths_pca))
    payoff_pca <- pmax(avg_pca - K, 0)
    price_pca <- exp(-r * T) * mean(payoff_pca)
    results <- rbind(results, data.frame(Sigma = sigma, K = K, Method = "PCA", Price = price_pca))
  }
}
options(scipen = 999) 
results$Price <- round(results$Price, 4)  
print(results)


# Figure: Evolution of the estimated price of a fixed-strike, backward-start, discrete-time
# arithmetic Asian European call option for K = 90; r = 0.09; T = 60/365; S0 = 100;
# sigma = 0.2; n = 10,000; k = 120, under MC, AV, CV, LHS, and QMC (Faure sequence),
# using PCA.

# Figure: Log-log convergence of RMSE versus the number of simulations for MC, AV, CV,
# LHS, and QMC (Faure sequence), using PCA.

S0 <- 100; r <- 0.09; T <- 60/365
k_total <- 120; k_future <- 60
Ks <-90
sigmas <- 0.2
past_prices <- rep(S0, 60)
n_vec <- seq(100, 100000, by = 100)
results <- data.frame(Sigma = numeric(), K = numeric(), Method = character(),
                      Technique = character(), n = integer(), Price = numeric())
simulate_paths_rw <- function(S0, sigma, Z) {
  dt <- T / k_future
  t_vec <- seq(dt, T, dt)
  W <- matrix(0, nrow(Z), k_future)
  W[,1] <- sqrt(dt) * Z[,1]
  for (j in 2:k_future) W[,j] <- W[,j-1] + sqrt(dt) * Z[,j]
  S0 * exp((r - 0.5 * sigma^2) * t_vec + sigma * W)
}
simulate_paths_bb <- function(S0, sigma, Z) {
  t <- seq(T / k_future, T, length.out = k_future)
  W_T <- rnorm(nrow(Z), 0, sqrt(T))
  W <- matrix(0, nrow(Z), k_future)
  for (i in 1:k_future) {
    mean_cond <- (t[i]/T) * W_T
    var_cond <- t[i] * (1 - t[i]/T)
    W[,i] <- mean_cond + sqrt(var_cond) * Z[,i]
  }
  S0 * exp((r - 0.5 * sigma^2) * t + sigma * W)
}
simulate_paths_pca <- function(S0, sigma, Z) {
  time_grid <- seq(T / k_future, T, length.out = k_future)
  cov_W <- outer(time_grid, time_grid, pmin)
  eig <- eigen(cov_W, symmetric = TRUE)
  Q <- eig$vectors
  L_sqrt <- diag(sqrt(eig$values))
  W <- Z %*% L_sqrt %*% t(Q)
  t(S0 * exp(outer((r - 0.5 * sigma^2) * time_grid, rep(1, nrow(Z))) + sigma * t(W)))
}
simulate_MC <- function(S0, sigma, method, K, n) {
  Z <- matrix(rnorm(n * k_future), n, k_future)
  paths <- switch(method, BB = simulate_paths_bb(S0, sigma, Z),
                  PCA = simulate_paths_pca(S0, sigma, Z),
                  RW = simulate_paths_rw(S0, sigma, Z),
                  stop("Método inválido"))
  A <- rowMeans(cbind(matrix(past_prices, n, 60, byrow=TRUE), paths))
  mean(exp(-r * T) * pmax(A - K, 0))
}
simulate_VA <- function(S0, sigma, method, K, n) {
  Z_half <- matrix(rnorm((n/2) * k_future), n/2, k_future)
  Z <- rbind(Z_half, -Z_half)
  paths <- switch(method, BB = simulate_paths_bb(S0, sigma, Z),
                  PCA = simulate_paths_pca(S0, sigma, Z),
                  RW = simulate_paths_rw(S0, sigma, Z),
                  stop("Método inválido"))
  A <- rowMeans(cbind(matrix(past_prices, n, 60, byrow=TRUE), paths))
  mean(exp(-r * T) * pmax(A - K, 0))
}
geom_asian_price <- function(S0, sigma, K) {
  sigma_g <- sigma * sqrt((k_total +1)*(2*k_total +1)/(6*k_total^2))
  mu_g <- (r -0.5*sigma^2)*(k_total +1)/(2*k_total) +0.5*sigma_g^2
  d1 <- (log(S0/K) + (mu_g +0.5*sigma_g^2)*T)/(sigma_g*sqrt(T))
  d2 <- d1 - sigma_g*sqrt(T)
  exp(-r*T)*(S0*exp(mu_g*T)*pnorm(d1) - K*pnorm(d2))
}
simulate_VC <- function(S0, sigma, method, K, n) {
  Z <- matrix(rnorm(n * k_future), n, k_future)
  paths <- switch(method, BB = simulate_paths_bb(S0, sigma, Z),
                  PCA = simulate_paths_pca(S0, sigma, Z),
                  RW = simulate_paths_rw(S0, sigma, Z),
                  stop("Método inválido"))
  A <- rowMeans(cbind(matrix(past_prices, n, 60, byrow=TRUE), paths))
  G <- exp(rowMeans(log(cbind(matrix(past_prices, n, 60, byrow=TRUE), paths))))
  payoff_arith <- exp(-r * T) * pmax(A - K, 0)
  payoff_geom <- exp(-r * T) * pmax(G - K, 0)
  P_G <- geom_asian_price(S0, sigma, K)
  mean(payoff_arith + (P_G - payoff_geom))
}
generate_lhs <- function(n, d) {
  U <- matrix(runif(n * d), n, d)
  lhs <- matrix(0, n, d)
  for (j in 1:d) {
    perm <- sample(1:n)
    lhs[,j] <- (perm - 1 + U[,j]) / n
  }
  lhs
}
simulate_LHS <- function(S0, sigma, method, K, n) {
  U <- generate_lhs(n, k_future)
  Z <- qnorm(U)
  paths <- switch(method, BB = simulate_paths_bb(S0, sigma, Z),
                  PCA = simulate_paths_pca(S0, sigma, Z),
                  RW = simulate_paths_rw(S0, sigma, Z),
                  stop("Método inválido"))
  A <- rowMeans(cbind(matrix(past_prices, n, 60, byrow=TRUE), paths))
  mean(exp(-r * T) * pmax(A - K, 0))
}
set.seed(123)
methods <- c("RW", "BB", "PCA")
for (n in n_vec) {
  cat("\n--- Simulaciones n =", n, "---\n")
  for (sigma in sigmas) {
    for (K in Ks) {
      for (method in methods) {
        mc  <- simulate_MC(S0, sigma, method, K, n)
        va  <- simulate_VA(S0, sigma, method, K, n)
        vc  <- simulate_VC(S0, sigma, method, K, n)
        lhs <- simulate_LHS(S0, sigma, method, K, n)
        results <- rbind(results,
                         data.frame(Sigma=sigma, K=K, Method=method, Technique="MC",   n=n, Price=mc),
                         data.frame(Sigma=sigma, K=K, Method=method, Technique="VA",   n=n, Price=va),
                         data.frame(Sigma=sigma, K=K, Method=method, Technique="VC",   n=n, Price=vc),
                         data.frame(Sigma=sigma, K=K, Method=method, Technique="LHS",  n=n, Price=lhs))
      }
    }
  }
}
options(scipen=999)
results$Price <- round(results$Price, 4)
print(results)
library(ggplot2)
ggplot(results, aes(x = n, y = Price, color = Technique)) +
  geom_line(size = 1) +
  facet_wrap(~ Method) +
  labs(title = "Evolución del precio estimado para K=90, sigma=0.2",
       x = "Número de simulaciones (n)",
       y = "Precio estimado",
       color = "Técnica") +
  geom_hline(yintercept = 10.22, linetype = "dashed", color = "black") +  # valor real
  theme_minimal()
if (method == "PCA") {
  results <- rbind(results,
                   data.frame(Sigma = sigma, K = K, Method = method, Technique = "MC",   n = n, Price = mc),
                   data.frame(Sigma = sigma, K = K, Method = method, Technique = "VA",   n = n, Price = va),
                   data.frame(Sigma = sigma, K = K, Method = method, Technique = "VC",   n = n, Price = vc),
                   data.frame(Sigma = sigma, K = K, Method = method, Technique = "LHS",  n = n, Price = lhs))
}
simulate_paths_pca <- function(S0, sigma, r, T, k, Z) {
  n <- nrow(Z)
  time_grid <- seq(T / k, T, length.out = k)
  cov_W <- outer(time_grid, time_grid, pmin)
  eig <- eigen(cov_W, symmetric = TRUE)
  Q <- eig$vectors
  L_sqrt <- diag(sqrt(eig$values))
  W <- Z %*% L_sqrt %*% t(Q)
  drift <- outer((r - 0.5 * sigma^2) * time_grid, rep(1, n))
  t(S0 * exp(drift + sigma * t(W))) 
}
B_ARY <- function(k, b) { if (k > 0) { jmax <- floor(log(k) / log(b))
a <- rep(0, jmax + 1); q <- floor(b^jmax)
for (j in 1:(jmax + 1)) { a[j] <- floor(k / q); k <- k - q * a[j]; q <- q / b }
return(a) } else return(0) }
NEXTB_ARY <- function(ain, b) { m <- length(ain); aout <- ain; carry <- TRUE
for (i in m:1) { if (carry) { if (ain[i] == b - 1) { aout[i] <- 0 } else { aout[i] <- ain[i] + 1; carry <- FALSE }
} else { aout[i] <- ain[i] } }
if (carry) aout <- c(1, aout); return(aout) }
FAUREMAT <- function(r, i) { C <- matrix(0, r, r); C[1,1] <- 1
if (r >= 2) { for (m in 2:r) { C[m,m] <- 1; C[1,m] <- i * C[1,m-1] }
  if (r >= 3) { for (n in 3:r) { for (m in 2:(n-1)) { C[m,n] <- C[m-1,n-1] + i*C[m,n-1] } } } }
return(C) }
FAUREPTS <- function(no, npts, d, b) {
  nmax <- no + npts -1; rmax <- 1 + floor(log(nmax)/log(b))
  P <- matrix(0, npts, d); y <- rep(0, rmax)
  r <- 1 + floor(log(max(1, no -1)) / log(b)); qnext <- b; a <- B_ARY(no -1, b)
  C_list <- list(); for (i in 1:(d -1)) C_list[[i]] <- FAUREMAT(rmax, i)
  bpwrs <- b^(-(1:rmax))
  for (k in no:nmax) {
    a <- NEXTB_ARY(a, b); if (k == qnext) { r <- r +1; qnext <- b * qnext }
    for (j in 1:r) P[k-no+1,1] <- P[k-no+1,1] + bpwrs[j]*a[r-j+1]
    for (i in 2:d) {
      C <- C_list[[i-1]]; for (m in 1:r) { for (n in 1:r) y[m] <- y[m] + C[m,n]*a[r-n+1]; y[m] <- y[m] %% b }
      for (m in 1:r) { P[k-no+1,i] <- P[k-no+1,i] + bpwrs[m]*y[m]; y[m] <- 0 }
    }
  }
  return(P)
}
faure_results <- data.frame()
for (n in n_vec) {
  faure_points <- FAUREPTS(1, n, k_future, 61)
  Z_faure <- qnorm(faure_points)
  paths_pca <- simulate_paths_pca(S0, sigma_fixed, r, T, k_future, Z_faure)
  avg_pca <- rowMeans(cbind(matrix(past_prices, n, 60, byrow = TRUE), paths_pca))
  price_pca <- exp(-r * T) * mean(pmax(avg_pca - K_fixed, 0))
  faure_results <- rbind(faure_results,
                         data.frame(Sigma = sigma_fixed, K = K_fixed,
                                    Method = "PCA", Technique = "Faure",
                                    n = n, Price = price_pca))
}
library(dplyr)
all_results <- rbind(results, faure_results)
pca_results <- all_results %>% filter(Method == "PCA")
ggplot(pca_results, aes(x = n, y = Price, color = Technique)) +
  geom_line(size = 0.2) +
  labs(title = paste0("Evolución del precio estimado con PCA para K=", K_fixed, ", sigma=", sigma_fixed),
       x = "Número de simulaciones (n)",
       y = "Precio estimado",
       color = "Técnica") +
  geom_hline(yintercept = 10.22, linetype = "dashed", color = "black") +
  theme_minimal()
library(dplyr)
library(ggplot2)
valor_teorico <- 10.22
pca_results <- all_results %>% filter(Method == "PCA")
summary_rmse <- pca_results %>%
  group_by(Technique, n) %>%
  summarise(mean_price = mean(Price),
            rmse = sqrt(mean((Price - valor_teorico)^2)),
            bias = mean_price - valor_teorico)
ggplot(summary_rmse, aes(x = n, y = rmse, color = Technique)) +
  geom_line(size = 0.1) +
  scale_x_log10() +
  scale_y_log10() +
  labs(title = "Convergencia en escala log-log (RMSE vs. número de simulaciones)",
       x = "Número de simulaciones (log)",
       y = "RMSE (log)",
       color = "Técnica") +
  theme_minimal()