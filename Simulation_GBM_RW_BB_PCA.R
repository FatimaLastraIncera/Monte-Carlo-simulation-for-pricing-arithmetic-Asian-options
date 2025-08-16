
# RW
simulate_random_walk <- function(n, Tmax = 1, mu = 0, sigma = 1, X0 = 0) {
  dt <- Tmax / n
  t <- seq(0, Tmax, length.out = n + 1)
  Z <- rnorm(n)
  increments <- mu * dt + sigma * sqrt(dt) * Z
  X <- c(X0, X0 + cumsum(increments))
  return(data.frame(t = t, X = X))
}
Tmax <- 1; n <- 100; nsim <- 100; mu <- 0; sigma <- 1; X0 <- 0
set.seed(123)
trayectorias <- lapply(1:nsim, function(i) simulate_random_walk(n, Tmax, mu, sigma, X0))
X_finales <- sapply(trayectorias, function(df) tail(df$X, 1))
H <- hist(X_finales, plot = FALSE)
layout(matrix(c(1, 2), nrow = 1), widths = c(4, 1.8))  
ylim_total <- range(sapply(trayectorias, function(df) df$X))
plot(trayectorias[[1]]$t, trayectorias[[1]]$X, type = "n",
     ylim = ylim_total, xlab = "t", ylab = expression(X[t]),
     main = paste(nsim, "trayectorias del paseo aleatorio"))
colores <- rainbow(nsim)
for (i in 1:nsim) {
  lines(trayectorias[[i]]$t, trayectorias[[i]]$X, col = colores[i], lwd = 2)
}
abline(h = 0, col = "black", lty = 2)
for (i in 1:nsim) {
  points(0.999, trayectorias[[i]]$X[n + 1], pch = 1, lwd = 2.5, col = colores[i])
}
par(mar = c(2, 2, 2, 2))
x <- seq(-2, 2, length = 100); px <- dnorm(x, mean = 0, sd = sqrt(Tmax))
plot(NULL, xlab = "", ylab = "", xlim = c(0, max(H$density, px)),
     ylim = c(min(H$breaks), max(H$breaks)), axes = FALSE,
     main = "Distribución")
rect(0, H$breaks[-length(H$breaks)], H$density,
     H$breaks[-1],
     col = gray.colors(length(H$density), alpha = 0.8), border = NA)
lines(px, x, lty = 1, col = "black", lwd = 2.5)

# discrete BB
simulate_bridge <- function(times, x0 = 0, xT = 0) {
  n <- length(times)
  bridge <- rep(NA, n)
  bridge[1] <- x0
  bridge[n] <- xT
  known_times <- c(1, n)
  while (any(is.na(bridge))) {
    new_known <- c()
    for (i in 1:(length(known_times) - 1)) {
      left <- known_times[i]
      right <- known_times[i + 1]
      if (right - left > 1) {
        mid <- floor((left + right) / 2)
        s <- times[mid]
        si <- times[left]
        sip1 <- times[right]
        mean_s <- ((sip1 - s) * bridge[left] + (s - si) * bridge[right]) / (sip1 - si)
        sd_s <- sqrt((s - si) * (sip1 - s) / (sip1 - si))
        bridge[mid] <- rnorm(1, mean = mean_s, sd = sd_s)
        new_known <- c(new_known, mid)
      }
    }
    known_times <- sort(c(known_times, new_known))
  }
  return(bridge)
}
Tmax <- 1; N <- 128; times <- seq(0, Tmax, length.out = N + 1); nsim <- 100                  
set.seed(123)                
matriz_puentes <- matrix(NA, nrow = nsim, ncol = N + 1)
for (i in 1:nsim) {
  matriz_puentes[i, ] <- simulate_bridge(times)
}
plot(times, matriz_puentes[1, ], type = "n",
     ylim = range(matriz_puentes),
     xlab = "", ylab = "",
     main = paste(nsim, "trayectorias discretas del puente browniano"))
for (i in 1:nsim) {
  lines(times, matriz_puentes[i, ], col = rainbow(nsim)[i], lwd = 2)
}
abline(h = 0, col = "black", lty = 2)
points(c(0, 1), c(0, 0), pch = 19, col = "red") 

# continuous BB
simulate_brownian_bridge_LC <- function(n_terms = 7, n_points = 1000) {
  t <- seq(0, 1, length.out = n_points)
  W <- rep(0, n_points)
  Z1 <- rnorm(1)
  W <- W + Z1 * t  
  for (n in 0:(n_terms - 1)) {
    for (j in 1:(2^n)) {
      a <- (j - 1) / (2^n)
      b <- (j - 0.5) / (2^n)
      c <- j / (2^n)
      F_m <- rep(0, length(t))
      in_left <- which(t >= a & t < b)
      in_right <- which(t >= b & t < c)
      F_m[in_left] <- 2^(-n / 2) * (t[in_left] - a)
      F_m[in_right] <- 2^(-n / 2) * (c - t[in_right])
      Zi <- rnorm(1)
      W <- W + Zi * F_m
    }
  } 
  B <- W - t * W[length(W)]  
  return(data.frame(t = t, B = B))
}
set.seed(123)
n_sim <- 100
trayectorias <- lapply(1:n_sim, function(i) simulate_brownian_bridge_LC(n_terms = 7))
par(mar = c(6, 0, 5, 0)) 
ylim_total <- range(sapply(trayectorias, function(df) df$B))
plot(trayectorias[[1]]$t, trayectorias[[1]]$B, type = "n",
     ylim = ylim_total, xlab = "", ylab = "",
     main = paste(n_sim, "trayectorias continuas del puente browniano"))
for (i in 1:n_sim) {
  lines(trayectorias[[i]]$t, trayectorias[[i]]$B, col = rainbow(n_sim)[i], lwd = 1)
}
abline(h = 0, col = "black", lty = 2)


# discrete PCA
simulate_brownian_PCA <- function(n, Tmax = 1, k = NULL) {
  dt <- Tmax / n
  t <- seq(dt, Tmax, by = dt)
  C <- outer(t, t, FUN = pmin)
  eig <- eigen(C, symmetric = TRUE)
  lambda <- eig$values
  V <- eig$vectors
  if (!is.null(k)) {
    lambda <- lambda[1:k]
    V <- V[, 1:k]
  }
  A <- V %*% diag(sqrt(lambda))
  Z <- rnorm(length(lambda))
  W <- A %*% Z
  return(data.frame(t = t, W = as.vector(W)))
}
Tmax <- 1; n <- 128; nsim <- 100
set.seed(123)
trayectorias <- lapply(1:nsim, function(i) simulate_brownian_PCA(n, Tmax))
valores_finales <- sapply(trayectorias, function(df) tail(df$W, 1))
H <- hist(valores_finales, plot = FALSE)
layout(matrix(c(1, 2), nrow = 1), widths = c(4, 1.8)) 
par(mar = c(6, 4, 5, 0)) 
ylim_total <- range(sapply(trayectorias, function(df) df$W))
plot(trayectorias[[1]]$t, trayectorias[[1]]$W, type = "n",
     ylim = ylim_total,
     main = paste(nsim, "trayectorias discretas del movimiento browniano con PCA"),
     xlab = "", ylab = "")
for (i in 1:nsim) {
  lines(trayectorias[[i]]$t, trayectorias[[i]]$W, col = colores[i], lwd = 2)
  points(tail(trayectorias[[i]]$t, 1),
         tail(trayectorias[[i]]$W, 1),
         pch = 16, col = colores[i], cex = 0.6)
}
abline(h = 0, col = "black", lty = 2)
par(mar = c(5, 2, 4, 2))
x <- seq(min(valores_finales), max(valores_finales), length = 100)
px <- dnorm(x, mean = 0, sd = sqrt(Tmax))
plot(NULL, xlab = "", ylab = "", xlim = c(0, max(H$density, px)),
     ylim = c(min(H$breaks), max(H$breaks)), axes = FALSE,
     main = "Distribución")
rect(0, H$breaks[-length(H$breaks)], H$density,
     H$breaks[-1],
     col = gray.colors(length(H$density), alpha = 0.8), border = NA)
lines(px, x, lty = 1, col = "black", lwd = 2)


# continuous PCA
simulate_KL_brownian <- function(n_points = 200, k = 20, Tmax = 1) {
  t <- seq(0, Tmax, length.out = n_points)    # Puntos de tiempo
  psi_matrix <- matrix(0, nrow = k, ncol = n_points)
  lambda <- numeric(k)
  for (i in 1:k) {
    lambda[i] <- 1 / (((i - 0.5) * pi)^2)
    psi_matrix[i, ] <- sqrt(2) * sin((i - 0.5) * pi * t)
  }
  list(t = t, lambda = lambda, psi = psi_matrix)
}
n_points <- 200; k <- 20; nsim <- 100
set.seed(123)
kl <- simulate_KL_brownian(n_points, k)
t <- kl$t
lambda <- kl$lambda
psi <- kl$psi
trayectorias <- matrix(0, nrow = nsim, ncol = n_points)
for (sim in 1:nsim) {
  Z <- rnorm(k)
  for (i in 1:k) {
    trayectorias[sim, ] <- trayectorias[sim, ] + sqrt(lambda[i]) * psi[i, ] * Z[i]
  }
}
valores_finales <- trayectorias[, n_points]
H <- hist(valores_finales, plot = FALSE)
layout(matrix(c(1, 2), nrow = 1), widths = c(4, 1.8))
colores <- rainbow(nsim)
par(mar = c(5, 5, 4, 1))
matplot(t, t(trayectorias), type = "n", xlab = "", ylab = "",
        main = paste(nsim, "trayectorias continuas del movimiento browniano con PCA"),
        ylim = range(trayectorias))
for (i in 1:nsim) {
  lines(t, trayectorias[i, ], col = colores[i], lwd = 2)
  points(tail(t, 1), trayectorias[i, n_points], pch = 16, col = colores[i], cex = 0.6)
}
abline(h = 0, col = "black", lty = 2)
par(mar = c(4, 2, 3, 2))
x <- seq(min(valores_finales), max(valores_finales), length = 100)
px <- dnorm(x, mean = 0, sd = sqrt(1))  # Varianza = T = 1
plot(NULL, xlab = "", ylab = "", xlim = c(0, max(H$density, px)),
     ylim = c(min(H$breaks), max(H$breaks)), axes = FALSE,
     main = "Distribución")
rect(0, H$breaks[-length(H$breaks)], H$density,
     H$breaks[-1], col = gray.colors(length(H$density), alpha = 0.8), border = NA)
lines(px, x, col = "black", lwd = 2)
