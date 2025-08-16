
Box_muller <- function(u_vals) {
  u1 <- u_vals[1:500]
  u2 <- u_vals[501:1000] 
  r <- sqrt(-2 * log(u1))
  theta <- 2 * pi * u2
  z1 <- r * cos(theta)
  z2 <- r * sin(theta)
  return(c(z1, z2)) 
}
phi <- function(x) dnorm(x); Phi <- function(x) pnorm(x)
Newton <- function(u, tol = 1e-8) {
  c <- log(sqrt(2 * pi))
  x0 <- ifelse(u >= 0.5,
               sqrt(-1.6 * log(1.0004 - (1 - 2 * u)^2)),
               -sqrt(-1.6 * log(1.0004 - (1 - 2 * u)^2)))
  x <- x0
  x <- x + (u - pnorm(x)) * exp(-0.5 * x^2 + c)
  return(x)
}
BSM <- function(u) {
  if (any(u <= 0 | u >= 1)) stop("u debe estar en (0,1)")
  a0 <- 2.50662823884;  a1 <- -18.61500062529; a2 <- 41.39119773534; a3 <- -25.44106049637
  b0 <- -8.47351093090; b1 <- 23.08336743743;  b2 <- -21.06224101826; b3 <- 3.13082909833
  c0 <- 0.3374754822726147; c1 <- 0.9761690190917186; c2 <- 0.1607979714918209
  c3 <- 0.0276438810333863; c4 <- 0.0038405729373609; c5 <- 0.0003951896511919
  c6 <- 0.0000321767881768; c7 <- 0.0000002888167364; c8 <- 0.0000003960315187
  x <- numeric(length(u))
  for (i in seq_along(u)) {
    y <- u[i] - 0.5
    if (abs(y) < 0.42) {
      r <- y^2
      num <- (((a3 * r + a2) * r + a1) * r + a0)
      den <- ((((b3 * r + b2) * r + b1) * r + b0) * r + 1)
      x[i] <- y * (num / den)
    } else {
      r <- if (y > 0) 1 - u[i] else u[i]
      r <- log(-log(r))
      x_val <- c0 + r * (c1 + r * (c2 + r * (c3 + r * (c4 + r * (c5 + r * (c6 + r * (c7 + r * c8)))))))
      if (y < 0) x_val <- -x_val
      x[i] <- x_val
    }
  }
  return(x)
}
set.seed(123)
u_vals <- runif(1000,min = 1e-6, max = 1 - 1e-6)
x_newton <- sapply(u_vals, Newton)
x_moro <- sapply(u_vals, BSM)
x_box <- Box_muller(u_vals)
plot_hist_and_ecdf <- function(x, method_name) {
  par(mfrow = c(1, 2))
  hist(x, breaks = 30, probability = TRUE,
       main = paste("Histograma -", method_name),
       xlab = "x", col = "lightgray", xlim = c(-4, 4)) 
  curve(dnorm(x), col = "red", lwd = 2, add = TRUE)
  F_emp <- ecdf(x)
  x_vals <- seq(min(x), max(x), length.out = 1000)
  plot(x_vals, F_emp(x_vals), type = "l", lwd = 2, col = "blue",
       main = paste("ECDF vs CDF -", method_name),
       xlab = "x", ylab = "F(x)")
  curve(pnorm(x), col = "red", lwd = 2, add = TRUE)
  legend("topleft", legend = c("ECDF", "N(0,1) CDF"), col = c("blue", "red"), lty = 1)
  par(mfrow = c(1, 1))
}
x_newton <- x_newton[is.finite(x_newton)]
plot_hist_and_ecdf(x_newton, "Newton-Raphson")
plot_hist_and_ecdf(x_moro, "Beasley-Springer-Moro")
plot_hist_and_ecdf(x_box, "Box-Muller")
#Tests
ks.test(x_newton, "pnorm")
ks.test(x_moro, "pnorm")
ks.test(x_box, "pnorm")
shapiro.test(x_newton)
shapiro.test(x_moro)
shapiro.test(x_box)