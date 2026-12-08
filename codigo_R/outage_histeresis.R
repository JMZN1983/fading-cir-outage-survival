## =====================================================================
##  Duración de outage con histéresis para potencia CIR / BESQ(2P)
##  Verificación numérica del Teorema 4 (E[D]), Teorema 5 (E[U]),
##  Proposición 6 (Laplace) y Corolarios 7-8 de outage_histeresis.tex
##
##  Modelo: P trayectorias, cada cuadratura OU  dX = -kappa X dt + sigma dW.
##  Potencia R = sum_p (X_p^2 + Y_p^2) ~ CIR(kappa' = 2 kappa,
##  theta = P sigma^2 / kappa, eta = 2 sigma), dimensión delta = 2P.
##
##  Solo R base (stats, graphics); no se requieren paquetes adicionales.
## =====================================================================

set.seed(20261201)

## ---------------------------------------------------------------------
## 0. Parámetros
## ---------------------------------------------------------------------
kappa  <- 1.0      # tasa de reversión de cada cuadratura (1/tiempo de coherencia)
sigma2 <- 0.5      # sigma^2 de cada cuadratura
rho0   <- 0.2      # umbral de salida del outage (normalizado por Omega)
rho1   <- 0.1      # umbral de entrada al outage (histéresis): rho1 < rho0
P_vals <- c(1, 2, 4)

cir_par <- function(P) {
  stopifnot(P >= 1, kappa > 0, sigma2 > 0)
  list(kp = 2 * kappa, theta = P * sigma2 / kappa, eta = 2 * sqrt(sigma2),
       a = kappa / sigma2, P = P, Omega = P * sigma2 / kappa)
}

## ---------------------------------------------------------------------
## 1. Fórmulas analíticas
## ---------------------------------------------------------------------
## s(y) M(y) y s(y) (M(inf) - M(y)) en la variable z = a*y; integrando de (eq:ED), (eq:EU)
ED_exact <- function(P, g1, g0) {
  cp <- cir_par(P); z1 <- cp$a * g1; z0 <- cp$a * g0
  stopifnot(0 < z1, z1 < z0)
  f <- function(z) exp(lgamma(P) + log(pgamma(z, P)) + z - P * log(z))
  integrate(f, z1, z0, rel.tol = 1e-12)$value / (2 * kappa)
}
EU_exact <- function(P, g1, g0) {
  cp <- cir_par(P); z1 <- cp$a * g1; z0 <- cp$a * g0
  f <- function(z) exp(lgamma(P) + pgamma(z, P, lower.tail = FALSE, log.p = TRUE) + z - P * log(z))
  integrate(f, z1, z0, rel.tol = 1e-12)$value / (2 * kappa)
}
ED_series <- function(P, g1, g0, K = 200) {    # solo P entero, ec. (eq:EDserie)
  stopifnot(P == round(P))
  cp <- cir_par(P); z1 <- cp$a * g1; z0 <- cp$a * g0
  k <- P:(P + K); j <- k - P + 1
  terms <- exp(j * log(z0) - lfactorial(k)) / j - exp(j * log(z1) - lfactorial(k)) / j
  factorial(P - 1) / (2 * kappa) * sum(terms)
}
## Kummer 1F1(a;b;z) por serie (z moderado; suficiente aquí)
kummer <- function(a, b, z, tol = 1e-15, nmax = 5000) {
  term <- 1; s <- 1
  for (n in 0:nmax) {
    term <- term * (a + n) / (b + n) * z / (n + 1); s <- s + term
    if (abs(term) < tol * abs(s)) break
  }
  s
}
laplace_D <- function(lambda, P, g1, g0) {
  cp <- cir_par(P)
  kummer(lambda / (2 * kappa), P, cp$a * g1) / kummer(lambda / (2 * kappa), P, cp$a * g0)
}

## ---------------------------------------------------------------------
## 2. Simuladores del primer paso T_{g0} desde g1 (monitoreo en malla dt)
##    Las tres versiones devuelven tiempos de primer paso observados en la malla.
##    'shift' aplica la corrección de continuidad de Broadie-Glasserman-Kou:
##    barrera efectiva g0 - 0.5826 * eta * sqrt(g0) * sqrt(dt).
## ---------------------------------------------------------------------
bgk_barrier <- function(cp, g0, dt, shift) {
  if (shift) g0 - 0.5826 * cp$eta * sqrt(g0) * sqrt(dt) else g0
}

## (a) Componentes OU exactas (2P brownianos): NO usa el Teorema 1
fpt_ou <- function(n, P, g1, g0, dt, shift = FALSE, tmax = 50) {
  cp <- cir_par(P); b <- bgk_barrier(cp, g0, dt, shift)
  Z <- matrix(rnorm(n * 2 * P), n, 2 * P)
  Z <- Z * sqrt(g1) / sqrt(rowSums(Z^2))        # cualquier estado con R = g1
  e <- exp(-kappa * dt); sd <- sqrt(sigma2 * (1 - e^2) / (2 * kappa))
  Tt <- rep(NA_real_, n); alive <- seq_len(n); t <- 0
  while (length(alive) > 0 && t < tmax) {
    t <- t + dt
    Z[alive, ] <- Z[alive, , drop = FALSE] * e + sd * rnorm(length(alive) * 2 * P)
    hit <- rowSums(Z[alive, , drop = FALSE]^2) >= b
    Tt[alive[hit]] <- t; alive <- alive[!hit]
  }
  if (length(alive)) warning("trayectorias sin alcanzar g0 antes de tmax: ", length(alive))
  Tt
}

## (b) Transición exacta del CIR (chi-cuadrado no central)
fpt_cir_exact <- function(n, P, g1, g0, dt, shift = FALSE, tmax = 50) {
  cp <- cir_par(P); b <- bgk_barrier(cp, g0, dt, shift)
  ex <- exp(-cp$kp * dt); cc <- cp$eta^2 * (1 - ex) / (4 * cp$kp); delta <- 2 * P
  R <- rep(g1, n); Tt <- rep(NA_real_, n); alive <- seq_len(n); t <- 0
  while (length(alive) > 0 && t < tmax) {
    t <- t + dt
    R[alive] <- cc * rchisq(length(alive), df = delta, ncp = R[alive] * ex / cc)
    hit <- R[alive] >= b
    Tt[alive[hit]] <- t; alive <- alive[!hit]
  }
  Tt
}

## (c) Euler-Maruyama con truncamiento completo (full truncation)
fpt_cir_em <- function(n, P, g1, g0, dt, shift = FALSE, tmax = 50) {
  cp <- cir_par(P); b <- bgk_barrier(cp, g0, dt, shift)
  R <- rep(g1, n); Tt <- rep(NA_real_, n); alive <- seq_len(n); t <- 0
  neg <- 0
  while (length(alive) > 0 && t < tmax) {
    t <- t + dt
    Rp <- pmax(R[alive], 0)
    R[alive] <- R[alive] + cp$kp * (cp$theta - Rp) * dt + cp$eta * sqrt(Rp * dt) * rnorm(length(alive))
    neg <- neg + sum(R[alive] < 0)
    hit <- R[alive] >= b
    Tt[alive[hit]] <- t; alive <- alive[!hit]
  }
  attr(Tt, "neg_steps") <- neg
  Tt
}

summ <- function(x, ref) {
  stopifnot(!anyNA(x))
  m <- mean(x); se <- sd(x) / sqrt(length(x))
  c(mean = m, se = se, bias = m - ref, z = (m - ref) / se)
}

## ---------------------------------------------------------------------
## 3. Resultados analíticos
## ---------------------------------------------------------------------
cat("\n== 3. Analítico ==\n")
tab <- t(sapply(P_vals, function(P) {
  cp <- cir_par(P); g0 <- rho0 * cp$Omega; g1 <- rho1 * cp$Omega
  ED <- ED_exact(P, g1, g0)
  h <- 1e-6   # derivada numérica de la transformada de Laplace en 0
  ED_lap <- -(log(laplace_D(h, P, g1, g0)) - log(laplace_D(0, P, g1, g0))) / h
  c(P = P, ED_integral = ED, ED_serie = ED_series(P, g1, g0), ED_laplace = ED_lap,
    ED_profundo = (rho0 - rho1) / (2 * kappa), EU = EU_exact(P, g1, g0),
    frac_outage = ED / (ED + EU_exact(P, g1, g0)))
}))
print(signif(tab, 6))

cat("\n-- Corolario 7(ii): fracción con histéresis -> F_Gamma(P, P*rho0) --\n")
for (P in c(1, 3)) {
  cp <- cir_par(P); g0 <- 0.3 * cp$Omega
  for (eps in c(1e-1, 1e-2, 1e-3)) {
    g1 <- g0 * (1 - eps); d <- ED_exact(P, g1, g0); u <- EU_exact(P, g1, g0)
    cat(sprintf("P=%d eps=%.0e  frac=%.6f  F_Gamma=%.6f\n", P, eps, d / (d + u),
                pgamma(cp$a * g0, P)))
  }
}

## ---------------------------------------------------------------------
## 4. Monte Carlo: exacto (OU y CIR) frente a Euler-Maruyama, varios dt
## ---------------------------------------------------------------------
cat("\n== 4. Monte Carlo (n trayectorias por celda) ==\n")
n  <- 20000
dts <- c(1e-3, 2.5e-4, 6.25e-5)
res <- list()
for (P in P_vals) {
  cp <- cir_par(P); g0 <- rho0 * cp$Omega; g1 <- rho1 * cp$Omega
  ref <- ED_exact(P, g1, g0)
  for (dt in dts) {
    for (shift in c(FALSE, TRUE)) {
      ou <- summ(fpt_ou(n, P, g1, g0, dt, shift), ref)
      ex <- summ(fpt_cir_exact(n, P, g1, g0, dt, shift), ref)
      emT <- fpt_cir_em(n, P, g1, g0, dt, shift)
      em <- summ(emT, ref)
      res[[length(res) + 1]] <- data.frame(
        P = P, dt = dt, BGK = shift, ref = ref,
        bias_OU = ou["bias"], z_OU = ou["z"],
        bias_exact = ex["bias"], z_exact = ex["z"],
        bias_EM = em["bias"], z_EM = em["z"], EM_neg = attr(emT, "neg_steps"))
    }
  }
}
res <- do.call(rbind, res); rownames(res) <- NULL
print(format(res, digits = 3), row.names = FALSE)

## ---------------------------------------------------------------------
## 5. Diagnóstico del Teorema 1: ley de R_t (OU exacto vs CIR exacto)
## ---------------------------------------------------------------------
cat("\n== 5. KS: R_t desde OU (2P brownianos) vs CIR exacto, t = 0.5 ==\n")
for (P in P_vals) {
  cp <- cir_par(P); t <- 0.5; n2 <- 20000; r0 <- 0.3 * cp$Omega
  Z <- matrix(rnorm(n2 * 2 * P), n2, 2 * P); Z <- Z * sqrt(r0) / sqrt(rowSums(Z^2))
  e <- exp(-kappa * t); Z <- Z * e + sqrt(sigma2 * (1 - e^2) / (2 * kappa)) * rnorm(n2 * 2 * P)
  R_ou <- rowSums(Z^2)
  ex <- exp(-cp$kp * t); cc <- cp$eta^2 * (1 - ex) / (4 * cp$kp)
  R_cir <- cc * rchisq(n2, df = 2 * P, ncp = r0 * ex / cc)
  kt <- suppressWarnings(ks.test(R_ou, R_cir))
  cat(sprintf("P=%d  D=%.4f  p=%.3f\n", P, kt$statistic, kt$p.value))
}

## ---------------------------------------------------------------------
## 6. Figura: sesgo relativo vs sqrt(dt)
## ---------------------------------------------------------------------
png("outage_histeresis_sesgo.png", width = 1600, height = 600, res = 150)
op <- par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.5, 1))
for (P in P_vals) {
  d <- res[res$P == P, ]
  yl <- range(c(d$bias_exact, d$bias_EM, d$bias_OU) / d$ref) * 100
  plot(sqrt(d$dt[!d$BGK]), 100 * d$bias_exact[!d$BGK] / d$ref[1], type = "b", pch = 16,
       ylim = range(0, yl), xlab = expression(sqrt(Delta * t)), ylab = "sesgo relativo de E[D] (%)",
       main = paste0("P = ", P, "  (delta = ", 2 * P, ")"), col = "black")
  lines(sqrt(d$dt[!d$BGK]), 100 * d$bias_EM[!d$BGK] / d$ref[1], type = "b", pch = 17, col = "red")
  lines(sqrt(d$dt[d$BGK]),  100 * d$bias_exact[d$BGK] / d$ref[1], type = "b", pch = 1, lty = 2)
  lines(sqrt(d$dt[d$BGK]),  100 * d$bias_EM[d$BGK] / d$ref[1], type = "b", pch = 2, lty = 2, col = "red")
  abline(h = 0, col = "grey50")
  if (P == P_vals[1]) legend("topleft", bty = "n", cex = 0.8,
    legend = c("CIR exacto", "Euler-Maruyama", "exacto + BGK", "EM + BGK"),
    col = c("black", "red", "black", "red"), pch = c(16, 17, 1, 2), lty = c(1, 1, 2, 2))
}
par(op); invisible(dev.off())

write.csv(res, "outage_histeresis_mc.csv", row.names = FALSE)
cat("\n"); print(sessionInfo())
