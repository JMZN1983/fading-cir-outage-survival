## =====================================================================
##  Calibración más favorable al modelo markoviano, en el MISMO umbral:
##  kappa elegido para que E[D]_OU = E[D]_Jakes en (rho0, 3 dB de histéresis);
##  luego se compara la probabilidad de violar un survival time / bloque,
##  p_blk(T) = mu_out E0[(D - T)^+], y P(D > T).
##  Entradas Jakes: aplicacion_bloque.csv (misma simulación que la Sección 7).
##  Funciones OU/CIR copiadas literalmente de aplicacion_bloque.R. Solo R base.
## =====================================================================
hyst_dB <- 3
kummerM <- function(a, b, z, tol = 1e-17, kmax = 1e5) {
  t <- 1; s <- 1; k <- 0
  while (k < kmax) {
    t <- t * (a + k) * z / ((b + k) * (k + 1)); s <- s + t; k <- k + 1
    if (t < tol * s && k > a * z) break
  }
  s
}
## E e^{-s D} = M(s/2kappa; P; z1) / M(s/2kappa; P; z0),  z_i = P rho_i
LT_D <- function(s, P, r1, r0, kappa)
  kummerM(s / (2 * kappa), P, P * r1) / kummerM(s / (2 * kappa), P, P * r0)
ED_ou <- function(P, r1, r0, kappa)
  integrate(function(z) exp(log(pgamma(z, P)) + lgamma(P) + z - P * log(z)),
            P * r1, P * r0, rel.tol = 1e-12)$value / (2 * kappa)
EU_ou <- function(P, r1, r0, kappa)
  integrate(function(z) exp(lgamma(P) + pgamma(z, P, lower.tail = FALSE, log.p = TRUE) + z - P * log(z)),
            P * r1, P * r0, rel.tol = 1e-12)$value / (2 * kappa)

## Gaver-Stehfest: f(t) ~ (ln2/t) sum_k V_k F(k ln2 / t)
stehfest_V <- function(N) {
  V <- numeric(N)
  for (k in 1:N) {
    j <- floor((k + 1) / 2):min(k, N / 2)
    V[k] <- (-1)^(k + N / 2) * sum(j^(N / 2) * factorial(2 * j) /
      (factorial(N / 2 - j) * factorial(j) * factorial(j - 1) * factorial(k - j) * factorial(2 * j - k)))
  }
  V
}
stehfest <- function(Fs, t, N = 14) {
  V <- stehfest_V(N); ln2 <- log(2)
  sapply(t, function(tt) ln2 / tt * sum(V * sapply((1:N) * ln2 / tt, Fs)))
}
## Survival P(D > t) and excess E(D - T)^+ for (M1)
surv_ou <- function(t, P, r1, r0, kappa, N = 14)
  stehfest(function(s) (1 - LT_D(s, P, r1, r0, kappa)) / s, t, N)
excess_ou <- function(Tb, P, r1, r0, kappa, N = 14) {
  ED <- ED_ou(P, r1, r0, kappa)
  stehfest(function(s) (LT_D(s, P, r1, r0, kappa) - 1 + s * ED) / s^2, Tb, N)
}

## Expansión espectral (cola): P(D > t) = sum_k c_k exp(-2 kappa q_k t),
##   q_k = k-ésimo cero de q -> M(-q; P; z0),  c_k = M(-q_k; P; z1) / (q_k dM/da(-q_k; P; z0)).
## Gaver-Stehfest en doble precisión no resuelve colas < ~1e-6; para T grande se usa esta expansión.
kummerM_gen <- function(a, b, z) {                   # serie general (a puede ser negativo); z pequeño aquí
  t <- 1; s <- 1; k <- 0; big <- 1
  repeat {
    t <- t * (a + k) * z / ((b + k) * (k + 1)); s <- s + t; k <- k + 1; big <- max(big, abs(s))
    if (k > abs(a) + 5 && abs(t) < 1e-18 * big) break
  }
  s
}
eig_ou <- function(P, r1, r0, kappa, K = 6) {
  z0 <- P * r0; z1 <- P * r1
  f <- function(q) kummerM_gen(-q, P, z0)
  w <- seq(0.05, 120, by = 0.05) / z0                # q z0 hasta 120 (cubre j_{nu,K}^2/4)
  fv <- sapply(w, f); idx <- which(diff(sign(fv)) != 0)[1:K]
  q <- sapply(idx, function(i) uniroot(f, w[c(i, i + 1)], tol = 1e-14 * w[i])$root)
  dM <- sapply(q, function(qq) { h <- 1e-6 * qq
    (kummerM_gen(-qq + h, P, z0) - kummerM_gen(-qq - h, P, z0)) / (2 * h) })
  c <- sapply(q, function(qq) kummerM_gen(-qq, P, z1)) / (q * dM)
  list(lam = 2 * kappa * q, c = c)
}
surv_hyb <- function(t, P, r1, r0, kappa, eg) sapply(t, function(tt)
  if (eg$lam[length(eg$lam)] * tt > 25) sum(eg$c * exp(-eg$lam * tt)) else surv_ou(tt, P, r1, r0, kappa))
excess_hyb <- function(t, P, r1, r0, kappa, eg) sapply(t, function(tt)
  if (eg$lam[length(eg$lam)] * tt > 25) sum(eg$c * exp(-eg$lam * tt) / eg$lam) else excess_ou(tt, P, r1, r0, kappa))

J <- read.csv("aplicacion_bloque.csv")
stopifnot(all(c("P", "rho0_dB", "T", "pblk_J", "surv_J", "muJ") %in% names(J)))
res <- list()
for (key in unique(paste(J$P, J$rho0_dB))) {
  o <- J[paste(J$P, J$rho0_dB) == key, ]; o <- o[order(o$T), ]
  P <- o$P[1]; d0 <- o$rho0_dB[1]; r0 <- 10^(d0 / 10); r1 <- 10^((d0 - hyst_dB) / 10)
  stopifnot(o$surv_J[1] == 1)                         # P(D > T_min) = 1  =>  E(D - T_min)^+ = E D - T_min
  ED_J <- o$pblk_J[1] / o$muJ[1] + o$T[1]
  km <- ED_ou(P, r1, r0, 1) / ED_J                    # kappa que iguala E[D] en este umbral
  ED <- ED_ou(P, r1, r0, km); EU <- EU_ou(P, r1, r0, km); mu <- 1 / (ED + EU)
  eg <- eig_ou(P, r1, r0, km)
  res[[key]] <- data.frame(P = P, rho0_dB = d0, kappa_match = km, ED_J = ED_J, ED_OU = ED,
    T = o$T, T_over_ED = o$T / ED_J,
    surv_OU = surv_hyb(o$T, P, r1, r0, km, eg), surv_J = o$surv_J,
    pblk_OU = mu * excess_hyb(o$T, P, r1, r0, km, eg), pblk_J = o$pblk_J, se_pblk_J = o$se_pblk_J,
    frac_OU = ED / (ED + EU), frac_J = o$muJ[1] * ED_J, mu_OU = mu, mu_J = o$muJ[1])
}
res <- do.call(rbind, res); res$ratio_OU_J <- res$pblk_OU / res$pblk_J
cat("== kappa ajustado a E[D]_Jakes en el mismo umbral (3 dB histéresis) ==\n")
print(unique(format(res[, c("P", "rho0_dB", "kappa_match", "ED_J", "ED_OU", "frac_OU", "frac_J", "mu_OU", "mu_J")], digits = 4)), row.names = FALSE)
cat("\n== p_blk(T): OU calibrado al mismo umbral vs Jakes simulado ==\n")
print(format(res[, c("P", "rho0_dB", "T", "T_over_ED", "surv_OU", "surv_J", "pblk_OU", "pblk_J", "se_pblk_J", "ratio_OU_J")], digits = 3), row.names = FALSE)
write.csv(res, "calib_mismo_umbral.csv", row.names = FALSE)
cat("\n"); print(sessionInfo())

## ---------------------------------------------------------------------
## Calibración cruzada: kappa ajustado a -10 dB usado a -20 dB (P = 1)
## ---------------------------------------------------------------------
k10 <- res$kappa_match[res$P == 1 & res$rho0_dB == -10][1]
o <- res[res$P == 1 & res$rho0_dB == -20, ]
r0 <- 10^(-20 / 10); r1 <- 10^((-20 - hyst_dB) / 10)
ED <- ED_ou(1, r1, r0, k10); mu <- 1 / (ED + EU_ou(1, r1, r0, k10)); eg <- eig_ou(1, r1, r0, k10)
cross <- data.frame(T = o$T, pblk_OU_k10 = mu * excess_hyb(o$T, 1, r1, r0, k10, eg), pblk_J = o$pblk_J)
cross$ratio <- cross$pblk_OU_k10 / cross$pblk_J
cat(sprintf("\n== kappa(-10 dB) = %.4f usado a -20 dB: E[D]_OU = %.4g vs E[D]_J = %.4g (ratio %.3f) ==\n",
    k10, ED, o$ED_J[1], ED / o$ED_J[1]))
print(format(cross, digits = 3), row.names = FALSE)
write.csv(cross, "calib_cruzada.csv", row.names = FALSE)
