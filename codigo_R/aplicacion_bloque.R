## =====================================================================
##  Aplicación (Sección 7): probabilidad de que un bloque de duración T
##  (p. ej., una trama OTFS) quede completamente dentro de un outage con
##  histéresis:  p_blk(T) = mu_out * E0[(D - T)^+]   (inversión de Palm).
##
##  Modelos:
##   * OU/CIR (M1): fórmula exacta vía la transformada de Laplace de D
##     (cociente de Kummer, Prop. laplace) e inversión de Gaver-Stehfest.
##   * Jakes (M2): simulación espectral (Young-Beaulieu) + ley límite
##     de desvanecimiento profundo (Teorema bandlimited: D/eps => L).
##
##  Unidades: f_D = 1, potencia por trayectoria 1 (c(0) = 1/2), Omega = P.
##  Solo R base.
## =====================================================================
set.seed(20261206)

fD <- 1; dt <- 1e-3; Nfft <- 2^22
hyst_dB <- 3
cases <- data.frame(P = c(1, 1, 2), rho0_dB = c(-20, -10, -10))
reps <- c(`1` = 6, `2` = 8)
Tgrid <- c(0.005, 0.01, 0.02, 0.05, 0.1, 0.2)      # duración del bloque, en periodos Doppler

## ---------------------------------------------------------------------
## 1. OU/CIR: transformada de Laplace e inversión numérica
## ---------------------------------------------------------------------
## Kummer M(a, b, z) para a >= 0, b > 0, z >= 0: serie de términos positivos (sin cancelación)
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

## calibración C1 (correlación 0.5 igual que Jakes)
tau_half <- uniroot(function(t) besselJ(2 * pi * fD * t, 0) - 0.5, c(1e-6, 0.38))$root
kap <- log(2) / tau_half
cat(sprintf("kappa (C1) = %.4f f_D\n", kap))

## --- Chequeos de la inversión ---
cat("\n== Chequeos de Gaver-Stehfest (OU) ==\n")
for (i in seq_len(nrow(cases))) {
  P <- cases$P[i]; r0 <- 10^(cases$rho0_dB[i] / 10); r1 <- 10^((cases$rho0_dB[i] - hyst_dB) / 10)
  ED <- ED_ou(P, r1, r0, kap)
  ## (a) -d/ds log LT en 0 = E D
  h <- 1e-6 * kap
  ED_lt <- -(log(LT_D(h, P, r1, r0, kap)) - log(LT_D(0, P, r1, r0, kap))) / h
  ## (b) excess en T -> 0 debe tender a E D; (c) estabilidad en N; (d) -d/dT excess = P(D > T)
  T0 <- ED * 1e-3
  ex12 <- excess_ou(ED, P, r1, r0, kap, 12); ex16 <- excess_ou(ED, P, r1, r0, kap, 16)
  sv <- surv_ou(ED, P, r1, r0, kap, 14)
  dd <- -(excess_ou(ED * 1.01, P, r1, r0, kap) - excess_ou(ED * 0.99, P, r1, r0, kap)) / (0.02 * ED)
  eg <- eig_ou(P, r1, r0, kap)
  tt <- 25 / eg$lam[6] * c(1, 1.5)                   # zona de solapamiento Stehfest / espectral
  cat(sprintf("  espectral: sum c_k/lam_k / ED = %.6f ; P(D>t) en t=%s: Stehfest %s | espectral %s\n",
      sum(eg$c / eg$lam) / ED, paste(signif(tt, 3), collapse = ","),
      paste(signif(surv_ou(tt, P, r1, r0, kap), 5), collapse = ","),
      paste(signif(sapply(tt, function(x) sum(eg$c * exp(-eg$lam * x))), 5), collapse = ",")))
  cat(sprintf("P=%d rho0=%d dB: ED=%.6g  ED(LT)=%.6g  excess(T~0)/ED=%.5f  excess(ED) N12/N16=%.5f  P(D>ED): Stehfest=%.5f, -d excess/dT=%.5f\n",
      P, cases$rho0_dB[i], ED, ED_lt, excess_ou(T0, P, r1, r0, kap) / ED, ex12 / ex16, sv, dd))
}

## ---------------------------------------------------------------------
## 2. Ley límite profunda difusiva: kappa D / (P rho0) => T_lambda (BESQ^{2P} de lambda a 1)
##    E e^{-s T} = 0F1(;P; lambda s/2) / 0F1(;P; s/2)
## ---------------------------------------------------------------------
hyp0F1 <- function(b, w) kummerM(1e12, b, w / 1e12)   # 0F1(;b;w) = lim_{a->inf} 1F1(a;b;w/a)  (para chequeo)
hyp0F1 <- function(b, w) {                             # serie directa
  t <- 1; s <- 1; k <- 0
  repeat { t <- t * w / ((b + k) * (k + 1)); s <- s + t; k <- k + 1; if (t < 1e-17 * s) break }
  s
}
cat("\n== Límite profundo difusivo (Prop. besq): P(D > t) exacto vs ley BESQ, rho0 = -30 dB ==\n")
lam <- 10^(-hyst_dB / 10)
for (P in c(1, 2)) {
  r0 <- 1e-3; r1 <- lam * r0; sc <- P * r0 / kap
  xs <- c(0.25, 0.5, 1, 2) * (1 - lam) / (2 * P)         # en unidades de T_lambda (E T = (1-lambda)/2P)
  ex <- surv_ou(xs * sc, P, r1, r0, kap)
  lim <- stehfest(function(s) (1 - hyp0F1(P, lam * s / 2) / hyp0F1(P, s / 2)) / s, xs)
  cat(sprintf("P=%d: exacto %s | limite %s\n", P, paste(round(ex, 4), collapse = " "), paste(round(lim, 4), collapse = " ")))
}

## ---------------------------------------------------------------------
## 3. Jakes: simulación
## ---------------------------------------------------------------------
freq_edges <- function(N, dt) { f <- (0:N - N / 2) / (N * dt); f }
mass_jakes <- function(N, dt, fD) {
  e <- freq_edges(N, dt)
  F <- function(f) 0.5 + asin(pmin(pmax(f / fD, -1), 1)) / pi
  m <- diff(F(e)); m <- c(m[(N / 2 + 1):N], m[1:(N / 2)])   # orden FFT: 0, positivas, negativas
  m
}
mJ <- mass_jakes(Nfft, dt, fD); stopifnot(abs(sum(mJ) - 1) < 1e-9)
gen_gain <- function(mass) {
  N <- length(mass)
  xi <- complex(real = rnorm(N), imaginary = rnorm(N)) / sqrt(2)
  fft(sqrt(mass) * xi)
}
chk <- gen_gain(mJ)
lags <- c(0, 100, 200, 400)
emp <- sapply(lags, function(l) Re(mean(chk[(l + 1):Nfft] * Conj(chk[1:(Nfft - l)]))))
cat("\nCorrelacion Jakes: empirica", round(emp, 3), " teorica", round(besselJ(2 * pi * lags * dt, 0), 3), "\n")
rm(chk)

outage_events <- function(R, g1, g0, dt) {
  lab <- integer(length(R)); lab[R <= g1] <- -1L; lab[R >= g0] <- 1L
  nz <- which(lab != 0L)
  st <- rep(NA_integer_, length(R))
  idx <- findInterval(seq_along(R), nz)
  st[idx > 0] <- lab[nz[idx[idx > 0]]]
  ch <- which(diff(st) != 0) + 1
  ch <- ch[!is.na(st[ch - 1])]
  down <- ch[st[ch] == -1L]; up <- ch[st[ch] == 1L]
  tcross <- function(i, g) (i - 2) * dt + dt * (R[i - 1] - g) / (R[i - 1] - R[i])
  td <- tcross(down, g1); tu <- tcross(up, g0)
  D <- sapply(td, function(t) { u <- tu[tu > t]; if (length(u)) u[1] - t else NA })
  D[!is.na(D)]
}

sim <- list()
for (P in unique(cases$P)) {
  cat("Simulando Jakes, P =", P, "\n")
  nr <- reps[as.character(P)]
  Ds <- setNames(vector("list", 0), character(0))
  for (r in seq_len(nr)) {
    R <- numeric(Nfft)
    for (p in seq_len(P)) R <- R + Mod(gen_gain(mJ))^2
    for (d0 in cases$rho0_dB[cases$P == P]) {
      g0 <- 10^(d0 / 10) * P; g1 <- 10^((d0 - hyst_dB) / 10) * P
      key <- as.character(d0)
      Ds[[key]] <- c(Ds[[key]], outage_events(R, g1, g0, dt))
    }
  }
  for (key in names(Ds)) sim[[paste(P, key)]] <- list(D = Ds[[key]], Ttot = nr * Nfft * dt)
  rm(R); invisible(gc())
}

## ---------------------------------------------------------------------
## 4. Jakes: ley límite profunda (Teorema bandlimited) por Monte Carlo de Q
##    D ~ (sqrt(r1^2 - b^2) + sqrt(r0^2 - b^2)) / |v|,  |v| = s_d chi_{n+1},
##    b = r1 U^{1/(n-1)},  mu_out ~ (s_d/sqrt(2 pi)) |S^{n-1}| r1^{n-1} phi(r1)
## ---------------------------------------------------------------------
sd_J <- pi * fD
deep_jakes <- function(P, r1, r0, M = 2e6) {
  n <- 2 * P; a1 <- sqrt(r1 * P); a0 <- sqrt(r0 * P)
  b <- a1 * runif(M)^(1 / (n - 1))
  v <- sd_J * sqrt(rchisq(M, n + 1))
  D <- (sqrt(a1^2 - b^2) + sqrt(a0^2 - b^2)) / v
  mu <- sd_J / sqrt(2 * pi) * 2 / gamma(P) * a1^(n - 1) * exp(-a1^2)   # c(0)=1/2: phi(x) = pi^{-n/2} e^{-|x|^2}
  list(D = D, mu = mu)
}

## ---------------------------------------------------------------------
## 5. Tablas: P(D > T) y p_blk(T)
## ---------------------------------------------------------------------
out <- list()
for (i in seq_len(nrow(cases))) {
  P <- cases$P[i]; d0 <- cases$rho0_dB[i]
  r0 <- 10^(d0 / 10); r1 <- 10^((d0 - hyst_dB) / 10)
  ED <- ED_ou(P, r1, r0, kap); EU <- EU_ou(P, r1, r0, kap); mu_ou <- 1 / (ED + EU)
  s <- sim[[paste(P, d0)]]; D <- s$D; mu_J <- length(D) / s$Ttot
  dj <- deep_jakes(P, r1, r0); eg <- eig_ou(P, r1, r0, kap)
  for (Tb in Tgrid) {
    ex_sim <- pmax(D - Tb, 0)
    out[[length(out) + 1]] <- data.frame(P = P, rho0_dB = d0, T = Tb,
      surv_OU = surv_hyb(Tb, P, r1, r0, kap, eg),
      surv_J = mean(D > Tb), se_surv_J = sqrt(mean(D > Tb) * (1 - mean(D > Tb)) / length(D)),
      surv_Jdeep = mean(dj$D > Tb),
      pblk_OU = mu_ou * excess_hyb(Tb, P, r1, r0, kap, eg),
      pblk_J = sum(ex_sim) / s$Ttot, se_pblk_J = sd(ex_sim) * sqrt(length(D)) / s$Ttot,
      pblk_Jdeep = dj$mu * mean(pmax(dj$D - Tb, 0)),
      nJ = length(D), muJ = mu_J, muJdeep = dj$mu, muOU = mu_ou)
  }
}
out <- do.call(rbind, out)
cat("\n== P(D > T): OU (C1, exacto) | Jakes simulado (se) | Jakes ley profunda ==\n")
print(format(out[, c("P", "rho0_dB", "T", "surv_OU", "surv_J", "se_surv_J", "surv_Jdeep")], digits = 3), row.names = FALSE)
cat("\n== p_blk(T) = P(bloque [t, t+T] dentro de un outage) ==\n")
print(format(out[, c("P", "rho0_dB", "T", "pblk_OU", "pblk_J", "se_pblk_J", "pblk_Jdeep")], digits = 3), row.names = FALSE)
cat("\n== Tasas de inicio de outage (por periodo Doppler) ==\n")
print(unique(format(out[, c("P", "rho0_dB", "nJ", "muJ", "muJdeep", "muOU")], digits = 4)), row.names = FALSE)
write.csv(out, "aplicacion_bloque.csv", row.names = FALSE)

## ---------------------------------------------------------------------
## 6. Figura
## ---------------------------------------------------------------------
png("aplicacion_bloque.png", width = 1600, height = 600, res = 150)
op <- par(mfrow = c(1, 3), mar = c(4.2, 4.4, 2.5, 1))
Tf <- exp(seq(log(0.003), log(0.3), length.out = 40))
for (i in seq_len(nrow(cases))) {
  P <- cases$P[i]; d0 <- cases$rho0_dB[i]
  r0 <- 10^(d0 / 10); r1 <- 10^((d0 - hyst_dB) / 10)
  ED <- ED_ou(P, r1, r0, kap); mu_ou <- 1 / (ED + EU_ou(P, r1, r0, kap))
  ou <- pmax(mu_ou * excess_hyb(Tf, P, r1, r0, kap, eig_ou(P, r1, r0, kap)), 1e-12)
  dj <- deep_jakes(P, r1, r0, 5e5); jd <- sapply(Tf, function(t) dj$mu * mean(pmax(dj$D - t, 0)))
  o <- out[out$P == P & out$rho0_dB == d0, ]
  plot(Tf, jd, log = "xy", type = "l", lty = 2, lwd = 2, ylim = c(1e-8, 1),
       xlab = "survival time T  (units of 1/f_D)", ylab = "unavailability p_blk(T)",
       main = sprintf("P = %d, rho0 = %d dB, 3 dB hysteresis", P, d0))
  lines(Tf, ou, col = "red", lwd = 2)
  points(o$T, pmax(o$pblk_J, 1e-12), pch = 16)
  if (i == 1) legend("bottomleft", bty = "n", cex = 0.8,
    legend = c("OU/CIR exact (C1)", "Jakes deep-fade law", "Jakes simulation"),
    col = c("red", "black", "black"), lty = c(1, 2, NA), pch = c(NA, NA, 16), lwd = c(2, 2, NA))
}
par(op); invisible(dev.off())
cat("\n"); print(sessionInfo())
