## =====================================================================
##  Comparación OU/CIR frente a Jakes (Clarke) para la duración de outage
##  con histéresis y la AFD clásica.  Complementa outage_histeresis.R.
##
##  Unidades: f_D = 1 (tiempo en periodos Doppler); potencia por trayectoria 1,
##  por lo que Omega = E[R] = P.  Umbrales normalizados rho = gamma / Omega.
##
##  Modelos simulados con un MISMO generador espectral (Young-Beaulieu, IDFT):
##    * Jakes:  correlación de cada ganancia  J0(2 pi f_D tau)
##    * Mixto (Feng-Field 2008, fases difusivas):  J0(2 pi f_D tau) * exp(-B|tau|/2)
##  El modelo OU/CIR se evalúa con la fórmula cerrada (Teorema 4), ya validada.
##
##  Solo R base.
## =====================================================================
set.seed(20261205)

fD     <- 1
dt     <- 1e-3          # 1000 muestras por periodo Doppler
Nfft   <- 2^22          # ~4194 periodos Doppler por realización
reps   <- c(`1` = 4, `2` = 3, `4` = 3)   # realizaciones por P (P trayectorias cada una)
B_mix  <- 1.0           # tasa de difusión de fase del modelo mixto (correlación exp(-B tau / 2))
P_vals <- c(1, 2, 4)
rho0_dB <- c(-20, -15, -10, -5, 0)
hyst_dB <- 3            # rho1 = rho0 - 3 dB
min_events <- 50

## ---------------------------------------------------------------------
## 1. Generador espectral: masa del espectro por celda de frecuencia
## ---------------------------------------------------------------------
freq_edges <- function(N, dt) {
  df <- 1 / (N * dt)
  k <- c(0:(N / 2 - 1), -(N / 2):-1)            # orden de fft()
  list(lo = (k - 0.5) * df, hi = (k + 0.5) * df)
}
mass_jakes <- function(e, fD) {                 # CDF del espectro de Jakes: 1/2 + asin(f/fD)/pi
  F <- function(f) 0.5 + asin(pmin(pmax(f / fD, -1), 1)) / pi
  F(e$hi) - F(e$lo)
}
mass_cauchy <- function(e, g) {                 # e^{-2 pi g |tau|}: Cauchy de escala g (Hz)
  F <- function(f) 0.5 + atan(f / g) / pi
  F(e$hi) - F(e$lo)
}
circ_conv <- function(a, b) Re(fft(fft(a) * fft(b), inverse = TRUE)) / length(a)

e  <- freq_edges(Nfft, dt)
mJ <- mass_jakes(e, fD)
mM <- pmax(circ_conv(mJ, mass_cauchy(e, B_mix / (4 * pi))), 0)   # J0 * exp(-B tau/2)
stopifnot(abs(sum(mJ) - 1) < 1e-9, abs(sum(mM) - 1) < 1e-3)
mM <- mM / sum(mM)

gen_gain <- function(mass) {                    # proceso gaussiano complejo circular, E|h|^2 = 1
  N <- length(mass)
  xi <- complex(real = rnorm(N), imaginary = rnorm(N)) / sqrt(2)
  fft(sqrt(mass) * xi)
}

## Comprobación de la correlación generada (Jakes) contra J0
chk <- gen_gain(mJ)
lags <- c(0, 100, 200, 400)                     # tau = 0, 0.1, 0.2, 0.4 periodos
emp <- sapply(lags, function(l) Re(mean(chk[(l + 1):Nfft] * Conj(chk[1:(Nfft - l)]))))
cat("Correlación Jakes: empírica", round(emp, 3), " teórica", round(besselJ(2 * pi * fD * lags * dt, 0), 3), "\n")
rm(chk)

## ---------------------------------------------------------------------
## 2. Extracción de outages con histéresis (tiempos de cruce interpolados)
## ---------------------------------------------------------------------
outage_events <- function(R, g1, g0, dt) {
  lab <- integer(length(R)); lab[R <= g1] <- -1L; lab[R >= g0] <- 1L
  nz <- which(lab != 0L)
  st <- rep(NA_integer_, length(R))
  idx <- findInterval(seq_along(R), nz)
  st[idx > 0] <- lab[nz[idx[idx > 0]]]
  ch <- which(diff(st) != 0) + 1                # primer índice de cada nuevo estado
  ch <- ch[!is.na(st[ch - 1])]
  down <- ch[st[ch] == -1L]; up <- ch[st[ch] == 1L]
  tcross <- function(i, g) (i - 2) * dt + dt * (R[i - 1] - g) / (R[i - 1] - R[i])
  td <- tcross(down, g1); tu <- tcross(up, g0)
  ## D: cada bajada seguida de la siguiente subida; U: cada subida seguida de la siguiente bajada
  D <- sapply(td, function(t) { u <- tu[tu > t]; if (length(u)) u[1] - t else NA })
  U <- sapply(tu, function(t) { d <- td[td > t]; if (length(d)) d[1] - t else NA })
  list(D = D[!is.na(D)], U = U[!is.na(U)])
}

## ---------------------------------------------------------------------
## 3. Fórmulas analíticas
## ---------------------------------------------------------------------
## (a) OU/CIR (Teoremas 4 y 5), potencia por trayectoria 1 => sigma^2 = kappa
ED_ou <- function(P, r1, r0, kappa)
  integrate(function(z) exp(log(pgamma(z, P)) + lgamma(P) + z - P * log(z)),
            P * r1, P * r0, rel.tol = 1e-10)$value / (2 * kappa)
EU_ou <- function(P, r1, r0, kappa)
  integrate(function(z) exp(lgamma(P) + pgamma(z, P, lower.tail = FALSE, log.p = TRUE) + z - P * log(z)),
            P * r1, P * r0, rel.tol = 1e-10)$value / (2 * kappa)
## (b) Rice: AFD exacta para Nakagami-m como suma de m Rayleigh-Clarke iid (rho = umbral de potencia)
afd_rice <- function(P, rho) {
  lcr <- sqrt(2 * pi) * fD * P^(P - 0.5) / gamma(P) * rho^(P - 0.5) * exp(-P * rho)
  pgamma(P * rho, P) / lcr
}
## (c) Proposición (desvanecimiento profundo, trayectorias diferenciables):
##     E[D] ~ E_b[ sqrt(r1^2-b^2) + sqrt(r0^2-b^2) ] / (s_d E chi_{2P}),
##     b con densidad (n-1) b^(n-2) / r1^(n-1) en [0, r1], n = 2P,
##     s_d = pi f_D (desv. estándar de la derivada de cada cuadratura).
ED_jakes_deep <- function(P, r1, r0) {
  n <- 2 * P; a1 <- sqrt(r1 * P); a0 <- sqrt(r0 * P)     # radios en R^{2P} (Omega = P)
  f <- function(b) (sqrt(pmax(a1^2 - b^2, 0)) + sqrt(a0^2 - b^2)) * (n - 1) * b^(n - 2) / a1^(n - 1)
  num <- integrate(f, 0, a1, rel.tol = 1e-10)$value
  Echi <- sqrt(2) * exp(lgamma((n + 1) / 2) - lgamma(n / 2))
  num / (pi * fD * Echi)
}
## chequeo: con r1 = r0 la fórmula profunda coincide con la asintótica de Rice rho_e/(sqrt(2 pi m) f_D)
for (P in P_vals) stopifnot(abs(ED_jakes_deep(P, 1e-4, 1e-4) / (sqrt(1e-4) / sqrt(2 * pi * P)) - 1) < 1e-6)

## ---------------------------------------------------------------------
## 4. Calibración de kappa (OU) por tiempo de coherencia
## ---------------------------------------------------------------------
tau_at <- function(level, corr) uniroot(function(t) corr(t) - level, c(1e-6, 0.3824 / fD))$root
corr_J <- function(t) besselJ(2 * pi * fD * t, 0)
kap_C1 <- log(2) / tau_at(0.5, corr_J)          # C1: misma correlación 0.5
kap_C2 <- 1 / tau_at(exp(-1), corr_J)           # C2: mismo tiempo 1/e
cat(sprintf("kappa calibrado: C1 (corr 0.5) = %.4f ; C2 (corr 1/e) = %.4f  [unidades f_D]\n", kap_C1, kap_C2))

## ---------------------------------------------------------------------
## 5. Simulación
## ---------------------------------------------------------------------
simulate_model <- function(mass, P, nrep) {
  out <- vector("list", nrep)
  for (r in seq_len(nrep)) {
    R <- numeric(Nfft)
    for (p in seq_len(P)) R <- R + Mod(gen_gain(mass))^2
    out[[r]] <- R
  }
  out
}
res <- list()
for (P in P_vals) {
  cat("Simulando P =", P, "\n")
  for (model in c("Jakes", "Mixto")) {
    Rs <- simulate_model(if (model == "Jakes") mJ else mM, P, reps[as.character(P)])
    for (d0 in rho0_dB) {
      r0 <- 10^(d0 / 10); r1 <- 10^((d0 - hyst_dB) / 10)
      for (hy in c(TRUE, FALSE)) {               # FALSE: sin histéresis (AFD clásica)
        g0 <- r0 * P; g1 <- if (hy) r1 * P else g0
        ev <- lapply(Rs, outage_events, g1 = g1, g0 = g0, dt = dt)
        D <- unlist(lapply(ev, `[[`, "D")); U <- unlist(lapply(ev, `[[`, "U"))
        res[[length(res) + 1]] <- data.frame(model = model, P = P, rho0_dB = d0, hyst = hy,
          n = length(D), ED = mean(D), seD = sd(D) / sqrt(length(D)), EU = mean(U))
      }
    }
    rm(Rs); invisible(gc())
  }
}
res <- do.call(rbind, res)
res$ED[res$n < min_events] <- NA

## ---------------------------------------------------------------------
## 6. Tablas comparativas
## ---------------------------------------------------------------------
cat("\n== 6a. Validación: AFD simulada (Jakes, sin histéresis) frente a Rice ==\n")
va <- subset(res, model == "Jakes" & !hyst)
va$AFD_Rice <- mapply(afd_rice, va$P, 10^(va$rho0_dB / 10))
va$z <- (va$ED - va$AFD_Rice) / va$seD
print(format(va[, c("P", "rho0_dB", "n", "ED", "seD", "AFD_Rice", "z")], digits = 4), row.names = FALSE)
cat("  (Bajo OU/CIR la AFD clásica es 0: Lema 3.)\n")

cat("\n== 6b. Duración media con histéresis (rho1 = rho0 - 3 dB) ==\n")
hy <- subset(res, hyst)
J <- subset(hy, model == "Jakes"); M <- subset(hy, model == "Mixto")
tab <- data.frame(P = J$P, rho0_dB = J$rho0_dB, n_J = J$n,
  ED_Jakes = J$ED, se_J = J$seD,
  ED_Jakes_prof = mapply(function(P, d) ED_jakes_deep(P, 10^((d - hyst_dB) / 10), 10^(d / 10)), J$P, J$rho0_dB),
  ED_OU_C1 = mapply(function(P, d) ED_ou(P, 10^((d - hyst_dB) / 10), 10^(d / 10), kap_C1), J$P, J$rho0_dB),
  ED_OU_C2 = mapply(function(P, d) ED_ou(P, 10^((d - hyst_dB) / 10), 10^(d / 10), kap_C2), J$P, J$rho0_dB),
  ED_Mixto = M$ED, n_M = M$n)
tab$ratio_C1 <- tab$ED_OU_C1 / tab$ED_Jakes
print(format(tab, digits = 3), row.names = FALSE)

cat("\n== 6c. Tiempo medio entre outages (histéresis) ==\n")
tabU <- data.frame(P = J$P, rho0_dB = J$rho0_dB, EU_Jakes = J$EU,
  EU_OU_C1 = mapply(function(P, d) EU_ou(P, 10^((d - hyst_dB) / 10), 10^(d / 10), kap_C1), J$P, J$rho0_dB),
  EU_Mixto = M$EU)
tabU$EU_Jakes[J$n < min_events] <- NA; tabU$EU_Mixto[M$n < min_events] <- NA
tabU$ratio_C1 <- tabU$EU_OU_C1 / tabU$EU_Jakes
print(format(tabU, digits = 3), row.names = FALSE)

write.csv(res, "jakes_comparacion_sim.csv", row.names = FALSE)
write.csv(tab, "jakes_comparacion_ED.csv", row.names = FALSE)

## ---------------------------------------------------------------------
## 7. Figura: E[D] frente al umbral (escala log-log)
## ---------------------------------------------------------------------
png("jakes_comparacion_ED.png", width = 1600, height = 600, res = 150)
op <- par(mfrow = c(1, 3), mar = c(4.2, 4.4, 2.5, 1))
grid_dB <- seq(-25, 0, by = 0.5)
for (P in P_vals) {
  t <- tab[tab$P == P, ]
  ou <- sapply(grid_dB, function(d) ED_ou(P, 10^((d - hyst_dB) / 10), 10^(d / 10), kap_C1))
  dp <- sapply(grid_dB, function(d) ED_jakes_deep(P, 10^((d - hyst_dB) / 10), 10^(d / 10)))
  yl <- range(c(ou, dp, t$ED_Jakes, t$ED_Mixto), na.rm = TRUE)
  plot(grid_dB, ou, log = "y", type = "l", lwd = 2, col = "red", ylim = yl,
       xlab = expression(rho[0] ~ "(dB)"), ylab = "E[D]  (periodos Doppler)",
       main = paste0("P = ", P, "  (histeresis 3 dB)"))
  lines(grid_dB, dp, lty = 2, lwd = 2)
  points(t$rho0_dB, t$ED_Jakes, pch = 16)
  points(t$rho0_dB, t$ED_Mixto, pch = 2, col = "blue")
  if (P == P_vals[1]) legend("topleft", bty = "n", cex = 0.8,
    legend = c("OU/CIR (Teorema 4, C1)", "Jakes: formula profunda", "Jakes: simulacion", "Mixto: simulacion"),
    col = c("red", "black", "black", "blue"), lty = c(1, 2, NA, NA), pch = c(NA, NA, 16, 2), lwd = c(2, 2, NA, NA))
}
par(op); invisible(dev.off())
cat("\n"); print(sessionInfo())
