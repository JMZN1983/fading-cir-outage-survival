## =====================================================================
##  Modelo (M3) Clarke con fases difusivas: corrección del sesgo de
##  monitoreo discreto en la duración de outage con histéresis.
##
##  Las trayectorias de (M3) no son diferenciables: con 1 - c(tau)/c(0) ~ a|tau|,
##  cada cuadratura tiene varianza local sigma_q^2 = 2 c(0) a por unidad de tiempo y
##  d<R> = 4 R sigma_q^2 dt.  Corrección de Broadie-Glasserman-Kou (BGK):
##  la barrera monitoreada cada dt equivale a la continua desplazada en
##  beta * sigma_loc * sqrt(dt), beta = -zeta(1/2)/sqrt(2 pi) ~ 0.5826, sigma_loc = sqrt(4 g sigma_q^2).
##  => para estimar la cantidad continua se usan barreras discretas
##     g1 + beta sigma_loc(g1) sqrt(dt)  (bajada)  y  g0 - beta sigma_loc(g0) sqrt(dt)  (subida),
##     con tiempos en la malla (sin interpolar).
##
##  Validación del procedimiento: OU puro (M1) simulado con el MISMO generador,
##  comparado con la fórmula exacta (Teorema ED).
##  Unidades: f_D = 1, potencia por trayectoria 1 (c(0) = 1/2).  Solo R base.
## =====================================================================
set.seed(20261207)
fD <- 1; Nfft <- 2^22; hyst_dB <- 3; B_mix <- 1
beta <- 0.5826
dts <- c(1e-3, 5e-4, 2.5e-4)
Ttarget <- 4 * 2^22 * 1e-3                       # ~16800 periodos Doppler por (P, dt)

freq_edges <- function(N, dt) (0:N - N / 2) / (N * dt)
to_fft_order <- function(m, N) c(m[(N / 2 + 1):N], m[1:(N / 2)])
mass_cdf <- function(N, dt, F) to_fft_order(diff(F(freq_edges(N, dt))), N)
F_jakes  <- function(f) 0.5 + asin(pmin(pmax(f / fD, -1), 1)) / pi
F_cauchy <- function(g) function(f) 0.5 + atan(f / g) / pi
## v2: espectro de Cauchy con ALIASING EXACTO para la malla dt (núcleo de Poisson
## de la secuencia muestreada, correlación rho^|k|, rho = exp(-2 pi g dt)); la masa por
## celda es la integral exacta del núcleo, así las muestras tienen la ley exacta del OU
## (la versión v1 truncaba en Nyquist y renormalizaba: varianza local de incrementos ~77%).
F_cauchy_alias <- function(g, dt) {
  rho <- exp(-2 * pi * g * dt); A <- (1 + rho) / (1 - rho)
  function(f) 0.5 + atan(A * tan(pi * pmin(pmax(f * dt, -0.5), 0.5))) / pi
}        # correlación e^{-2 pi g |tau|}
circ_conv <- function(a, b) Re(fft(fft(a) * fft(b), inverse = TRUE)) / length(a)
gen_gain <- function(mass) {
  N <- length(mass)
  fft(sqrt(mass) * complex(real = rnorm(N), imaginary = rnorm(N)) / sqrt(2))
}

## episodios: estados -1 (<= b1), +1 (>= b0); tiempos = malla (interp = FALSE) o interpolados
events <- function(R, b1, b0, dt, interp, g1 = b1, g0 = b0) {
  lab <- integer(length(R)); lab[R <= b1] <- -1L; lab[R >= b0] <- 1L
  nz <- which(lab != 0L); if (length(nz) < 2) return(numeric(0))
  sv <- lab[nz]; ch <- which(diff(sv) != 0) + 1
  idx <- nz[ch]; st <- sv[ch]
  t <- if (interp) {
    g <- ifelse(st == -1L, g1, g0)
    (idx - 2) * dt + dt * (R[idx - 1] - g) / (R[idx - 1] - R[idx])
  } else (idx - 1) * dt
  down <- t[st == -1L]; up <- t[st == 1L]
  if (!length(down) || !length(up)) return(numeric(0))
  k <- findInterval(down, up) + 1                  # primera subida posterior a cada bajada
  ok <- k <= length(up)
  up[k[ok]] - down[ok]
}

ED_ou <- function(P, r1, r0, kappa)
  integrate(function(z) exp(log(pgamma(z, P)) + lgamma(P) + z - P * log(z)),
            P * r1, P * r0, rel.tol = 1e-10)$value / (2 * kappa)

run <- function(model, P, rho0_dB, dt) {
  mass <- switch(model,
    OU = { m <- mass_cdf(Nfft, dt, F_cauchy_alias(kap_ou / (2 * pi), dt)); m / sum(m) },
    M3 = { m <- pmax(circ_conv(mass_cdf(Nfft, dt, F_jakes), mass_cdf(Nfft, dt, F_cauchy_alias(B_mix / (4 * pi), dt))), 0); m / sum(m) })
  sig2q <- switch(model, OU = kap_ou, M3 = B_mix / 2)   # 2 c(0) a, c(0) = 1/2
  nrep <- max(1, round(Ttarget / (Nfft * dt)))
  acc <- setNames(vector("list", 2 * length(rho0_dB)), c(paste0("raw", rho0_dB), paste0("bgk", rho0_dB)))
  for (r in seq_len(nrep)) {
    R <- numeric(Nfft); for (p in seq_len(P)) R <- R + Mod(gen_gain(mass))^2
    for (d0 in rho0_dB) {
      g0 <- 10^(d0 / 10) * P; g1 <- 10^((d0 - hyst_dB) / 10) * P
      sh <- function(g) beta * sqrt(4 * g * sig2q) * sqrt(dt)
      acc[[paste0("raw", d0)]] <- c(acc[[paste0("raw", d0)]], events(R, g1, g0, dt, TRUE))
      acc[[paste0("bgk", d0)]] <- c(acc[[paste0("bgk", d0)]], events(R, g1 + sh(g1), g0 - sh(g0), dt, FALSE))
    }
  }
  do.call(rbind, lapply(rho0_dB, function(d0) {
    a <- acc[[paste0("raw", d0)]]; b <- acc[[paste0("bgk", d0)]]
    g0 <- 10^(d0 / 10) * P; g1 <- 10^((d0 - hyst_dB) / 10) * P
    shift_frac <- beta * (sqrt(4 * g1 * sig2q) + sqrt(4 * g0 * sig2q)) * sqrt(dt) / (g0 - g1)
    ok <- shift_frac <= 0.3   # v2: barreras ordenadas y desplazamiento <= 30% de la banda
    data.frame(model = model, P = P, rho0_dB = d0, dt = dt, n = length(b),
               ED_raw = mean(a), ED_bgk = if (ok) mean(b) else NA,
               se_bgk = if (ok) sd(b) / sqrt(length(b)) else NA, shift_frac = shift_frac)
  }))
}

## ---------------------------------------------------------------------
## 1. Validación con OU (kappa = 2.863, calibración C1)
## ---------------------------------------------------------------------
kap_ou <- log(2) / uniroot(function(t) besselJ(2 * pi * t, 0) - 0.5, c(1e-6, 0.38))$root
val <- do.call(rbind, lapply(dts, function(dt) run("OU", 1, c(-20, -10, 0), dt)))
val$ED_exact <- mapply(function(P, d) ED_ou(P, 10^((d - hyst_dB) / 10), 10^(d / 10), kap_ou), val$P, val$rho0_dB)
val$z_bgk <- (val$ED_bgk - val$ED_exact) / val$se_bgk
cat("== Validacion BGK con OU exacto (P = 1) ==\n")
print(format(val[, c("rho0_dB", "dt", "n", "ED_exact", "ED_raw", "ED_bgk", "se_bgk", "z_bgk")], digits = 4), row.names = FALSE)

## ---------------------------------------------------------------------
## 2. (M3) con B = f_D
## ---------------------------------------------------------------------
m3 <- do.call(rbind, lapply(c(1, 2), function(P) do.call(rbind, lapply(dts, function(dt)
  run("M3", P, c(-20, -15, -10, -5, 0), dt)))))
cat("\n== (M3): E[D] cruda (interpolada) y corregida BGK ==\n")
print(format(m3[, c("P", "rho0_dB", "dt", "n", "ED_raw", "ED_bgk", "se_bgk")], digits = 4), row.names = FALSE)

## razón con Jakes (simulación previa, jakes_comparacion_ED.csv)
J <- read.csv("jakes_comparacion_ED.csv")
fin <- subset(m3, dt == min(dts))
fin$ED_Jakes <- J$ED_Jakes[match(paste(fin$P, fin$rho0_dB), paste(J$P, J$rho0_dB))]
fin$ED_mix_old <- J$ED_Mixto[match(paste(fin$P, fin$rho0_dB), paste(J$P, J$rho0_dB))]
fin$ratio_bgk <- fin$ED_bgk / fin$ED_Jakes
fin$ratio_old <- fin$ED_mix_old / fin$ED_Jakes
fin$ED_OU <- mapply(function(P, d) ED_ou(P, 10^((d - hyst_dB) / 10), 10^(d / 10), kap_ou), fin$P, fin$rho0_dB)
cat("\n== (M3) corregido (dt = 2.5e-4) frente a Jakes y OU ==\n")
print(format(fin[, c("P", "rho0_dB", "n", "ED_bgk", "se_bgk", "ED_mix_old", "ED_Jakes", "ED_OU", "ratio_bgk", "ratio_old")], digits = 4), row.names = FALSE)
write.csv(rbind(val[, names(m3)], m3), "m3_sesgo.csv", row.names = FALSE)
write.csv(fin, "m3_sesgo_final.csv", row.names = FALSE)
cat("\n"); print(sessionInfo())
