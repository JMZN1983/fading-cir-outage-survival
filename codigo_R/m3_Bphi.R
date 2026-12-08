## =====================================================================
##  (M3) sensibilidad a la tasa de difusion de fase B_phi (P = 1).
##  Mismo generador, misma correccion BGK que m3_sesgo.R.
##  Uso: Rscript m3_Bphi.R <B_phi> <dt>   (unidades f_D = 1, c(0) = 1/2)
##  Salida: m3_Bphi_<B>_<dt>.csv
## =====================================================================
args <- commandArgs(TRUE)
B_mix <- if (length(args) >= 1) as.numeric(args[1]) else 1    # por defecto B_phi = f_D
dt    <- if (length(args) >= 2) as.numeric(args[2]) else 5e-4
set.seed(20261208 + round(1e3 * B_mix) + round(1e6 * dt))
fD <- 1; Nfft <- 2^22; hyst_dB <- 3; beta <- 0.5826
Ttarget <- 4 * 2^22 * 1e-3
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
}
circ_conv <- function(a, b) Re(fft(fft(a) * fft(b), inverse = TRUE)) / length(a)
gen_gain <- function(mass) {
  N <- length(mass)
  fft(sqrt(mass) * complex(real = rnorm(N), imaginary = rnorm(N)) / sqrt(2))
}
events <- function(R, b1, b0, dt) {
  lab <- integer(length(R)); lab[R <= b1] <- -1L; lab[R >= b0] <- 1L
  nz <- which(lab != 0L); if (length(nz) < 2) return(numeric(0))
  sv <- lab[nz]; ch <- which(diff(sv) != 0) + 1
  t <- (nz[ch] - 1) * dt; st <- sv[ch]
  down <- t[st == -1L]; up <- t[st == 1L]
  if (!length(down) || !length(up)) return(numeric(0))
  k <- findInterval(down, up) + 1; ok <- k <= length(up)
  up[k[ok]] - down[ok]
}
rho0_dB <- c(-20, -15, -10, -5, 0)
m <- pmax(circ_conv(mass_cdf(Nfft, dt, F_jakes), mass_cdf(Nfft, dt, F_cauchy_alias(B_mix / (4 * pi), dt))), 0); mass <- m / sum(m)
stopifnot(all(is.finite(mass)), abs(sum(mass) - 1) < 1e-12)
sig2q <- B_mix / 2
acc <- setNames(vector("list", length(rho0_dB)), rho0_dB)
nrep <- max(1, round(Ttarget / (Nfft * dt)))
for (r in seq_len(nrep)) {
  R <- Mod(gen_gain(mass))^2
  for (d0 in rho0_dB) {
    g0 <- 10^(d0 / 10); g1 <- 10^((d0 - hyst_dB) / 10)
    sh <- function(g) beta * sqrt(4 * g * sig2q) * sqrt(dt)
    acc[[as.character(d0)]] <- c(acc[[as.character(d0)]], events(R, g1 + sh(g1), g0 - sh(g0), dt))
  }
}
out <- do.call(rbind, lapply(rho0_dB, function(d0) {
  g0 <- 10^(d0 / 10); g1 <- 10^((d0 - hyst_dB) / 10); b <- acc[[as.character(d0)]]
  shift_frac <- beta * (sqrt(4 * g1 * sig2q) + sqrt(4 * g0 * sig2q)) * sqrt(dt) / (g0 - g1)
  data.frame(B_phi = B_mix, P = 1, rho0_dB = d0, dt = dt, n = length(b),
             ED_bgk = if (shift_frac <= 0.3) mean(b) else NA,   # v2: regla del 30% aplicada
             se_bgk = if (shift_frac <= 0.3) sd(b) / sqrt(length(b)) else NA, shift_frac = shift_frac)
}))
write.csv(out, sprintf("m3_Bphi_%g_%g.csv", B_mix, dt), row.names = FALSE)
print(out); print(sessionInfo())
