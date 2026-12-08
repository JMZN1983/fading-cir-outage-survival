## =====================================================================
##  Margen de desvanecimiento en dB y calibración AR(1) (2026-12-07).
##  (a) AR(1) de un retardo, coeficiente J0(2 pi f_D T_s) (Truong-Heath 2013):
##      equivale al OU muestreado con kappa_AR = -ln J0(2 pi f_D T_s)/T_s.
##      E[D] exacto (Teorema 2) vs Jakes simulado (-20 y -10 dB, P = 1).
##  (b) Margen requerido M = -10 log10(rho0) para una indisponibilidad
##      objetivo p_blk(T) = eps (3 dB de histéresis, P = 1):
##      Jakes (ley límite profunda, Teorema 4, con números aleatorios comunes)
##      frente al OU exacto con calibraciones C1, "matched" a -20 dB y AR(1).
##  Uso: Rscript margen_dB.R <carpeta con sim_D*.rds>
##  Unidades: f_D = 1. Solo R base.
## =====================================================================
args <- commandArgs(TRUE); simdir <- if (length(args)) args[1] else "sims_jakes"
src <- readLines("aplicacion_bloque.R")
eval(parse(text = src[1:92]))                 # funciones OU (ED_ou, EU_ou, excess_hyb, eig_ou)
eval(parse(text = src[95:96]))                # kap: calibración C1
## Serie de Kummer con a = -q grande y z pequeño: los términos decaen cuando k >> sqrt(|a| z);
## se corta allí (la versión de aplicacion_bloque.R exige k > |a|, muy lento a -30 dB).
kummerM_gen <- function(a, b, z) {
  t <- 1; s <- 1; k <- 0; big <- 1; kmin <- 2 * sqrt(abs(a) * z) + 30
  repeat {
    t <- t * (a + k) * z / ((b + k) * (k + 1)); s <- s + t; k <- k + 1; big <- max(big, abs(s))
    if (k > kmin && abs(t) < 1e-18 * big) break
  }
  s
}
set.seed(20261209)
P <- 1; lam_dB <- 3

## --- E[D] de Jakes simulado (simulaciones largas) ----------------------
fs <- list.files(simdir, pattern = "^sim_D.*\\.rds$", full.names = TRUE)
sim <- list()
for (f in fs) { s <- readRDS(f); for (k in names(s)) {
  if (is.null(sim[[k]])) sim[[k]] <- list(D = numeric(0), Ttot = 0)
  sim[[k]]$D <- c(sim[[k]]$D, s[[k]]$D); sim[[k]]$Ttot <- sim[[k]]$Ttot + s[[k]]$Ttot } }
EDJ <- sapply(c("1 -20", "1 -10"), function(k) mean(sim[[k]]$D))

## --- (a) AR(1) ----------------------------------------------------------
kAR <- function(Ts) -log(besselJ(2 * pi * Ts, 0)) / Ts
Tsg <- c(0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1)
cat(sprintf("kappa C1 = %.4f f_D\n", kap))
cat("\n== (a) AR(1) con alpha = J0(2 pi f_D T_s): E[D] exacto (Teorema 2) / E[D] Jakes simulado, P = 1 ==\n")
ar <- do.call(rbind, lapply(Tsg, function(Ts) { k <- kAR(Ts)
  data.frame(Ts_fD = Ts, kappa_AR = k,
    ED_m20 = ED_ou(P, 10^(-2.3), 0.01, k), ratio_m20 = ED_ou(P, 10^(-2.3), 0.01, k) / EDJ[1],
    ED_m10 = ED_ou(P, 10^(-1.3), 0.1, k), ratio_m10 = ED_ou(P, 10^(-1.3), 0.1, k) / EDJ[2]) }))
print(format(ar, digits = 3), row.names = FALSE)
km20 <- ED_ou(P, 10^(-2.3), 0.01, 1) / EDJ[1]; km10 <- ED_ou(P, 10^(-1.3), 0.1, 1) / EDJ[2]
Ts_match <- sapply(c(km20, km10), function(k) uniroot(function(t) kAR(t) - k, c(1e-5, 0.2), tol = 1e-12)$root)
cat(sprintf("kappa matched: %.4f (-20 dB), %.4f (-10 dB); T_s f_D con kappa_AR = kappa matched: %.4f, %.4f\n",
    km20, km10, Ts_match[1], Ts_match[2]))

## --- (b) Margen requerido --------------------------------------------------
## Jakes: ley límite profunda con números aleatorios comunes (curva suave en rho0)
M <- 2e6; n <- 2 * P; sdJ <- pi
U <- runif(M); V <- sqrt(rchisq(M, n + 1))
pJ <- function(r0, Tb) { r1 <- r0 * 10^(-lam_dB / 10)
  a1 <- sqrt(r1 * P); a0 <- sqrt(r0 * P); b <- a1 * U^(1 / (n - 1))
  D <- (sqrt(a1^2 - b^2) + sqrt(a0^2 - b^2)) / (sdJ * V)
  mu <- sdJ / sqrt(2 * pi) * 2 / gamma(P) * a1^(n - 1) * exp(-a1^2)
  mu * mean(pmax(D - Tb, 0)) }
pOU <- function(r0, Tb, k) { r1 <- r0 * 10^(-lam_dB / 10)
  ED <- ED_ou(P, r1, r0, k); mu <- 1 / (ED + EU_ou(P, r1, r0, k))
  mu * excess_hyb(Tb, P, r1, r0, k, eig_ou(P, r1, r0, k)) }
dgrid <- seq(-36, 3, by = 0.5)                            # umbral rho0 en dB
margin <- function(pv, eps) {                              # pv: p_blk en la malla; interpolación lineal de log p en dB
  lp <- log(pmax(pv, 1e-300)); i <- which(diff(sign(lp - log(eps))) != 0)
  if (!length(i)) return(NA); i <- i[1]
  d <- dgrid[i] + (log(eps) - lp[i]) / (lp[i + 1] - lp[i]) * 0.5
  -d }
## chequeo de la ley contra las simulaciones (Tabla III)
for (k in c("1 -20", "1 -10")) { d0 <- as.numeric(strsplit(k, " ")[[1]][2])
  cat(sprintf("chequeo %s dB, T=0.1: ley %.3g | sim %.3g\n", d0, pJ(10^(d0 / 10), 0.1),
      sum(pmax(sim[[k]]$D - 0.1, 0)) / sim[[k]]$Ttot)) }
cases <- expand.grid(eps = c(1e-3, 1e-4, 1e-5), T = c(0.05, 0.1))
kAR1 <- kAR(0.01)
curves <- list()
for (Tb in unique(cases$T)) {
  curves[[as.character(Tb)]] <- list(
    J = sapply(dgrid, function(d) pJ(10^(d / 10), Tb)),
    C1 = sapply(dgrid, function(d) pOU(10^(d / 10), Tb, kap)),
    M20 = sapply(dgrid, function(d) pOU(10^(d / 10), Tb, km20)),
    AR = sapply(dgrid, function(d) pOU(10^(d / 10), Tb, kAR1)))
  cat("curvas listas, T =", Tb, "\n") }
mg <- do.call(rbind, lapply(seq_len(nrow(cases)), function(i) { e <- cases$eps[i]; cv <- curves[[as.character(cases$T[i])]]
  data.frame(eps = e, T_fD = cases$T[i], M_Jakes = margin(cv$J, e), M_C1 = margin(cv$C1, e),
    M_match20 = margin(cv$M20, e), M_AR_Ts0.01 = margin(cv$AR, e)) }))
saveRDS(list(dgrid = dgrid, curves = curves), "margen_dB_curvas.rds")
mg$dM_C1 <- mg$M_C1 - mg$M_Jakes; mg$dM_match20 <- mg$M_match20 - mg$M_Jakes; mg$dM_AR <- mg$M_AR_Ts0.01 - mg$M_Jakes
cat("\n== (b) Margen requerido (dB) para p_blk(T) = eps, P = 1, histéresis 3 dB ==\n")
cat("   (dM < 0: el modelo difusivo indica menos margen del necesario => sub-dimensiona)\n")
print(format(mg, digits = 3), row.names = FALSE)
write.csv(ar, "margen_dB_AR1.csv", row.names = FALSE); write.csv(mg, "margen_dB.csv", row.names = FALSE)
sessionInfo()
