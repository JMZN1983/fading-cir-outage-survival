## =====================================================================
##  Sección 7 (versión final, 2026-12-07): indisponibilidad p_blk(T) y
##  violaciones del tiempo de supervivencia con simulaciones largas de Jakes.
##   * OU/CIR (M1) exacto con dos calibraciones: (C1) tiempo de coherencia y
##     "matched" (kappa tal que E[D]_OU = E[D]_Jakes en el mismo umbral).
##   * Jakes (M2): duraciones simuladas por cola_larga.R (archivos sim_D*.rds,
##     una lista por corrida con D y tiempo total Ttot), y ley límite profunda.
##  Salidas: seccion7_tabla.csv, seccion7_cola.csv, seccion7_resumen.txt
##           y ../figuras/aplicacion_bloque.png (figura del artículo).
##  Uso: Rscript seccion7_final.R <carpeta con sim_D*.rds>
##  Unidades: f_D = 1, potencia por trayectoria 1. Solo R base.
## =====================================================================
args <- commandArgs(TRUE); simdir <- if (length(args)) args[1] else "sims_jakes"
src <- readLines("aplicacion_bloque.R")
eval(parse(text = src[1:92]))                 # parámetros + funciones OU
eval(parse(text = src[95:96]))                # kap: calibración C1
eval(parse(text = src[202:210]))              # deep_jakes(): ley límite profunda
set.seed(20261208)

## --- duraciones simuladas de Jakes, unidas por caso -------------------
fs <- list.files(simdir, pattern = "^sim_D.*\\.rds$", full.names = TRUE)
stopifnot(length(fs) > 0)
sim <- list()
for (f in fs) { s <- readRDS(f)
  for (k in names(s)) {
    if (is.null(sim[[k]])) sim[[k]] <- list(D = numeric(0), Ttot = 0)
    sim[[k]]$D <- c(sim[[k]]$D, s[[k]]$D); sim[[k]]$Ttot <- sim[[k]]$Ttot + s[[k]]$Ttot } }
stopifnot(all(paste(cases$P, cases$rho0_dB) %in% names(sim)))
for (k in names(sim)) stopifnot(all(is.finite(sim[[k]]$D)), all(sim[[k]]$D > 0))

pblk_emp <- function(D, Ttot, t) sapply(t, function(x) sum(pmax(D - x, 0)) / Ttot)
se_pblk <- function(D, Ttot, t) sapply(t, function(x) sd(pmax(D - x, 0)) * sqrt(length(D)) / Ttot)

Tgrid <- c(0.01, 0.05, 0.1, 0.2)
mult <- c(0.25, 0.5, 1, 2, 3, 5, 7, 10, 12, 15)
tab <- list(); cola <- list(); res <- list()
sink("seccion7_resumen.txt", split = TRUE)
cat(sprintf("kappa (C1) = %.4f f_D\n", kap))
for (i in seq_len(nrow(cases))) {
  P <- cases$P[i]; d0 <- cases$rho0_dB[i]; key <- paste(P, d0)
  r0 <- 10^(d0 / 10); r1 <- 10^((d0 - hyst_dB) / 10)
  D <- sim[[key]]$D; Tt <- sim[[key]]$Ttot; n <- length(D)
  EDJ <- mean(D); seED <- sd(D) / sqrt(n); muJ <- n / Tt
  km <- ED_ou(P, r1, r0, 1) / EDJ
  mu1 <- 1 / (ED_ou(P, r1, r0, kap) + EU_ou(P, r1, r0, kap)); eg1 <- eig_ou(P, r1, r0, kap)
  muM <- 1 / (EDJ + EU_ou(P, r1, r0, km)); egM <- eig_ou(P, r1, r0, km)
  dj <- deep_jakes(P, r1, r0, 2e6)
  pC1 <- function(t) mu1 * excess_hyb(t, P, r1, r0, kap, eg1)
  pM <- function(t) muM * excess_hyb(t, P, r1, r0, km, egM)
  pJ <- function(t) pblk_emp(D, Tt, t)
  pL <- function(t) sapply(t, function(x) dj$mu * mean(pmax(dj$D - x, 0)))
  res[[key]] <- list(P = P, d0 = d0, km = km, EDJ = EDJ)
  cat(sprintf("\nP=%d, %d dB: %d outages en %.3g periodos; E[D]_J = %.5f (se %.1e); kappa_match = %.4f f_D; mu_J = %.4f, mu_OU(match) = %.4f (%.1f%%)\n",
      P, d0, n, Tt, EDJ, seED, km, muJ, muM, 100 * (muM / muJ - 1)))
  tab[[i]] <- data.frame(P = P, rho0_dB = d0, T = Tgrid, pblk_C1 = pC1(Tgrid), pblk_match = pM(Tgrid),
    pblk_J = pJ(Tgrid), se_pblk_J = se_pblk(D, Tt, Tgrid), pblk_law = pL(Tgrid))
  Tm <- mult * EDJ
  sJ <- sapply(Tm, function(x) mean(D > x))
  cola[[i]] <- data.frame(P = P, rho0_dB = d0, kappa_match = km, ED_J = EDJ, T_over_ED = mult, T = Tm,
    n_exc_J = round(sJ * n), pblk_J = pJ(Tm), se_pblk_J = se_pblk(D, Tt, Tm), pblk_match = pM(Tm),
    ratio_match = pM(Tm) / pJ(Tm), surv_J = sJ, surv_match = surv_hyb(Tm, P, r1, r0, km, egM),
    surv_law = sapply(Tm, function(x) mean(dj$D > x)))
  ## tiempo de supervivencia mínimo para indisponibilidad objetivo 1e-3
  tgt <- 1e-3
  f_of <- function(fn) { if (fn(1e-4) < tgt) return(NA); uniroot(function(t) log(fn(t)) - log(tgt), c(1e-4, 2))$root }
  cat(sprintf("  T (p_blk = 1e-3): OU C1 %.4f | OU match %.4f | Jakes sim %.4f | Jakes ley %.4f\n",
      f_of(pC1), f_of(pM), f_of(pJ), f_of(pL)))
}
tab <- do.call(rbind, tab); cola <- do.call(rbind, cola)
tab$ratio_match <- tab$pblk_match / tab$pblk_J; tab$ratio_law <- tab$pblk_law / tab$pblk_J
tab$z_law <- (tab$pblk_law - tab$pblk_J) / tab$se_pblk_J
cat("\n== Tabla (T en 1/f_D) ==\n"); print(format(tab, digits = 3), row.names = FALSE)
cat("\n== Cola: OU ajustado en el umbral vs Jakes ==\n"); print(format(cola, digits = 3), row.names = FALSE)
k10 <- res[["1 -10"]]$km
r0 <- 0.01; r1 <- 10^(-2.3); EDx <- ED_ou(1, r1, r0, k10)
mux <- 1 / (EDx + EU_ou(1, r1, r0, k10)); egx <- eig_ou(1, r1, r0, k10)
Dm <- sim[["1 -20"]]
cat(sprintf("\n== kappa(-10 dB) = %.4f usado a -20 dB (P=1): E[D]_OU = %.5f vs %.5f (cociente %.3f) ==\n",
    k10, EDx, res[["1 -20"]]$EDJ, res[["1 -20"]]$EDJ / EDx))
print(data.frame(T = Tgrid, pblk_OU = mux * excess_hyb(Tgrid, 1, r1, r0, k10, egx),
  pblk_J = pblk_emp(Dm$D, Dm$Ttot, Tgrid),
  factor_sub = pblk_emp(Dm$D, Dm$Ttot, Tgrid) / (mux * excess_hyb(Tgrid, 1, r1, r0, k10, egx))), row.names = FALSE)
sink()
write.csv(tab, "seccion7_tabla.csv", row.names = FALSE)
write.csv(cola, "seccion7_cola.csv", row.names = FALSE)

## --- figura del artículo ------------------------------------------------
## eje logarítmico con rótulos 10^k (plotmath) y marcas menores
logaxis <- function(side, lim, cex = 1) {
  e <- floor(log10(lim[1])):ceiling(log10(lim[2]))
  axis(side, at = 10^e, labels = as.expression(lapply(e, function(k) bquote(10^.(k)))), las = 1, cex.axis = cex)
  axis(side, at = as.vector(outer(2:9, 10^e)), labels = FALSE, tcl = -0.2)
}
png("../figuras/aplicacion_bloque.png", width = 1600, height = 600, res = 150)
op <- par(mfrow = c(1, 3), mar = c(4.4, 5.0, 2.5, 1), cex.lab = 1.2, cex.axis = 1.1, mgp = c(2.9, 0.8, 0))
Tf <- exp(seq(log(0.003), log(0.4), length.out = 45))
for (i in seq_len(nrow(cases))) {
  P <- cases$P[i]; d0 <- cases$rho0_dB[i]; key <- paste(P, d0)
  r0 <- 10^(d0 / 10); r1 <- 10^((d0 - hyst_dB) / 10)
  D <- sim[[key]]$D; Tt <- sim[[key]]$Ttot; km <- res[[key]]$km
  mu1 <- 1 / (ED_ou(P, r1, r0, kap) + EU_ou(P, r1, r0, kap))
  muM <- 1 / (res[[key]]$EDJ + EU_ou(P, r1, r0, km))
  c1 <- mu1 * excess_hyb(Tf, P, r1, r0, kap, eig_ou(P, r1, r0, kap)); c1[c1 < 1e-8] <- NA
  mm <- muM * excess_hyb(Tf, P, r1, r0, km, eig_ou(P, r1, r0, km)); mm[mm < 1e-8] <- NA
  dj <- deep_jakes(P, r1, r0, 5e5); jd <- sapply(Tf, function(t) dj$mu * mean(pmax(dj$D - t, 0)))
  Ts <- exp(seq(log(0.005), log(0.4), length.out = 14)); js <- pblk_emp(D, Tt, Ts); js[js <= 0] <- NA
  plot(Tf, jd, log = "xy", type = "l", lty = 2, lwd = 2, ylim = c(1e-8, 1), xaxt = "n", yaxt = "n",
       xlab = expression("survival time"~italic(T)~~"(units of"~1/f[D]*")"),
       ylab = expression("unavailability"~~p[blk](italic(T))),
       main = bquote(list(italic(P) == .(P), rho[0] == .(d0)~"dB", "3 dB hysteresis")))
  logaxis(2, c(1e-8, 1))
  xt <- c(0.005, 0.01, 0.02, 0.05, 0.1, 0.2)
  axis(1, at = xt, labels = format(xt, drop0trailing = TRUE, scientific = FALSE), gap.axis = 0)
  lines(Tf, c1, col = "red", lwd = 2)
  lines(Tf, mm, col = "red", lwd = 2, lty = 4)
  points(Ts, js, pch = 16)
  if (i == 2) legend("bottomleft", bty = "n", cex = 0.95,
    legend = c("OU/CIR exact, coherence-time calibration (C1)", "OU/CIR exact, matched at threshold",
               "Jakes deep-fade law", "Jakes simulation"),
    col = c("red", "red", "black", "black"), lty = c(1, 4, 2, NA), pch = c(NA, NA, NA, 16), lwd = c(2, 2, 2, NA))
}
par(op); invisible(dev.off())
print(sessionInfo())
