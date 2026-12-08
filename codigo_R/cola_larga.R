## =====================================================================
##  Cola larga (Sección 7, revisión 2026-12-07): ¿sigue siendo conservador
##  el OU calibrado en el mismo umbral para T >> E[D]?
##  Compara P0(D > T) y p_blk(T) = mu E0(D-T)^+ entre:
##   * OU/CIR (M1) con kappa tal que E[D]_OU = E[D]_Jakes (mismo umbral),
##     exacto (Gaver-Stehfest + expansión espectral de 6 términos);
##   * Jakes (M2) simulado (Young-Beaulieu, mucho más largo que en
##     aplicacion_bloque.R) y ley límite profunda (Cor. cor:Ltail).
##  Unidades: f_D = 1, potencia por trayectoria 1. Solo R base.
##  Uso: Rscript cola_larga.R [reps_P1] [reps_P2]
## =====================================================================
args <- commandArgs(TRUE)
src <- readLines("aplicacion_bloque.R")
eval(parse(text = src[1:92]))                 # parámetros + funciones OU (sin simular)
eval(parse(text = src[145:157]))              # generador Jakes
set.seed(if (length(args) >= 5) as.integer(args[5]) else 20261207)
reps <- c(`1` = if (length(args) >= 1) as.integer(args[1]) else 100,
          `2` = if (length(args) >= 2) as.integer(args[2]) else 60)
cases <- if (length(args) >= 3) cases[cases$P == as.integer(args[3]) & cases$rho0_dB == as.integer(args[4]), ] else cases

## eventos de outage con histéresis (vectorizado; misma interpolación que aplicacion_bloque.R)
outage_events2 <- function(R, g1, g0, dt) {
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
  k <- findInterval(td, tu) + 1                 # primer up-crossing posterior
  ok <- k <= length(tu)
  tu[k[ok]] - td[ok]
}

sim <- list()
for (P in unique(cases$P)) {
  nr <- reps[as.character(P)]; Ds <- list()
  t0 <- proc.time()[3]
  for (r in seq_len(nr)) {
    R <- numeric(Nfft)
    for (p in seq_len(P)) R <- R + Mod(gen_gain(mJ))^2
    for (d0 in cases$rho0_dB[cases$P == P]) {
      g0 <- 10^(d0 / 10) * P; g1 <- 10^((d0 - hyst_dB) / 10) * P
      Ds[[as.character(d0)]] <- c(Ds[[as.character(d0)]], outage_events2(R, g1, g0, dt))
    }
  }
  cat(sprintf("P=%d: %d réplicas (%.0f periodos Doppler), %.0f s\n", P, nr, nr * Nfft * dt, proc.time()[3] - t0))
  for (key in names(Ds)) sim[[paste(P, key)]] <- list(D = Ds[[key]], Ttot = nr * Nfft * dt)
  rm(R); invisible(gc())
}

saveRDS(sim, "sim_D.rds")
## ley límite profunda (misma construcción que aplicacion_bloque.R, sec. 4)
eval(parse(text = src[202:210]))

mult <- c(0.5, 1, 2, 3, 5, 7, 10, 15, 20)
out <- list()
for (i in seq_len(nrow(cases))) {
  P <- cases$P[i]; d0 <- cases$rho0_dB[i]
  r0 <- 10^(d0 / 10); r1 <- 10^((d0 - hyst_dB) / 10)
  s <- sim[[paste(P, d0)]]; D <- s$D; n <- length(D); muJ <- n / s$Ttot
  EDJ <- mean(D); km <- ED_ou(P, r1, r0, 1) / EDJ
  EU <- EU_ou(P, r1, r0, km); muO <- 1 / (EDJ + EU)
  eg <- eig_ou(P, r1, r0, km)
  dj <- deep_jakes(P, r1, r0, 2e6)
  Tg <- mult * EDJ
  sJ <- sapply(Tg, function(t) mean(D > t)); seJ <- sqrt(sJ * (1 - sJ) / n)
  ex <- sapply(Tg, function(t) pmax(D - t, 0))
  pJ <- colSums(ex) / s$Ttot; sepJ <- apply(ex, 2, sd) * sqrt(n) / s$Ttot
  sO <- surv_hyb(Tg, P, r1, r0, km, eg); pO <- muO * excess_hyb(Tg, P, r1, r0, km, eg)
  sL <- sapply(Tg, function(t) mean(dj$D > t))
  out[[i]] <- data.frame(P = P, rho0_dB = d0, n_J = n, kappa_match = km, ED_J = EDJ,
    T_over_ED = mult, T = Tg, n_exc_J = round(sJ * n), surv_J = sJ, se_surv_J = seJ, surv_OU = sO,
    surv_Jlaw = sL, ratio_surv = sO / sJ, pblk_J = pJ, se_pblk_J = sepJ, pblk_OU = pO, ratio_pblk = pO / pJ)
}
out <- do.call(rbind, out)
write.csv(out, "cola_larga.csv", row.names = FALSE)
options(width = 200)
print(format(out, digits = 3), row.names = FALSE)
print(sessionInfo())
