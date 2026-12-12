## Intervalos de confianza por batch means para p_blk(T) de Jakes (Sec. VII).
## Uso: Rscript ic_pblk_batch_means.R <carpeta sims_jakes> <seccion7_cola.csv> <seccion7_tabla.csv>
## Cada .rds = una realización independiente; D en orden temporal. Solo R base.
## NOTA (2026-12-12, revisión externa): cada lote recibe un tiempo proporcional a su número de outages
## (Tb = Ttot * n_b / n), porque los .rds no guardan los instantes de inicio. Así el error estándar omite la
## variabilidad de la tasa de outages y su covarianza con las duraciones. Verificación: a -20 dB (P = 1) la tasa
## n/Ttot varía solo 0.28% entre las 4 realizaciones independientes (semillas 11-14), y el error relativo entre
## realizaciones (honesto por construcción) es 0.11, 0.19 y 0.31 a 10, 12 y 15 E D, frente a 0.11, 0.16 y 0.29
## por batch means (B = 20). La componente omitida es despreciable y los IC del artículo se mantienen.
args <- commandArgs(TRUE)
simdir <- args[1]; cola <- read.csv(args[2]); tabla <- read.csv(args[3])
fs <- list.files(simdir, pattern = "^sim_D.*\\.rds$", full.names = TRUE)
runs <- list()
for (f in fs) { s <- readRDS(f); for (k in names(s)) runs[[k]] <- c(runs[[k]], list(list(D = s[[k]]$D, Ttot = unname(s[[k]]$Ttot)))) }
## p_blk por lotes: cada realización se divide en B lotes de outages consecutivos
bm <- function(rl, t, B) {
  pb <- c(); w <- c()
  for (r in rl) { n <- length(r$D); id <- cut(seq_len(n), B, labels = FALSE)
    for (b in 1:B) { d <- r$D[id == b]; Tb <- r$Ttot * length(d) / n
      pb <- c(pb, sum(pmax(d - t, 0)) / Tb); w <- c(w, Tb) } }
  est <- sum(pb * w) / sum(w); nb <- length(pb)
  se <- sqrt(sum(w^2 * (pb - est)^2) / sum(w)^2 * nb / (nb - 1))
  c(est = est, se = se, nb = nb)
}
iid <- function(rl, t) { D <- unlist(lapply(rl, `[[`, "D")); Tt <- sum(sapply(rl, `[[`, "Ttot"))
  c(est = sum(pmax(D - t, 0)) / Tt, se = sd(pmax(D - t, 0)) * sqrt(length(D)) / Tt) }
ci <- function(r, est, se) { s <- se / est; r * exp(c(-1, 1) * 1.96 * s) }   # IC log-normal (método delta)
cat("Realizaciones por caso:", sapply(runs, length), "\n")
for (k in names(runs)) { D <- runs[[k]][[1]]$D
  cat(sprintf("%s: autocorrelación lag-1 de D = %.3f, lag-2 = %.3f\n", k, cor(D[-1], D[-length(D)]), cor(D[-(1:2)], D[1:(length(D)-2)]))) }
out <- list()
add <- function(src, P, d0, t, ratio, mult = NA) {
  rl <- runs[[paste(P, d0)]]; a <- iid(rl, t)
  r <- sapply(c(10, 20, 40), function(B) bm(rl, t, B))
  ic <- ci(ratio, a["est"], r["se", 2])   # IC 95% con el error estándar de batch means (B = 20)
  data.frame(tabla = src, P = P, rho0_dB = d0, T_over_ED = mult, T = t, pblk_J = a["est"], se_iid = a["se"],
    se_bm10 = r["se", 1], se_bm20 = r["se", 2], se_bm40 = r["se", 3], rel_se_bm20 = r["se", 2] / a["est"],
    ratio_match = ratio, ci_lo = ic[1], ci_hi = ic[2], row.names = NULL)
}
for (i in seq_len(nrow(tabla))) out[[length(out) + 1]] <- with(tabla[i, ], add("III", P, rho0_dB, T, ratio_match))
for (i in seq_len(nrow(cola))) out[[length(out) + 1]] <- with(cola[i, ], add("cola", P, rho0_dB, T, ratio_match, T_over_ED))
out <- do.call(rbind, out)
write.csv(out, "ic_pblk_resultados.csv", row.names = FALSE)
print(format(out, digits = 3), row.names = FALSE)
sessionInfo()
