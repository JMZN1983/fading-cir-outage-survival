## =====================================================================
##  Graphical abstract (TCOM: obligatorio para la revisión).
##  Panel A: E[D] vs umbral (P = 1, 3 dB histéresis): OU/CIR (C1) ∝ rho0,
##           Jakes (simulación + ley profunda) ∝ sqrt(rho0).
##  Panel B: indisponibilidad p_blk(T) a -20 dB: Jakes simulado (simulación
##           larga, sim_D*.rds de cola_larga.R) vs OU exacto con tres
##           calibraciones. Entradas: jakes_comparacion_ED.csv y la carpeta de
##           duraciones simuladas (argumento; por defecto sims_jakes/).
##  Paleta categórica validada (slots 1-4); identidad también por tipo de
##  línea/marcador y etiquetas directas. Solo R base.
## =====================================================================
hyst_dB <- 3; P <- 1
col <- c(jakes = "#257de0", c1 = "#f47230", match = "#00b894", cross = "#f2a600")
ink <- "#191919"; ink2 <- "#666666"
ED_ou1 <- function(P, r1, r0) integrate(function(z) exp(log(pgamma(z, P)) + lgamma(P) + z - P * log(z)), P * r1, P * r0, rel.tol = 1e-10)$value / 2
ED_jd <- function(P, r1, r0) { n <- 2*P; a1 <- sqrt(r1*P); a0 <- sqrt(r0*P)
  f <- function(b) (sqrt(pmax(a1^2-b^2,0)) + sqrt(a0^2-b^2)) * (n-1) * b^(n-2) / a1^(n-1)
  integrate(f, 0, a1, rel.tol=1e-10)$value / (pi * sqrt(2) * exp(lgamma((n+1)/2) - lgamma(n/2))) }
kap <- log(2) / uniroot(function(t) besselJ(2*pi*t, 0) - 0.5, c(1e-6, 0.38))$root

J <- read.csv("jakes_comparacion_ED.csv"); J <- J[J$P == P & !is.na(J$ED_Jakes), ]
args <- commandArgs(TRUE); simdir <- if (length(args)) args[1] else "sims_jakes"
src <- readLines("aplicacion_bloque.R"); eval(parse(text = src[1:92]))   # funciones OU exactas
kapC1 <- kap
fs <- list.files(simdir, pattern = "^sim_D.*\\.rds$", full.names = TRUE)
D <- numeric(0); Tt <- 0
for (f in fs) { s <- readRDS(f)[["1 -20"]]; if (!is.null(s)) { D <- c(D, s$D); Tt <- Tt + s$Ttot } }
stopifnot(nrow(J) > 0, length(D) > 1e5)
Tf <- c(0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5)
pJ <- sapply(Tf, function(x) sum(pmax(D - x, 0)) / Tt)
pou <- function(P, d0, k) { r0 <- 10^(d0/10); r1 <- 10^((d0 - hyst_dB)/10)
  mu <- 1 / (ED_ou(P, r1, r0, k) + EU_ou(P, r1, r0, k)); mu * excess_hyb(Tf, P, r1, r0, k, eig_ou(P, r1, r0, k)) }
r0 <- 0.01; r1 <- 10^(-2.3)
k20 <- ED_ou(P, r1, r0, 1) / mean(D)                        # ajustado a -20 dB
s10 <- NULL; for (f in fs) { s <- readRDS(f)[["1 -10"]]; if (!is.null(s)) s10 <- s }
stopifnot(!is.null(s10))
k10 <- ED_ou(P, 10^(-1.3), 0.1, 1) / mean(s10$D)            # ajustado a -10 dB
pM <- pou(P, -20, k20); pX <- pou(P, -20, k10); pC <- pou(P, -20, kapC1)
cat(sprintf("kappa: C1 %.3f, match(-20) %.4f, match(-10) %.4f\n", kapC1, k20, k10))
print(data.frame(T = Tf, Jakes = pJ, match = pM, cross = pX, C1 = pC, ratio_match = pM / pJ, factor_cross = pJ / pX))

dB <- seq(-30, 0, by = 0.5)
ou <- sapply(dB, function(d) ED_ou1(P, 10^((d - hyst_dB)/10), 10^(d/10)) / kap)
jd <- sapply(dB, function(d) ED_jd(P, 10^((d - hyst_dB)/10), 10^(d/10)))

## eje logarítmico con rótulos 10^k (plotmath) y marcas menores
logaxis <- function(side, lim, cex = 1) {
  e <- floor(log10(lim[1])):ceiling(log10(lim[2]))
  axis(side, at = 10^e, labels = as.expression(lapply(e, function(k) bquote(10^.(k)))), las = 1, cex.axis = cex)
  axis(side, at = as.vector(outer(2:9, 10^e)), labels = FALSE, tcl = -0.2)
}
png("../figuras/graphical_abstract.png", width = 2400, height = 1000, res = 220)
op <- par(mfrow = c(1, 2), mar = c(4.2, 4.6, 3.2, 1), col.axis = ink2, col.lab = ink, fg = ink2, family = "sans")
## Panel A
plot(dB, jd, log = "y", type = "n", ylim = c(1e-4, 1), xlim = c(-30, 0), xlab = expression("threshold " * rho[0] * " (dB)"),
     ylab = expression("mean outage duration  " * E * "[" * D * "]" %.% f[D]), las = 1, yaxt = "n")
logaxis(2, c(1e-4, 1))
abline(h = 10^(-4:0), col = "#e6e6e6", lwd = 1); abline(v = seq(-30, 0, 10), col = "#e6e6e6", lwd = 1)
lines(dB, jd, col = col["jakes"], lwd = 2, lty = 2)
points(J$rho0_dB, J$ED_Jakes, pch = 16, col = col["jakes"], cex = 1.2)
lines(dB, ou, col = col["c1"], lwd = 2)
text(-29.5, 0.075, expression("band-limited (Jakes):  " %prop% sqrt(rho[0])), adj = 0, col = ink, cex = 0.85)
text(-17, 1.6e-4, expression("diffusive (SDE/CIR):  " %prop% rho[0]), adj = 0, col = ink, cex = 0.85)
mtext("A. Two scaling laws", side = 3, line = 1.2, adj = 0, col = ink, font = 2)
legend("topleft", bty = "n", cex = 0.75, text.col = ink,
       legend = c("Jakes, simulation", "Jakes, deep-fade law (Thm.)", "OU/CIR exact (coherence-time calibration)"),
       col = col[c("jakes", "jakes", "c1")], lty = c(NA, 2, 1), pch = c(16, NA, NA), lwd = 2)
## Panel B
fl <- function(y) ifelse(y < 1e-8, NA, y)
plot(Tf, fl(pJ), log = "xy", type = "n", ylim = c(1e-8, 2e-2), xlab = expression("survival time  " * italic(T) %.% f[D]),
     ylab = expression("unavailability  " * p[blk](italic(T))), las = 1, yaxt = "n", xaxt = "n")
logaxis(2, c(1e-8, 1e-2))
xt <- c(0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5); axis(1, at = xt, labels = format(xt, drop0trailing = TRUE, scientific = FALSE))
abline(h = 10^(-8:-2), col = "#e6e6e6", lwd = 1)
lines(Tf, fl(pJ), col = col["jakes"], lwd = 2, lty = 2); points(Tf, pJ, pch = 16, col = col["jakes"], cex = 1.2)
lines(Tf, fl(pM), col = col["match"], lwd = 2, lty = 1); points(Tf, fl(pM), pch = 17, col = col["match"], cex = 1.1)
lines(Tf, fl(pX), col = col["cross"], lwd = 2, lty = 4); points(Tf, fl(pX), pch = 15, col = col["cross"], cex = 1.1)
lines(Tf, fl(pC), col = col["c1"], lwd = 2, lty = 1); points(Tf, fl(pC), pch = 1, col = col["c1"], cex = 1.1)
text(0.0108, 7e-7, expression("then < " * 10^-9), adj = 0, col = ink, cex = 0.72)
mtext(expression(bold("B. Survival-time unavailability, ") * bold(rho[0] == -20~"dB")), side = 3, line = 1.2, adj = 0, col = ink)
legend("bottomleft", bty = "n", cex = 0.72, text.col = ink,
       legend = c("Jakes (band-limited)", expression("OU matched at"~-20~"dB: conservative, then too low"),
                  expression("OU matched at"~-10~"dB:"~"">=18 %*% ""~"too low for"~italic(T) >= 0.1/f[D]), "OU, coherence-time calibration"),
       col = col[c("jakes", "match", "cross", "c1")], lty = c(2, 1, 4, 1), pch = c(16, 17, 15, 1), lwd = 2)
par(op); invisible(dev.off())
cat("graphical_abstract.png written\n"); print(sessionInfo())
