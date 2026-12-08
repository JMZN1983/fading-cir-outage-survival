## Figura E[D] vs rho0 (Sec. 6) con (M3) corregido por BGK (m3_sesgo.csv).
## Lee jakes_comparacion_ED.csv (Jakes simulado) y m3_sesgo.csv; OU y ley profunda por fórmula. Solo R base.
fD <- 1; hyst_dB <- 3
kap <- log(2) / uniroot(function(t) besselJ(2 * pi * t, 0) - 0.5, c(1e-6, 0.38))$root
ED_ou <- function(P, r1, r0, kappa)
  integrate(function(z) exp(log(pgamma(z, P)) + lgamma(P) + z - P * log(z)), P * r1, P * r0, rel.tol = 1e-10)$value / (2 * kappa)
ED_jakes_deep <- function(P, r1, r0) {
  n <- 2 * P; a1 <- sqrt(r1 * P); a0 <- sqrt(r0 * P)
  f <- function(b) (sqrt(pmax(a1^2 - b^2, 0)) + sqrt(a0^2 - b^2)) * (n - 1) * b^(n - 2) / a1^(n - 1)
  integrate(f, 0, a1, rel.tol = 1e-10)$value / (pi * fD * sqrt(2) * exp(lgamma((n + 1) / 2) - lgamma(n / 2)))
}
J <- read.csv("jakes_comparacion_ED.csv")
M <- subset(read.csv("m3_sesgo.csv"), model == "M3" & dt == min(dt) & n >= 50 & !is.na(ED_bgk))  # v2: celdas que violan la regla del 30% excluidas
## eje logarítmico con rótulos 10^k (plotmath) y marcas menores
logaxis <- function(side, lim, cex = 1) {
  e <- floor(log10(lim[1])):ceiling(log10(lim[2]))
  axis(side, at = 10^e, labels = as.expression(lapply(e, function(k) bquote(10^.(k)))), las = 1, cex.axis = cex)
  axis(side, at = as.vector(outer(2:9, 10^e)), labels = FALSE, tcl = -0.2)
}
png("fig_ED.png", width = 1600, height = 600, res = 150)
op <- par(mfrow = c(1, 3), mar = c(4.4, 5.0, 2.5, 1), cex.lab = 1.2, cex.axis = 1.1, mgp = c(2.9, 0.8, 0))
g <- seq(-25, 0, by = 0.5)
for (P in c(1, 2, 4)) {
  ou <- sapply(g, function(d) ED_ou(P, 10^((d - hyst_dB) / 10), 10^(d / 10), kap))
  dp <- sapply(g, function(d) ED_jakes_deep(P, 10^((d - hyst_dB) / 10), 10^(d / 10)))
  t <- J[J$P == P, ]; m <- M[M$P == P, ]
  yl <- range(c(ou, dp, t$ED_Jakes, m$ED_bgk), na.rm = TRUE)
  plot(g, ou, log = "y", type = "l", lwd = 2, col = "red", ylim = yl, yaxt = "n",
       xlab = expression(rho[0]~"(dB)"), ylab = expression(E*"["*D*"]"~~"(units of"~1/f[D]*")"),
       main = bquote(italic(P) == .(P)*",  3 dB hysteresis"))
  logaxis(2, yl)
  lines(g, dp, lty = 2, lwd = 2)
  points(t$rho0_dB, t$ED_Jakes, pch = 16)
  if (nrow(m)) points(m$rho0_dB, m$ED_bgk, pch = 2, col = "blue")
  if (P == 1) legend("topleft", bty = "n", cex = 0.95,
    legend = c("OU/CIR exact (C1)", "Jakes deep-fade law", "Jakes simulation", expression("(M3),"~B[phi]==f[D]*", BGK-corrected")),
    col = c("red", "black", "black", "blue"), lty = c(1, 2, NA, NA), pch = c(NA, NA, 16, 2), lwd = c(2, 2, NA, NA))
}
par(op); invisible(dev.off())
print(sessionInfo())
