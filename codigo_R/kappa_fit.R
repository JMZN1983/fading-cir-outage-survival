## Calibración más favorable al modelo OU: kappa elegido para igualar E[D] de Jakes (simulado) a 0 dB,
## y sensibilidad a la histéresis (ley profunda de Jakes vs OU, C1). Solo R base.
hyst_dB <- 3
ED_ou1 <- function(P, r1, r0) integrate(function(z) exp(log(pgamma(z, P)) + lgamma(P) + z - P * log(z)), P * r1, P * r0, rel.tol = 1e-10)$value / 2
ED_jd <- function(P, r1, r0) { n <- 2*P; a1 <- sqrt(r1*P); a0 <- sqrt(r0*P)
  f <- function(b) (sqrt(pmax(a1^2-b^2,0)) + sqrt(a0^2-b^2)) * (n-1) * b^(n-2) / a1^(n-1)
  integrate(f, 0, a1, rel.tol=1e-10)$value / (pi * sqrt(2) * exp(lgamma((n+1)/2) - lgamma(n/2))) }
J <- read.csv("jakes_comparacion_ED.csv")
cat("== kappa ajustado a E[D]_Jakes(0 dB) ==\n")
for (P in c(1, 2, 4)) {
  t <- J[J$P == P & !is.na(J$ED_Jakes), ]
  k0 <- ED_ou1(P, 10^(-hyst_dB/10), 1) / t$ED_Jakes[t$rho0_dB == 0]
  r <- sapply(t$rho0_dB, function(d) ED_ou1(P, 10^((d-hyst_dB)/10), 10^(d/10)) / k0) / t$ED_Jakes
  cat(sprintf("P=%d kappa_fit=%.3f f_D ; ratio OU/Jakes at %s dB: %s\n", P, k0, paste(t$rho0_dB, collapse=","), paste(round(r,3), collapse=" ")))
}
kap <- log(2) / uniroot(function(t) besselJ(2*pi*t, 0) - 0.5, c(1e-6, 0.38))$root
cat("\n== Sensibilidad a la histeresis (P=1, C1): ratio OU / ley profunda Jakes ==\n")
for (h in c(1, 3, 6)) cat(sprintf("h=%d dB: %s  (rho0 = -20,-15,-10 dB)\n", h,
  paste(round(sapply(c(-20,-15,-10), function(d) ED_ou1(1, 10^((d-h)/10), 10^(d/10))/kap / ED_jd(1, 10^((d-h)/10), 10^(d/10))), 4), collapse=" ")))
print(sessionInfo())
