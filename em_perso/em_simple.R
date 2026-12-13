set.seed(20261212)
n <- 100
z <- ifelse(runif(n) < 0.5, 1, 2)
x <- runif(n, -1, 3)
y <- ifelse(z == 1, 0, 4) + x + rnorm(n)

# Initialisation aux vrais parametres.
proportions <- c(0.5, 0.5)
beta0 <- c(0, 4)
beta1 <- c(1, 1)
sigma <- c(1, 1)

calcul_densites <- function() {
  q <- matrix(0, n, 2)
  for (j in 1:2) {
    mu <- beta0[j] + beta1[j] * x
    q[, j] <- proportions[j] * dnorm(y, mean = mu, sd = sigma[j])
  }
  q
}

q <- calcul_densites()
p0 <- q / rowSums(q)
ancienne_L <- sum(log(rowSums(q)))

for (iteration in 1:2000) {
  # Etape E.
  w <- q / rowSums(q)

  # Etape M.
  for (j in 1:2) {
    poids <- w[, j]
    reg <- lm(y ~ x, weights = poids)
    proportions[j] <- mean(poids)
    beta0[j] <- coef(reg)[1]
    beta1[j] <- coef(reg)[2]
    sigma[j] <- sqrt(sum(poids * residuals(reg)^2) / sum(poids))
  }

  q <- calcul_densites()
  L <- sum(log(rowSums(q)))
  variation <- abs(L - ancienne_L) / (abs(L) + 0.1)
  if (variation < 1e-10) break
  ancienne_L <- L
}

resultat_perso <- data.frame(
  proportion = proportions, constante = beta0,
  pente = beta1, variance = sigma^2)
resultat_perso <- resultat_perso[order(resultat_perso$constante), ]
rownames(resultat_perso) <- NULL
print(resultat_perso, digits = 6)
cat("Nombre de mises a jour :", iteration, "\n")
