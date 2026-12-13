dir.create("resultats/comparaison", recursive = TRUE, showWarnings = FALSE)
notre <- read.csv("resultats/biais_mse_200.csv", stringsAsFactors = FALSE)
brut <- read.csv("resultats/parametres_200_bruts.csv", stringsAsFactors = FALSE)
ref <- read.csv("references/faria_tableau4_n100_pi050.csv", stringsAsFactors = FALSE)
config <- read.csv("resultats/configuration_experience.csv")

# Verifier que les simulations correspondent au scenario de reference.
colonnes_config <- c("n", "replications_prevues", "pi", "beta0", "beta1", "sigma2")
stopifnot(nrow(config) == 2L, all(colonnes_config %in% names(config)),
          all(config$n == 100), all(config$replications_prevues == 200),
          all(config$pi == 0.5), identical(as.numeric(config$beta0), c(0, 4)),
          all(config$beta1 == 1), all(config$sigma2 == 1))

# Reunir les resultats de Faria et ceux de la simulation.
cle <- c("algorithme", "groupe", "parametre")
stopifnot(!anyDuplicated(notre[cle]), !anyDuplicated(ref[cle]))
comparaison <- merge(ref, notre, by = cle, suffixes = c("_faria", "_notre"))
stopifnot(nrow(comparaison) == 24L,
          all(comparaison$vraie_valeur_faria == comparaison$vraie_valeur_notre))
names(comparaison)[names(comparaison) == "biais"] <- "biais_notre"
names(comparaison)[names(comparaison) == "mse"] <- "mse_notre"
comparaison$ecart_biais <- comparaison$biais_notre - comparaison$biais_faria
comparaison$ecart_mse <- comparaison$mse_notre - comparaison$mse_faria
comparaison$rapport_mse <- comparaison$mse_notre / comparaison$mse_faria
comparaison$mcse_biais_notre <- NA_real_
comparaison$mcse_mse_notre <- NA_real_

# Incertitude Monte-Carlo de nos biais et MSE.
for (i in seq_len(nrow(comparaison))) {
  ligne <- comparaison[i, ]
  selection <- brut$algorithme == ligne$algorithme & brut$groupe == ligne$groupe
  erreurs <- brut[[ligne$parametre]][selection] - ligne$vraie_valeur_notre
  stopifnot(length(erreurs) == ligne$repetitions,
            abs(mean(erreurs) - ligne$biais_notre) < 1e-12,
            abs(mean(erreurs^2) - ligne$mse_notre) < 1e-12)
  comparaison$mcse_biais_notre[i] <- sd(erreurs) / sqrt(length(erreurs))
  comparaison$mcse_mse_notre[i] <- sd(erreurs^2) / sqrt(length(erreurs))
}
ordre <- order(comparaison$groupe,
  match(comparaison$parametre, c("beta0", "beta1", "sigma2", "pi")),
  match(comparaison$algorithme, c("EM", "CEM", "SEM")))
comparaison <- comparaison[ordre, ]
write.csv(comparaison, "resultats/comparaison/comparaison_complete_tableau4.csv",
          row.names = FALSE)

# Comparer CEM et EM sur les memes echantillons.
apparie <- data.frame()
for (j in 1:2) {
  em <- brut[brut$algorithme == "EM" & brut$groupe == j, ]
  cem <- brut[brut$algorithme == "CEM" & brut$groupe == j, ]
  em <- em[order(em$replication), ]
  cem <- cem[order(cem$replication), ]
  stopifnot(identical(em$replication, cem$replication))
  for (nom in c("beta0", "beta1", "sigma2", "pi")) {
    vrai <- ref$vraie_valeur[ref$algorithme == "EM" &
                            ref$groupe == j & ref$parametre == nom]
    differences <- (cem[[nom]] - vrai)^2 - (em[[nom]] - vrai)^2
    mcse <- sd(differences) / sqrt(length(differences))
    ligne <- data.frame(groupe = j, parametre = nom,
      difference_MSE_CEM_moins_EM = mean(differences),
      erreur_standard_MC = mcse,
      borne_basse_approx95 = mean(differences) - 1.96 * mcse,
      borne_haute_approx95 = mean(differences) + 1.96 * mcse,
      repetitions = length(differences))
    apparie <- rbind(apparie, ligne)
  }
}
write.csv(apparie, "resultats/comparaison/differences_appariees_CEM_EM.csv",
          row.names = FALSE)

# Extraire les valeurs pour les graphiques.
couleurs <- c("#9BA8B7", "#1768A6")
algos <- c("EM", "CEM", "SEM")
extraire <- function(j, nom, mesure = "mse") {
  z <- comparaison[comparaison$groupe == j & comparaison$parametre == nom, ]
  z <- z[match(algos, z$algorithme), ]
  rbind(Faria = z[[paste0(mesure, "_faria")]],
        `Notre simulation` = z[[paste0(mesure, "_notre")]])
}

dessiner_mse <- function(parametres, groupes, titres, disposition) {
  anciens <- par(mfrow = disposition, mar = c(3.2, 4.5, 3.2, 1.0),
                 oma = c(0, 0, 2.6, 0), family = "sans")
  on.exit(par(anciens))
  for (i in seq_along(parametres)) {
    valeurs <- extraire(groupes[i], parametres[i])
    barplot(valeurs, beside = TRUE, names.arg = algos, col = couleurs, border = NA,
            main = titres[i], ylab = "MSE", ylim = c(0, max(valeurs) * 1.3),
            cex.names = 1.1, cex.axis = 1.0)
    if (i == 1L) {
      legend("topright", legend = rownames(valeurs), fill = couleurs,
             bty = "n", cex = 0.9)
    }
  }
  mtext("Deux droites paralleles, n = 100, proportions 0.5 / 0.5, depart vrai, 200 repetitions",
        outer = TRUE, side = 3, line = 0.8, cex = 1.0)
}

dessiner_biais <- function() {
  anciens <- par(mfrow = c(2, 4), mar = c(3.2, 4.2, 3.2, 1), oma = c(0, 0, 2.5, 0))
  on.exit(par(anciens))
  noms <- c(beta0 = "Constante", beta1 = "Pente", sigma2 = "Variance", pi = "Proportion")
  for (j in 1:2) {
    for (nom in names(noms)) {
      valeurs <- extraire(j, nom, "biais")
      bornes <- range(c(valeurs, 0))
      marge <- max(diff(bornes) * 0.25, 0.001)
      barplot(valeurs, beside = TRUE, names.arg = algos, col = couleurs, border = NA,
              main = paste(noms[nom], "du groupe", j), ylab = "Biais",
              ylim = bornes + c(-marge, marge))
      abline(h = 0, col = "#17233A")
      if (j == 1 && nom == "beta0") {
        legend("topright", legend = rownames(valeurs), fill = couleurs,
               bty = "n", cex = 0.8)
      }
    }
  }
  mtext("Biais signe : une valeur negative correspond a une sous-estimation",
        outer = TRUE, side = 3, line = 0.8)
}

# Enregistrer chaque graphique en PNG et en PDF.
noms_graphes <- c("mse_coefficients", "mse_variances",
                 "mse_tous_parametres", "biais_tous_parametres")
largeurs <- c(12, 12, 17, 17)
hauteurs <- c(7, 4.8, 7.5, 7.5)
for (i in seq_along(noms_graphes)) {
  for (format in c("png", "pdf")) {
    fichier <- paste0("resultats/comparaison/", noms_graphes[i], ".", format)
    if (format == "png") {
      png(fichier, width = largeurs[i] * 180, height = hauteurs[i] * 180, res = 180)
    } else {
      pdf(fichier, width = largeurs[i], height = hauteurs[i])
    }

    if (i == 1) {
      dessiner_mse(c("beta0", "beta1", "beta0", "beta1"), c(1, 1, 2, 2),
        c("Constante du groupe 1", "Pente du groupe 1",
          "Constante du groupe 2", "Pente du groupe 2"), c(2, 2))
    } else if (i == 2) {
      dessiner_mse(c("sigma2", "sigma2"), c(1, 2),
        c("Variance du groupe 1", "Variance du groupe 2"), c(1, 2))
    } else if (i == 3) {
      dessiner_mse(rep(c("beta0", "beta1", "sigma2", "pi"), 2),
        rep(1:2, each = 4),
        paste(rep(c("Constante", "Pente", "Variance", "Proportion"), 2),
              "du groupe", rep(1:2, each = 4)), c(2, 4))
    } else {
      dessiner_biais()
    }
    dev.off()
  }
}

presentation <- comparaison[, c("algorithme", "groupe", "parametre",
  "biais_faria", "biais_notre", "mse_faria", "mse_notre")]
write.csv(presentation, "resultats/comparaison/tableau_pour_slides.csv", row.names = FALSE)
print(presentation, digits = 5, row.names = FALSE)
cat("Comparaison terminée : résultats dans resultats/comparaison/.\n")