source("fonctions_faria.R", encoding = "UTF-8")
dir.create("resultats", showWarnings = FALSE)

# Scenario et graines identiques a la version originale.
M <- 200L
n <- 100L
verite <- verite_faria()
write.csv(data.frame(n = n, replications_prevues = M, verite),
          "resultats/configuration_experience.csv", row.names = FALSE)

parametres <- data.frame()
iterations <- data.frame()
suivi <- data.frame(replication = seq_len(M), reussite = FALSE, message = "")

# Simuler puis ajuster les trois algorithmes sur chaque echantillon.
for (m in seq_len(M)) {
  essai <- tryCatch({
    donnees <- simuler_faria(n, graine = 50000L + m, verite = verite)
    comparer_faria(donnees, verite, graine = 100000L + 10L * m)
  }, error = function(e) e)

  if (inherits(essai, "error")) {
    suivi$message[m] <- conditionMessage(essai)
  } else {
    suivi$reussite[m] <- TRUE
    parametres <- rbind(parametres,
      data.frame(replication = m, table_parametres(essai)))
    iterations <- rbind(iterations,
      data.frame(replication = m, table_iterations(essai)))
  }
  if (m %% 20L == 0L) cat("Replications traitees :", m, "/", M, "\n")
}

write.csv(suivi, "resultats/suivi_200.csv", row.names = FALSE)
if (!any(suivi$reussite)) stop("Aucun essai exploitable ; voir suivi_200.csv.")

# Biais et MSE de chaque parametre.
resume <- data.frame()
for (algo in c("EM", "CEM", "SEM")) {
  for (j in 1:2) {
    lignes <- parametres$algorithme == algo & parametres$groupe == j
    for (nom in c("beta0", "beta1", "sigma2", "pi")) {
      valeurs <- parametres[[nom]][lignes]
      vrai <- verite[[nom]][j]
      erreurs <- valeurs - vrai
      ligne <- data.frame(
        algorithme = algo, groupe = j, parametre = nom,
        vraie_valeur = vrai, estimation_moyenne = mean(valeurs),
        biais = mean(erreurs), mse = mean(erreurs^2),
        repetitions = length(valeurs))
      resume <- rbind(resume, ligne)
    }
  }
}

# Nombre moyen d'iterations et reference du tableau 2.
moyenne_iterations <- aggregate(iterations ~ algorithme, iterations, mean)
names(moyenne_iterations)[2] <- "iterations_moyennes"
moyenne_iterations$interpretation <- ifelse(
  moyenne_iterations$algorithme == "SEM",
  "budget fixe sur EM, pas une convergence de SEM", "arret au seuil relatif")
reference_iterations <- c(EM = 30.03, CEM = 11.07, SEM = NA_real_)
moyenne_iterations$reference_Faria_tableau2 <-
  unname(reference_iterations[moyenne_iterations$algorithme])

write.csv(parametres, "resultats/parametres_200_bruts.csv", row.names = FALSE)
write.csv(iterations, "resultats/iterations_200_brutes.csv", row.names = FALSE)
write.csv(resume, "resultats/biais_mse_200.csv", row.names = FALSE)
write.csv(moyenne_iterations, "resultats/iterations_moyennes_200.csv", row.names = FALSE)
capture.output(sessionInfo(), file = "resultats/session_info_200.txt")

print(moyenne_iterations, digits = 5, row.names = FALSE)
print(resume, digits = 5, row.names = FALSE)
cat("\nEchantillons reussis :", sum(suivi$reussite), "/", M, "\n")
if (!all(suivi$reussite)) {
  warning("Des essais ont echoue. Les moyennes portent sur les essais reussis ; consulter suivi_200.csv.")
}
