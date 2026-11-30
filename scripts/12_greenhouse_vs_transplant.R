#* Greenhouse vs transplant ####
#* Brings the two experiments together in two ways:
#* 
#* 1. Compares the partial correlation matrices from the greenhouse (script 02)
#* and the field (script 07): matrix correlation, one-tailed Mantel test,
#* and the difference delta r = r greenhouse - r field for each trait pair.
#* 
#* 2. Compares how traits responded to warming in the greenhouse (28 vs 16 °C,
#* from script 03) with the direction of selection at Sussex (script 09)
#* (Table S13).

source("scripts/00_setup.R")

#* Correlation matrices ####
#* Reads a saved matrix and puts the trait names back as row names
read_pmat <- function(file) {
  m <- as.matrix(read.csv(file.path(tab_dir, file), check.names = FALSE))
  rownames(m) <- colnames(m)
  m
}
#* The field has no branches, so the greenhouse matrix is reduced to the
#* traits measured in both experiments
pcor_field <- read_pmat("P_matrix_FIML_transplant.csv")
pcor_gh <- read_pmat("P_matrix_FIML_greenhouse.csv")[rownames(pcor_field),
                                                      colnames(pcor_field)]

matrix_r <- cor(pcor_gh[upper.tri(pcor_gh)], pcor_field[upper.tri(pcor_field)])
mantel_res <- mantel(as.dist(pcor_gh), as.dist(pcor_field), permutations = 9999)

capture.output(cat("Matrix correlation r =", round(matrix_r, 3),
                   "; r2 =", round(matrix_r^2, 3), "\n"),
               print(mantel_res),
               file = file.path(tab_dir, "Mantel_test_greenhouse_vs_transplant.txt"))

write.csv(round(pcor_gh - pcor_field, 3),
          file.path(tab_dir, "delta_r_greenhouse_vs_transplant.csv"))

#* Response to warming vs selection at Sussex (Table S13) ####
#* Matches the greenhouse trait names to the transplant ones
gh_to_tr <- c(length = "length", leafpairs = "leaf_pairs", dof = "dof",
              diameter = "diameter", area = "area", flowertotal = "flower_total")

beta_SUS <- read.csv(file.path(tab_dir, "Table3_selection_gradients.csv")) %>%
  filter(site == "SUS") %>%
  dplyr::select(Trait, beta = estimates.B)

#* "Aligned" = warming moves the trait in the same direction as selection.
#* The temperature effect is computed from the unrounded means.
tableS13 <- read.csv(file.path(tab_dir, "greenhouse_means_16_28.csv")) %>%
  filter(trait %in% names(gh_to_tr)) %>%
  mutate(Trait = gh_to_tr[trait]) %>%
  left_join(beta_SUS, by = "Trait") %>%
  transmute(Trait = trait_labels[Trait],
            temperature_effect = round(mean_28 - mean_16, 3),
            mean_16 = round(mean_16, 3),
            mean_28 = round(mean_28, 3),
            response_to_warming = ifelse(mean_28 > mean_16, "Increase", "Decrease"),
            beta_SUS = round(beta, 3),
            direction_of_selection = ifelse(beta > 0, "Increase", "Decrease"),
            aligned = ifelse(response_to_warming == direction_of_selection, "Yes", "No")) %>%
  dplyr::relocate(temperature_effect, .after = mean_28)

write.csv(tableS13, file.path(tab_dir, "TableS13_warming_vs_selection.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
