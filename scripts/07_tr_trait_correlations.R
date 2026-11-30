#* Transplant: partial correlations among traits (Fig. S3b) ####
#* Same approach as script 02, using the Sussex populations at all sites.
#* Flower diameter is left out because it is highly correlated with area.

source("scripts/00_setup.R")
plants.from.SUS <- load_plants() %>% filter(pop %in% c("C3", "C4", "C5"))

#* Correlation between flower area and diameter (reported in the Methods)
cor.test(plants.from.SUS$area, plants.from.SUS$diameter)

pcor_traits <- c(length = "height", leaf_pairs = "leaf pairs",
                 dof = "flowering day", area = "flower area",
                 flower_total = "flower number", fruits_corrected = "capsules")

X <- plants.from.SUS[names(pcor_traits)]
vars <- gsub(" ", "_", pcor_traits)
colnames(X) <- vars

#* Saturated model: every variance and covariance is estimated freely
model_sat <- paste(
  paste(vars, "~~", vars, collapse = "\n"),
  paste(apply(combn(vars, 2), 2, paste, collapse = " ~~ "), collapse = "\n"),
  sep = "\n")

fit_fiml <- sem(model_sat, data = X, missing = "fiml", estimator = "ML")

#* Partial correlations from the inverse of the correlation matrix
cor_fiml  <- cov2cor(lavInspect(fit_fiml, "cov.ov"))
pcor_field <- -cov2cor(solve(cor_fiml))
diag(pcor_field) <- 1

#* p values from a t test, with df = n - 2 - number of traits controlled for
n_df <- nrow(X) - 2 - (length(vars) - 2)
t_stat <- pcor_field * sqrt(n_df / (1 - pcor_field^2))
p_field <- 2 * pt(-abs(t_stat), df = n_df)
diag(p_field) <- 0

dimnames(pcor_field) <- dimnames(p_field) <- list(pcor_traits, pcor_traits)

#* Saved for the comparison with the greenhouse (script 12)
write.csv(pcor_field, file.path(tab_dir, "P_matrix_FIML_transplant.csv"),
          row.names = FALSE)

#* Fig. S3b: lower triangle, colour = correlation, stars = significance
plot_corr <- function() {
  corrplot(pcor_field, p.mat = p_field, method = "color", diag = FALSE,
           type = "lower", tl.srt = 45, tl.cex = 1.6, cl.cex = 1.1,
           col = COL2("RdBu", 200), sig.level = c(0.001, 0.01, 0.05),
           pch.cex = 2.5, insig = "label_sig", pch.col = "grey20",
           tl.col = "black")
}

svg(file.path(fig_dir, "FigS3b_partial_correlations_transplant.svg"),
    width = 7.1, height = 7)
plot_corr()
dev.off()

png(file.path(fig_dir, "FigS3b_partial_correlations_transplant.png"),
    width = 7.1, height = 7, units = "in", res = 300)
plot_corr()
dev.off()
