#* Greenhouse: partial correlations among traits (Fig. S3a) ####
#* We estimate the correlation matrix with Full Information Maximum Likelihood
#* (FIML), to use all available data instead of dropping plants with
#* missing values (e.g. plants that did not flower). Partial correlations then
#* show the association between two traits after accounting for all the others.
#* Flower diameter is left out because it is highly correlated with area and
#* this could cause problems.

source("scripts/00_setup.R")
Hpe.pairwise <- readRDS(file.path(clean_dir, "Hpe_pairwise.rds"))

#* Correlation between flower area and diameter (reported in Methods)
cor.test(Hpe.pairwise$area, Hpe.pairwise$diameter)

pcor_traits <- c(length = "height", leafpairs = "leaf pairs",
                 branches = "branches", dof = "flowering day",
                 area = "flower area", flowertotal = "flower number",
                 capsules = "capsules")

X <- Hpe.pairwise[names(pcor_traits)]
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
pcor_fiml <- -cov2cor(solve(cor_fiml))
diag(pcor_fiml) <- 1

#* p values from a t test, with df = n - 2 - number of traits controlled for
n_df <- nrow(X) - 2 - (length(vars) - 2)
t_stat <- pcor_fiml * sqrt(n_df / (1 - pcor_fiml^2))
p_fiml <- 2 * pt(-abs(t_stat), df = n_df)
diag(p_fiml) <- 0

dimnames(pcor_fiml) <- dimnames(p_fiml) <- list(pcor_traits, pcor_traits)

#* Saved for the comparison with the transplant experiment (script 12)
write.csv(pcor_fiml, file.path(tab_dir, "P_matrix_FIML_greenhouse.csv"),
          row.names = FALSE)

#* Fig. S3a: lower triangle, colour = correlation, stars = significance
plot_corr <- function() {
  corrplot(pcor_fiml, p.mat = p_fiml, method = "color", diag = FALSE,
           type = "lower", tl.srt = 45, tl.cex = 1.6, cl.cex = 1.1,
           col = COL2("RdBu", 200), sig.level = c(0.001, 0.01, 0.05),
           pch.cex = 2.5, insig = "label_sig", pch.col = "grey20",
           tl.col = "black")
}

svg(file.path(fig_dir, "FigS3a_partial_correlations_greenhouse.svg"),
    width = 7.1, height = 7)
plot_corr()
dev.off()

png(file.path(fig_dir, "FigS3a_partial_correlations_greenhouse.png"),
    width = 7.1, height = 7, units = "in", res = 300)
plot_corr()
dev.off()
