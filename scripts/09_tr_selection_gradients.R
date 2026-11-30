#* Transplant: selection gradients at Sussex and Helsinki (Table 3, Fig. 5) ####
#* We use all plants that flowered at each site, ancestors and descendants
#* together. Traits and fitness (capsule number) are divided by their site mean,
#* so gradients are proportional changes in fitness per proportional change in
#* the trait. Flower area is square-root transformed first.
#* Selection is modelled with GAMs (REML), and gradients and their bootstrap
#* SEs come from gsg::gam.gradients (2000 bootstraps, seed 2023, chosen simply
#* because it was the year of the transplant experiment, for reproducibility).
#* We could not estimate selection at Meise (too few flowering plants) or Oulu
#* (capsules did not ripen by the end of experiment).

source("scripts/00_setup.R")

#* The bootstrap is slow, so the results are saved and reused. It only runs if
#* there is no saved file (set rerun_gradients to TRUE to force it).
grad_file <- file.path(mod_dir, "selection_gradients_SUS_HEL.rds")
rerun_gradients <- FALSE

plants <- load_plants(sqrt_area = TRUE)
dat <- list(SUS = meanst_site(plants, "SUS"), HEL = meanst_site(plants, "HEL"))

#* One GAM per site. In Helsinki flowering day has few unique values, so its
#* smooth gets fewer basis functions (k = 6) to avoid overfitting.
gams <- list(
  SUS = gam(fruits_corrected ~ s(length) + s(leaf_pairs) + s(dof) +
              s(diameter) + s(area) + s(flower_total),
            family = gaussian, method = "REML", data = dat$SUS),
  HEL = gam(fruits_corrected ~ s(length) + s(leaf_pairs) + s(dof, k = 6) +
              s(diameter) + s(area) + s(flower_total),
            family = gaussian, method = "REML", data = dat$HEL))

#* Checks that the number of basis functions is large enough
lapply(gams, k.check)

if (rerun_gradients) {
  #* Same seed before each model, so the results do not depend on model order
  sel_grads <- lapply(gams, function(m) {
    set.seed(2023)
    gam.gradients(m, phenotype = traits_sel, n.boot = 2000, standardize = FALSE)
  })
  saveRDS(sel_grads, grad_file)
} else {
  sel_grads <- readRDS(grad_file)
}

#* Directional (B, beta) and quadratic (G, gamma) gradients for each trait
B_G <- lapply(names(sel_grads), function(s) {
  e <- as.data.frame(sel_grads[[s]]$ests)
  data.frame(site = s, Trait = traits_sel,
             estimates.B = e[paste0("B-", traits_sel), "estimates"],
             SE.B = e[paste0("B-", traits_sel), "SE"],
             P.value.B = e[paste0("B-", traits_sel), "P.value"],
             estimates.G = e[paste0("G-", traits_sel), "estimates"],
             SE.G = e[paste0("G-", traits_sel), "SE"],
             P.value.G = e[paste0("G-", traits_sel), "P.value"])
}) %>% bind_rows()

write.csv(B_G, file.path(tab_dir, "Table3_selection_gradients.csv"), row.names = FALSE)

#* Fitness optimum for flower number at Sussex ####
#* We predict fitness along the observed range of flower number, with the other
#* traits at their mean, and take the peak. Mean-standardised values are turned
#* back into flowers per plant by multiplying by the mean flower number.
m <- gams$SUS$model
grid <- data.frame(flower_total = seq(min(m$flower_total), max(m$flower_total),
                                      length.out = 1000))
for (tr in setdiff(traits_sel, "flower_total")) grid[[tr]] <- mean(m[[tr]])
grid$fit <- predict(gams$SUS, newdata = grid)

z_opt <- grid$flower_total[which.max(grid$fit)]
raw_mean <- mean(filter(plants, site == "SUS", flower_total != 0)$flower_total)

write.csv(data.frame(optimum_x_mean = round(z_opt, 2),
                     optimum_flowers = round(z_opt * raw_mean),
                     at_range_edge = z_opt %in% range(m$flower_total),
                     pct_plants_below = round(mean(m$flower_total < z_opt) * 100, 1)),
          file.path(tab_dir, "flower_number_optimum_SUS.csv"), row.names = FALSE)

#* Fig. 5 ####
#* One panel per trait: points are partial residuals, the line is the fitted
#* smooth with its 90% confidence band. Solid lines mark significant selection
#* (p <= 0.1) and dashed lines non-significant selection.
site_cols <- c(SUS = "#D55E00", HEL = "#0072B2")

gam_panel <- function(s) {
  plots <- lapply(seq_along(traits_sel), function(i) {
    tr <- traits_sel[i]
    sm <- smooth_estimates(gams[[s]], select = paste0("s(", tr, ")"))
    pr <- data.frame(x = gams[[s]]$model[[tr]],
                     y = partial_residuals(gams[[s]])[[paste0("s(", tr, ")")]])
    p_b <- B_G$P.value.B[B_G$site == s & B_G$Trait == tr]
    ggplot(sm, aes(.data[[tr]], .estimate)) +
      geom_point(data = pr, aes(x, y), alpha = 0.8, size = 1.5, colour = "grey40") +
      geom_ribbon(aes(ymin = .estimate - qnorm(0.95) * .se,
                      ymax = .estimate + qnorm(0.95) * .se),
                  alpha = 0.2, fill = site_cols[[s]]) +
      geom_line(colour = site_cols[[s]], linewidth = 1.3,
                linetype = ifelse(p_b > 0.1, "dashed", "solid")) +
      #* Axis title without units, and y title only on the left column
      labs(x = gsub(" \\(.*\\)", "", axis_labels[[tr]]),
           y = if (i %% 2 == 1) "Relative fitness" else NULL) +
      ThemeMain
  })
  plot_grid(site_title(site_names[[s]]), wrap_plots(plots, ncol = 2),
            ncol = 1, rel_heights = c(0.05, 1))
}

fig5 <- plot_grid(gam_panel("SUS"), gam_panel("HEL"), nrow = 1,
                  labels = c("(a)", "(b)"), label_size = 14,
                  label_x = 0, hjust = 0, label_y = 1, vjust = 1)

save_plot(fig5, "Fig5_selection_GAMs", width = 10.6, height = 5.3,
          png_px = c(3175, 1589), margin = margin(4, 2, 0, 2))
