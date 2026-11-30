#* Transplant: selection on ancestors and descendants separately (Fig. S2) ####
#* Same approach as script 09, but fitted separately for ancestral and
#* descendant plants. Sample sizes are smaller, especially for ancestral plants
#* in Helsinki, so these results only appear in the Supporting Information.

source("scripts/00_setup.R")

#* The bootstrap is slow, so the results are saved and reused. It only runs if
#* there is no saved file (set rerun_gradients to TRUE to force it).
grad_file <- file.path(mod_dir, "selection_gradients_anc_desc_SUS_HEL.rds")
rerun_gradients <- FALSE

plants <- load_plants(sqrt_area = TRUE)

#* Mean-standardised data for each site and temporal origin
dat <- list()
for (s in c("SUS", "HEL")) for (tm in c("ancestral", "descendant")) {
  dat[[paste(s, tm, sep = "_")]] <- meanst_site(filter(plants, time == tm), s)
}

#* Fewer basis functions (k) where the smaller samples would otherwise overfit
gams <- list(
  SUS_ancestral = gam(fruits_corrected ~ s(length, k = 10) + s(leaf_pairs, k = 6) +
                        s(dof, k = 10) + s(diameter, k = 10) + s(area, k = 10) +
                        s(flower_total, k = 10),
                      family = gaussian, method = "REML", data = dat$SUS_ancestral),
  SUS_descendant = gam(fruits_corrected ~ s(length) + s(leaf_pairs) + s(dof) +
                         s(diameter) + s(area) + s(flower_total),
                       family = gaussian, method = "REML", data = dat$SUS_descendant),
  HEL_ancestral = gam(fruits_corrected ~ s(length, k = 8) + s(leaf_pairs, k = 8) +
                        s(dof, k = 3) + s(diameter, k = 10) + s(area, k = 10) +
                        s(flower_total, k = 10),
                      family = gaussian, method = "REML", data = dat$HEL_ancestral),
  HEL_descendant = gam(fruits_corrected ~ s(length) + s(leaf_pairs) + s(dof, k = 6) +
                         s(diameter) + s(area) + s(flower_total),
                       family = gaussian, method = "REML", data = dat$HEL_descendant))

#* Sample sizes and basis dimension checks
sapply(dat, nrow)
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

#* Directional gradients (beta) for each site and temporal origin
B_anc_desc <- lapply(names(sel_grads), function(g) {
  e <- as.data.frame(sel_grads[[g]]$ests)
  data.frame(group = g, Trait = traits_sel,
             estimates.B = e[paste0("B-", traits_sel), "estimates"],
             SE.B = e[paste0("B-", traits_sel), "SE"],
             P.value.B = e[paste0("B-", traits_sel), "P.value"])
}) %>%
  bind_rows() %>%
  separate(group, into = c("site", "time"), sep = "_")

write.csv(B_anc_desc, file.path(tab_dir, "selection_gradients_anc_desc.csv"),
          row.names = FALSE)

#* Fig. S2 ####
#* Like Fig. 5, with ancestors and descendants in different colours in the same
#* panel. Solid lines mark significant selection (p <= 0.1).
gam_panel <- function(s) {
  plots <- lapply(seq_along(traits_sel), function(i) {
    tr <- traits_sel[i]
    #* Fitted smooth and partial residuals for each temporal origin
    sm <- lapply(c("ancestral", "descendant"), function(tm) {
      g <- gams[[paste(s, tm, sep = "_")]]
      p_b <- B_anc_desc$P.value.B[B_anc_desc$site == s & B_anc_desc$time == tm &
                                    B_anc_desc$Trait == tr]
      list(est = mutate(smooth_estimates(g, select = paste0("s(", tr, ")")),
                        time = tm, lt = ifelse(p_b <= 0.1, "solid", "dashed")),
           res = data.frame(x = g$model[[tr]], time = tm,
                            y = partial_residuals(g)[[paste0("s(", tr, ")")]]))
    })
    est <- bind_rows(lapply(sm, `[[`, "est"))
    res <- bind_rows(lapply(sm, `[[`, "res"))
    ggplot(est, aes(.data[[tr]], .estimate, colour = time, fill = time)) +
      geom_point(data = res, aes(x, y), alpha = 0.5, size = 1.5) +
      geom_ribbon(aes(ymin = .estimate - qnorm(0.95) * .se,
                      ymax = .estimate + qnorm(0.95) * .se),
                  alpha = 0.15, colour = NA) +
      geom_line(aes(linetype = lt), linewidth = 1.2) +
      scale_linetype_identity() +
      scale_colour_manual(values = time_colors, name = "Temporal origin") +
      scale_fill_manual(values = time_colors, guide = "none") +
      labs(x = gsub(" \\(.*\\)", "", axis_labels[[tr]]),
           y = if (i %% 2 == 1) "Relative fitness" else NULL) +
      ThemeMain
  })
  title <- ggdraw() + draw_label(site_names[[s]], fontface = "bold", size = 14,
                                 hjust = 0.5, y = 0.65)
  plot_grid(title, wrap_plots(plots, ncol = 2), ncol = 1, rel_heights = c(0.09, 1))
}

#* One shared legend below both sites, taken from a small dummy plot
legend_time <- get_legend(
  ggplot(data.frame(x = 1:2, y = 1:2, time = names(time_colors)),
         aes(x, y, colour = time)) +
    geom_point(size = 3) +
    scale_colour_manual(values = time_colors, name = "Temporal origin") +
    theme_void() +
    theme(legend.position = "bottom", legend.title = element_text(size = 14),
          legend.text = element_text(size = 13)))

figS2 <- plot_grid(
  plot_grid(gam_panel("SUS"), gam_panel("HEL"), nrow = 1,
            labels = c("(a)", "(b)"), label_size = 14,
            label_x = 0, hjust = 0, label_y = 1),
  legend_time, ncol = 1, rel_heights = c(1, 0.06))

save_plot(figS2, "FigS2_selection_GAMs_anc_desc", width = 10.6, height = 5.3,
          png_px = c(3175, 1589), margin = margin(21, 2, 0, 2))
