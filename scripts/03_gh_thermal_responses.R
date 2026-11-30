#* Greenhouse: thermal responses of ancestors and descendants ####
#* How do traits respond to temperature, and do ancestors and descendants
#* differ?
#* This script runs the MANOVA (Table S3), the mixed models (Table 1),
#* descriptive statistics (Table S4) and post hoc comparisons (Tables S5 and S6),
#* and makes Figs 2, S4 and S5. All traits are on their original scales.

source("scripts/00_setup.R")
Hpe.pairwise <- readRDS(file.path(clean_dir, "Hpe_pairwise.rds"))

#* MANOVA (Table S3) ####
manova_gh <- manova(as.matrix(Hpe.pairwise[traits_all]) ~ treat * time,
                    data = Hpe.pairwise)
capture.output(summary(manova_gh, test = "Pillai"),
               file = file.path(tab_dir, "TableS3_MANOVA_greenhouse.txt"))

#* Mixed models (Table 1) ####
#* One model per trait: temperature, temporal origin and their interaction,
#* with population and growth room as random effects
models <- lapply(setNames(traits_all, traits_all), function(tr) {
  lmer(as.formula(paste0(tr, " ~ treat * time + (1|pop) + (1|chamber)")),
       data = Hpe.pairwise)
})

#* F and p values from each model, plus FDR-corrected p values across traits
table1 <- lapply(traits_all, function(tr) {
  a <- anova(models[[tr]])
  data.frame(Trait = trait_labels[[tr]],
             F_treat = a["treat", "F value"], p_treat = a["treat", "Pr(>F)"],
             F_time = a["time", "F value"], p_time = a["time", "Pr(>F)"],
             F_treat_time = a["treat:time", "F value"],
             p_treat_time = a["treat:time", "Pr(>F)"])
}) %>%
  bind_rows() %>%
  mutate(across(starts_with("p_"), ~ p.adjust(.x, method = "fdr"),
                .names = "{.col}_fdr")) %>%
  relocate(p_treat_fdr, .after = p_treat) %>%
  relocate(p_time_fdr, .after = p_time) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

write.csv(table1, file.path(tab_dir, "Table1_LMM_treat_time_greenhouse.csv"),
          row.names = FALSE)

#* Descriptive statistics per temporal origin (Table S4) ####
tableS4 <- Hpe.pairwise %>%
  group_by(time) %>%
  summarise(across(all_of(traits_all),
                   list(Mean = ~ mean(.x, na.rm = TRUE),
                        SD   = ~ sd(.x, na.rm = TRUE),
                        Var  = ~ var(.x, na.rm = TRUE)),
                   .names = "{.col}__{.fn}")) %>%
  pivot_longer(-time, names_to = c("Trait", ".value"), names_sep = "__") %>%
  pivot_wider(names_from = time, values_from = c(Mean, SD, Var)) %>%
  mutate(Trait = trait_labels[Trait],
         across(where(is.numeric), ~ round(.x, 2)))

write.csv(tableS4, file.path(tab_dir, "TableS4_descriptive_stats_greenhouse.csv"),
          row.names = FALSE)

#* Post hoc comparisons within each temperature (Tables S5 and S6) ####
#* Marginal means per temporal origin and temperature, and the difference
#* descendant - ancestral (so positive values mean larger in descendants)
emms <- lapply(models, function(m) emmeans(m, ~ time | treat))
contrasts_desc_anc <- lapply(emms, function(e) as.data.frame(pairs(e, reverse = TRUE)))

#* Significance stars. With dot = TRUE, p < 0.1 gets a dot and the rest "ns"
#* (used in the figures)
sig_stars <- function(p, dot = FALSE) {
  case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*",
            dot & p < 0.1 ~ "·", dot ~ "ns", TRUE ~ "")
}

#* Table S5: difference +/- SE with stars. Stars use the unrounded p values.
tableS5 <- bind_rows(contrasts_desc_anc, .id = "trait") %>%
  mutate(Trait = trait_labels[trait],
         est_se = paste0(sprintf("%.2f", estimate), " +/- ", sprintf("%.2f", SE),
                         sig_stars(p.value))) %>%
  dplyr::select(Trait, treat, est_se) %>%
  pivot_wider(names_from = treat, values_from = est_se)

write.csv(tableS5, file.path(tab_dir, "TableS5_posthoc_desc_anc_greenhouse.csv"),
          row.names = FALSE)

#* Table S6: marginal means and the full comparison. The comparison is written
#* only on the ancestral row of each temperature.
tableS6 <- lapply(traits_all, function(tr) {
  as.data.frame(emms[[tr]]) %>%
    dplyr::select(treat, time, emmean, SE, df, lower.CL, upper.CL) %>%
    left_join(contrasts_desc_anc[[tr]] %>%
                dplyr::select(treat, diff = estimate, SE_diff = SE,
                              df_diff = df, t.ratio, p.value),
              by = "treat") %>%
    mutate(across(c(diff, SE_diff, df_diff, t.ratio, p.value),
                  ~ ifelse(time == "descendant", NA, .x)),
           Trait = trait_labels[[tr]])
}) %>%
  bind_rows() %>%
  relocate(Trait) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

write.csv(tableS6, file.path(tab_dir, "TableS6_emmeans_contrasts_greenhouse.csv"),
          row.names = FALSE)

#* Mean trait values at 16 and 28 °C ####
#* Average of the ancestral and descendant means, used for Table S13 (script 12)
temp_means <- lapply(traits_all, function(tr) {
  m <- tapply(Hpe.pairwise[[tr]], list(Hpe.pairwise$treat, Hpe.pairwise$time),
              mean, na.rm = TRUE)
  data.frame(trait = tr, mean_16 = mean(m["16", ]), mean_28 = mean(m["28", ]))
}) %>% bind_rows()

write.csv(temp_means, file.path(tab_dir, "greenhouse_means_16_28.csv"),
          row.names = FALSE)

#* Fig. 2: reaction norms ####
#* Thin lines are accession means, thick lines the mean per temporal origin
acc_means <- Hpe.pairwise %>%
  group_by(treat, time, accession) %>%
  summarise(across(all_of(traits_all), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
grand_means <- Hpe.pairwise %>%
  group_by(treat, time) %>%
  summarise(across(all_of(traits_all), ~ mean(.x, na.rm = TRUE)), .groups = "drop")

rn_plots <- lapply(seq_along(traits_all), function(i) {
  tr <- traits_all[i]
  p <- ggplot(mapping = aes(x = treat, y = .data[[tr]], colour = time)) +
    geom_line(data = acc_means, aes(group = accession), alpha = 0.3, linewidth = 0.5) +
    geom_line(data = grand_means, aes(group = time), linewidth = 1.5) +
    geom_point(data = grand_means, size = 2) +
    scale_colour_manual(values = time_colors, name = "Temporal origin") +
    labs(x = "treatment (°C)", y = axis_labels[[tr]]) +
    theme_gh(text = 14, title = 17)
  #* x-axis title only on the bottom row
  if (i <= 6) p <- p + theme(axis.title.x = element_blank())
  p
})

fig2 <- wrap_plots(rn_plots, ncol = 3) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom",
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 18),
        legend.key.size = unit(1.5, "cm"))

save_plot(fig2, "Fig2_reaction_norms", width = 10, height = 8.5,
          png_px = c(3450, 2350))

#* Fig. S4: trait means of each population by year of collection ####
#* Each line joins the ancestral (square) and descendant (triangle) accession
pop_colors_gh <- RColorBrewer::brewer.pal(nlevels(Hpe.pairwise$pop), "Set2")
y_labels <- axis_labels
y_labels["area"] <- list(expression("flower area (mm"^2*")"))

div_plots <- lapply(seq_along(traits_all), function(i) {
  tr <- traits_all[i]
  df <- Hpe.pairwise %>%
    group_by(pop, time) %>%
    summarise(mean_trait = mean(.data[[tr]], na.rm = TRUE),
              collection = 2022 - mean(age, na.rm = TRUE), .groups = "drop")
  p <- ggplot(df, aes(collection, mean_trait, colour = pop, group = pop)) +
    geom_point(aes(shape = time), size = 4.5) +
    geom_line(linewidth = 1.1) +
    scale_x_continuous(breaks = c(1984, 1991, 1999, 2007, 2014, 2021)) +
    scale_colour_manual(values = pop_colors_gh) +
    scale_shape_manual(values = c(ancestral = 15, descendant = 17)) +
    labs(x = "year of collection", y = y_labels[[tr]]) +
    theme_gh(text = 14, title = 17) +
    theme(axis.text.x = element_text(size = 18),
          axis.text.y = element_text(size = 18),
          axis.title.x = element_text(size = 21, margin = margin(t = 10)),
          axis.title.y = element_text(size = 21))
  if (i <= 6) p <- p + theme(axis.title.x = element_blank())
  p
})

#* The legends are drawn as separate small plots and placed under the panels
legend_theme <- function(title, text) {
  theme_void() +
    theme(legend.position = "bottom",
          legend.title = element_text(size = title),
          legend.text = element_text(size = text),
          legend.box = "horizontal",
          legend.key.width = unit(1, "cm"),
          legend.box.spacing = unit(0.5, "cm"))
}

pop_legend <- ggplot(data.frame(pop = levels(Hpe.pairwise$pop)),
                     aes(x = 1, y = 1, colour = pop)) +
  geom_point(size = 6) +
  scale_colour_manual(name = "Population", values = pop_colors_gh) +
  guides(colour = guide_legend(override.aes = list(shape = 16), nrow = 1)) +
  legend_theme(20, 18)

shape_legend <- ggplot(data.frame(time = c("ancestral", "descendant")),
                       aes(x = 1, y = 1, shape = time)) +
  geom_point(size = 6) +
  scale_shape_manual(values = c(15, 17)) +
  guides(shape = guide_legend(title = "Time", nrow = 1)) +
  legend_theme(20, 18)

figS4 <- plot_grid(wrap_plots(div_plots, ncol = 3),
                   NULL,
                   plot_grid(get_legend(pop_legend), get_legend(shape_legend),
                             ncol = 2, rel_widths = c(1.5, 1)),
                   NULL,
                   ncol = 1, rel_heights = c(1, 0.01, 0.03, 0.03))

save_plot(figS4, "FigS4_divergence_by_collection_year", width = 14, height = 10.9,
          png_px = c(4500, 3500))

#* Fig. S5: ancestors vs descendants within each temperature ####
#* Boxes are ordered 16 anc, 16 desc, 20 anc... and the stars come from the
#* post hoc comparisons above
Hpe.pairwise$treat_time <- factor(paste(Hpe.pairwise$treat, Hpe.pairwise$time, sep = "_"),
                                  levels = paste(rep(c(16, 20, 24, 28), each = 2),
                                                 c("ancestral", "descendant"), sep = "_"))
comparisons <- lapply(c(16, 20, 24, 28), function(t)
  paste(t, c("ancestral", "descendant"), sep = "_"))

box_plots <- lapply(seq_along(traits_all), function(i) {
  tr <- traits_all[i]
  sig <- sig_stars(contrasts_desc_anc[[tr]]$p.value, dot = TRUE)
  p <- ggplot(Hpe.pairwise, aes(treat_time, .data[[tr]], fill = time)) +
    geom_boxplot(width = 0.6, outlier.shape = NA) +
    geom_point(position = position_jitter(width = 0.1), size = 1, alpha = 0.2,
               colour = "black") +
    labs(x = "temperature (°C)", y = y_labels[[tr]]) +
    geom_vline(xintercept = c(2.5, 4.5, 6.5), linetype = "dotted",
               colour = "black", linewidth = 0.5) +
    #* One temperature label centred under each pair of boxes
    scale_x_discrete(labels = c("       16", "", "       20", "",
                                "       24", "", "       28", "")) +
    scale_fill_manual(values = time_colors) +
    theme_gh(text = 16, title = 18) +
    theme(axis.ticks = element_blank()) +
    geom_signif(comparisons = comparisons, annotations = sig,
                map_signif_level = FALSE, tip_length = 0, size = 0.5,
                textsize = 6, vjust = 1.4)
  if (i <= 6) p <- p + theme(axis.title.x = element_blank())
  p
})

time_legend <- ggplot(data.frame(time = c("ancestral", "descendant")),
                      aes(x = 1, y = 1, colour = time)) +
  geom_point(size = 5, shape = 22) +
  scale_colour_manual(name = "Temporal origin", values = time_colors) +
  guides(colour = guide_legend(override.aes = list(shape = 22, size = 5,
                                                   fill = time_colors,
                                                   colour = "black"),
                               nrow = 1)) +
  legend_theme(18, 16)

figS5 <- plot_grid(wrap_plots(box_plots, ncol = 3), NULL, get_legend(time_legend), NULL,
                   ncol = 1, rel_heights = c(1, 0.01, 0.03, 0.03))

save_plot(figS5, "FigS5_temporal_origins_per_treatment", width = 14, height = 10.9,
          png_px = c(5000, 3000))
