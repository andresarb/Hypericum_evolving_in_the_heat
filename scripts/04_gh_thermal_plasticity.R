#* Greenhouse: thermal plasticity ####
#* For each accession and trait, thermal plasticity (tp) is the variance of the
#* log-transformed trait means across the four temperatures. We convert it into
#* the expected proportional deviation of a treatment mean from the grand mean
#* (d_p, Opedal et al. 2023) and report it as a percentage. Then we compare
#* ancestors and descendants (Table S7) and plot it (Fig. 3a).
#* Flower area is square-root transformed first ( to avoid dimensionality
#* problems, seeLande 1977), and plants with zero flowers are left out for
#* flower number, since log(0) is not defined. Adding a constant (e.g.
#* log(x + 0.01)) would shrink the variance, and the result would depend on the
#* constant chosen. Zero flowers also means the plant did not flower; that
#* effect is covered by the mixed models in script 03.

source("scripts/00_setup.R")
Hpe.pairwise <- readRDS(file.path(clean_dir, "Hpe_pairwise.rds")) %>%
  mutate(area = sqrt(area))

#* tp per accession and trait (needs means from at least two temperatures)
tp_long <- lapply(traits_var, function(tr) {
  df <- Hpe.pairwise
  if (tr == "flowertotal") df <- filter(df, flowertotal > 0)
  df %>%
    group_by(accession, pop, time, treat) %>%
    summarise(mean_val = mean(.data[[tr]], na.rm = TRUE), .groups = "drop") %>%
    filter(!is.na(mean_val)) %>%
    group_by(accession, pop, time) %>%
    filter(n() >= 2) %>%
    summarise(n_treat = n(), tp = calc_d(mean_val), .groups = "drop") %>%
    mutate(trait = tr)
}) %>%
  bind_rows() %>%
  mutate(dp_plasticity = calc_dp(tp),
         dp_plasticity_pct = (dp_plasticity - 1) * 100,
         trait = factor(trait_labels[trait], levels = trait_labels[traits_var]))

write.csv(tp_long, file.path(tab_dir, "plasticity_tp_per_accession.csv"),
          row.names = FALSE)

#* Ancestors vs descendants (Table S7) ####
#* Paired by population: paired t test and Wilcoxon signed-rank test
tableS7 <- tp_long %>%
  dplyr::select(trait, pop, time, tp) %>%
  pivot_wider(names_from = time, values_from = tp) %>%
  filter(!is.na(ancestral), !is.na(descendant)) %>%
  group_by(trait) %>%
  summarise(
    t = t.test(ancestral, descendant, paired = TRUE)$statistic,
    p_t = t.test(ancestral, descendant, paired = TRUE)$p.value,
    W = wilcox.test(ancestral, descendant, paired = TRUE)$statistic,
    p_W = wilcox.test(ancestral, descendant, paired = TRUE)$p.value,
    .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

write.csv(tableS7, file.path(tab_dir, "TableS7_plasticity_anc_vs_desc.csv"),
          row.names = FALSE)

#* Fig. 3a ####
#* Boxes per temporal origin, points are accessions. The y axis is on a
#* pseudo-log scale, so small and large values both fit and zero can be shown.
fig3a <- ggplot(tp_long, aes(trait, dp_plasticity_pct, colour = time, fill = time)) +
  scale_x_discrete() +
  geom_vline(xintercept = seq(1.5, length(traits_var) - 0.5),
             linetype = "dotted", colour = "grey60", alpha = 0.6) +
  expand_limits(y = 0) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.75,
               position = position_dodge(width = 0.6), colour = "black") +
  geom_point(position = position_jitterdodge(jitter.width = 0.1,
                                             dodge.width = 0.6, seed = 1),
             size = 2.5, alpha = 0.35, show.legend = FALSE) +
  scale_y_continuous(trans = scales::pseudo_log_trans(base = 10),
                     breaks = c(0, 5, 10, 20, 50, 100, 200, 500),
                     expand = expansion(mult = c(0, 0.1))) +
  coord_cartesian(clip = "off") +
  scale_fill_manual(values = time_colors, name = "Temporal origin") +
  scale_colour_manual(values = time_colors, guide = "none") +
  labs(x = NULL, y = "Thermal plasticity (%)") +
  ThemeWithLegendGH +
  guides(fill = guide_legend(ncol = 1, override.aes = list(alpha = 0.75))) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        axis.title = element_text(size = 18),
        legend.position = "right",
        legend.justification = c(0, 0.5),
        legend.title = element_text(size = 13),
        legend.text = element_text(size = 13),
        legend.key.size = unit(0.7, "cm"))

saveRDS(fig3a, file.path(fig_dir, "Fig3a_panel.rds"))
