#* Transplant: ancestors and descendants across sites ####
#* Compares the Sussex ancestral and descendant accessions across the four
#* transplant sites: mixed models (Table 2), post hoc comparisons per site
#* (Tables S10 and S11), MANOVA (Table S9) and Fig. 4. Traits are on their
#* original scales.

source("scripts/00_setup.R")
plants.from.SUS <- load_plants() %>%
  filter(pop %in% c("C3", "C4", "C5")) %>%
  droplevels()

#* Sites where each trait could be measured. Too few plants flowered in Meise
#* to measure flowers, and capsules did not ripen in Oulu.
trait_sites <- list(
  length = c("SUS", "MEI", "HEL", "OUL"),
  leaf_pairs = c("SUS", "MEI", "HEL", "OUL"),
  dof = c("SUS", "MEI", "HEL", "OUL"),
  diameter = c("SUS", "HEL", "OUL"),
  area = c("SUS", "HEL", "OUL"),
  flower_total = c("SUS", "HEL", "OUL"),
  fruits_corrected = c("SUS", "MEI", "HEL"),
  fruitset = c("SUS", "MEI", "HEL"))
traits_tr <- names(trait_sites)

#* One model per trait: temporal origin, site and their interaction, with
#* population as a random effect
models <- lapply(traits_tr, function(tr) {
  df <- droplevels(filter(plants.from.SUS, site %in% trait_sites[[tr]]))
  lmer(as.formula(paste0(tr, " ~ time * site + (1|pop)")), data = df)
})
names(models) <- traits_tr

#* Table 2 ####
#* F and p values from each model, plus FDR-corrected p values across traits
table2 <- lapply(traits_tr, function(tr) {
  a <- anova(models[[tr]])
  data.frame(Trait = trait_labels[[tr]], n = nobs(models[[tr]]),
             F_time = a["time", "F value"], p_time = a["time", "Pr(>F)"],
             F_site = a["site", "F value"], p_site = a["site", "Pr(>F)"],
             F_time_site = a["time:site", "F value"],
             p_time_site = a["time:site", "Pr(>F)"])
}) %>%
  bind_rows() %>%
  mutate(across(starts_with("p_"), ~ p.adjust(.x, method = "fdr"),
                .names = "{.col}_fdr")) %>%
  relocate(p_time_fdr, .after = p_time) %>%
  relocate(p_site_fdr, .after = p_site) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

write.csv(table2, file.path(tab_dir, "Table2_LMM_time_site_transplant.csv"),
          row.names = FALSE)

#* Post hoc comparisons within each site (Tables S10 and S11) ####
#* Difference descendant - ancestral, so positive values mean larger in descendants
emms <- lapply(models, function(m) emmeans(m, ~ time | site))
contrasts_desc_anc <- lapply(emms, function(e) as.data.frame(pairs(e, reverse = TRUE)))

#* Significance stars. With dot = TRUE, p < 0.1 gets a dot and the rest "ns"
#* (used in the figure)
sig_stars <- function(p, dot = FALSE) {
  case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*",
            dot & p < 0.1 ~ "·", dot ~ "ns", TRUE ~ "")
}

#* Table S10: difference +/- SE with stars, one column per site
tableS10 <- bind_rows(contrasts_desc_anc, .id = "trait") %>%
  mutate(Trait = trait_labels[trait],
         site = factor(site, levels = c("SUS", "MEI", "HEL", "OUL")),
         est_se = paste0(sprintf("%.2f", estimate), " +/- ", sprintf("%.2f", SE),
                         sig_stars(p.value))) %>%
  dplyr::select(Trait, site, est_se) %>%
  arrange(site) %>%
  pivot_wider(names_from = site, values_from = est_se) %>%
  arrange(factor(Trait, levels = trait_labels[traits_tr]))

write.csv(tableS10, file.path(tab_dir, "TableS10_posthoc_desc_anc_transplant.csv"),
          row.names = FALSE)

#* Table S11: marginal means and the full comparison. The comparison is written
#* only on the ancestral row of each site.
tableS11 <- lapply(traits_tr, function(tr) {
  as.data.frame(emms[[tr]]) %>%
    dplyr::select(site, time, emmean, SE, df, lower.CL, upper.CL) %>%
    left_join(contrasts_desc_anc[[tr]] %>%
                dplyr::select(site, diff = estimate, SE_diff = SE,
                              df_diff = df, t.ratio, p.value),
              by = "site") %>%
    mutate(across(c(diff, SE_diff, df_diff, t.ratio, p.value),
                  ~ ifelse(time == "descendant", NA, .x)),
           Trait = trait_labels[[tr]])
}) %>%
  bind_rows() %>%
  relocate(Trait) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

write.csv(tableS11, file.path(tab_dir, "TableS11_emmeans_contrasts_transplant.csv"),
          row.names = FALSE)

#* MANOVA (Table S9) ####
#* Only plants with data for all traits can be used
manova_data <- plants.from.SUS %>%
  dplyr::select(site, time, all_of(traits_tr)) %>%
  na.omit() %>%
  droplevels()

manova_tr <- manova(as.matrix(manova_data[traits_tr]) ~ site * time,
                    data = manova_data)

capture.output(cat("Complete cases per site x time:\n"),
               print(table(manova_data$site, manova_data$time)),
               print(summary(manova_tr, test = "Pillai")),
               file = file.path(tab_dir, "TableS9_MANOVA_transplant.txt"))

#* Fig. 4 ####
#* Boxes ordered SUS anc, SUS desc, MEI anc... with stars from the post hoc
#* comparisons above
plants.from.SUS$site_time <- factor(
  paste(plants.from.SUS$site, plants.from.SUS$time, sep = "_"),
  levels = paste(rep(c("SUS", "MEI", "HEL", "OUL"), each = 2),
                 c("ancestral", "descendant"), sep = "_"))

#* One site label centred under each pair of boxes (padded with spaces)
site_labs <- list(
  "SUS,MEI,HEL,OUL" = c("       SUS", "", "      MEI", "", "     HEL", "", "     OUL", ""),
  "SUS,HEL,OUL" = c("        SUS", "", "       HEL", "", "         OUL", ""),
  "SUS,MEI,HEL" = c("         SUS", "", "         MEI", "", "        HEL", ""))
y_labels <- axis_labels
y_labels["area"] <- list(expression("flower area (mm"^2*")"))

box_plots <- lapply(seq_along(traits_tr), function(i) {
  tr <- traits_tr[i]
  st <- trait_sites[[tr]]
  df <- droplevels(filter(plants.from.SUS, site %in% st))
  sig <- sig_stars(contrasts_desc_anc[[tr]]$p.value, dot = TRUE)
  p <- ggplot(df, aes(site_time, .data[[tr]], fill = time)) +
    geom_vline(xintercept = seq(2.5, 2 * length(st) - 1.5, by = 2),
               linetype = "dotted", colour = "grey60", alpha = 0.6) +
    geom_boxplot(width = 0.6, outlier.shape = NA) +
    geom_point(position = position_jitter(width = 0.1), size = 1, alpha = 0.2,
               colour = "black") +
    labs(x = "site", y = y_labels[[tr]]) +
    scale_x_discrete(labels = site_labs[[paste(st, collapse = ",")]]) +
    scale_fill_manual(values = time_colors) +
    ThemeMain +
    theme(axis.ticks = element_blank()) +
    geom_signif(comparisons = lapply(st, paste, c("ancestral", "descendant"), sep = "_"),
                annotations = sig, map_signif_level = FALSE, tip_length = 0,
                size = 0.5, textsize = 5.5, vjust = 1.4)
  #* x-axis title only on the bottom row
  if (i <= 5) p <- p + theme(axis.title.x = element_blank())
  p
})

#* The legend fills the empty ninth slot of the 3 x 3 grid
legend_fig4 <- get_legend(box_plots[[1]] +
                            theme(legend.position = "right",
                                  legend.text = element_text(size = 12),
                                  legend.title = element_text(size = 13)) +
                            labs(fill = "Temporal origin"))

fig4 <- wrap_plots(box_plots, ncol = 3) +
  plot_layout(guides = "collect") +
  legend_fig4

save_plot(fig4, "Fig4_temporal_origins_per_site", width = 9.5, height = 5.5,
          png_px = c(2850, 1650))
