# Temporal and among-population divergence vs thermal plasticity ####
#* Temporal divergence: d_p between ancestral and descendant accession means
#*   (averaged across treatments), per population.
#* Among-population divergence: d_p from the population variance of
#*   log(trait) ~ time + (1|pop) + (1|chamber), with 95% profile CIs.
#* Temporal divergence vs plasticity: paired t-tests across populations (FDR).
#* Evolutionary rates as proportional change per year (darwins; Haldane 1949):
#*   darwin   = log(mean_desc / mean_anc) / years_diff  (ln units per year;
#*              x 1e6 = darwins), reported as rate_pct = 100 * (exp(darwin) - 1).
#*   Mean-scaled, consistent with mean-standardised Δz and β (transplant), and
#*   no generation time needed. Haldanes kept only as a robustness check.
#* Outputs: Table S8, Fig. 3 (panel a from 04) and Fig. S6.
#* Flower area is sqrt-transformed throughout.

source("scripts/00_setup.R")
Hpe.pairwise <- readRDS(file.path(clean_dir, "Hpe_pairwise.rds")) %>%
  mutate(area = sqrt(area))
years <- read.csv(file.path(clean_dir, "accession_years.csv"))
tp_long <- read.csv(file.path(tab_dir, "plasticity_tp_per_accession.csv"))

years_diff <- years %>%
  pivot_wider(names_from = time, values_from = year) %>%
  transmute(pop, years_diff = descendant - ancestral)

# Temporal divergence and evolutionary rates per population ####
pop_means <- Hpe.pairwise %>%
  group_by(pop, time) %>%
  summarise(across(all_of(traits_var), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  pivot_longer(all_of(traits_var), names_to = "trait_raw", values_to = "mean") %>%
  pivot_wider(names_from = time, values_from = mean, names_prefix = "mean_")

#* Pooled within-population SD across temporal origins (haldanes; check only)
sp <- Hpe.pairwise %>%
  pivot_longer(all_of(traits_var), names_to = "trait_raw", values_to = "value") %>%
  filter(!is.na(value)) %>%
  group_by(pop, trait_raw, time) %>%
  summarise(ss = sum((value - mean(value))^2), n = n(), .groups = "drop") %>%
  group_by(pop, trait_raw) %>%
  summarise(sp = sqrt(sum(ss) / (sum(n) - 2)), .groups = "drop")

div_pop <- pop_means %>%
  left_join(sp, by = c("pop", "trait_raw")) %>%
  left_join(years_diff, by = "pop") %>%
  mutate(d = mapply(function(a, b) calc_d(c(a, b)), mean_ancestral, mean_descendant),
         dp_pct   = (calc_dp(d) - 1) * 100,
         darwin   = log(mean_descendant / mean_ancestral) / years_diff,
         rate_pct = 100 * (exp(darwin) - 1),
         haldane  = (mean_descendant - mean_ancestral) / (sp * years_diff),
         trait = factor(trait_labels[trait_raw], levels = trait_labels[traits_var]))

write.csv(div_pop, file.path(tab_dir, "temporal_divergence_per_pop.csv"),
          row.names = FALSE)

#* Robustness check: darwins vs haldanes per trait (not in the manuscript)
rate_check <- div_pop %>%
  group_by(trait) %>%
  summarise(r_darwin_haldane = cor(darwin, haldane), .groups = "drop")
print(rate_check)
write.csv(rate_check, file.path(tab_dir, "darwin_vs_haldane_correlation.csv"),
          row.names = FALSE)

# Among-population divergence ####
sd_to_pct <- function(s) 100 * (exp(s * sqrt(2 / pi)) - 1)

pop_div <- lapply(traits_var, function(tr) {
  df <- Hpe.pairwise
  if (tr == "flowertotal") df <- filter(df, flowertotal > 0)
  m <- lmer(as.formula(paste0("log(", tr, ") ~ time + (1|pop) + (1|chamber)")),
            data = df)
  vc <- as.data.frame(VarCorr(m))
  ci <- tryCatch(
    confint(m, parm = "sd_(Intercept)|pop", method = "profile", oldNames = FALSE),
    error = function(e) confint(m, parm = "sd_(Intercept)|pop", method = "boot",
                                nsim = 500, oldNames = FALSE))
  data.frame(trait_raw = tr,
             pop_div_pct = sd_to_pct(vc$sdcor[vc$grp == "pop"]),
             pop_div_lo = sd_to_pct(ci[1, 1]),
             pop_div_hi = sd_to_pct(ci[1, 2]))
}) %>%
  bind_rows() %>%
  mutate(trait = factor(trait_labels[trait_raw], levels = trait_labels[traits_var]))

# Temporal divergence vs plasticity ####
#* Plasticity per population = mean of ancestral and descendant accessions
div_plast <- tp_long %>%
  group_by(pop, trait) %>%
  summarise(plast_pct = mean(dp_plasticity_pct), .groups = "drop") %>%
  mutate(trait = factor(trait, levels = trait_labels[traits_var])) %>%
  inner_join(dplyr::select(div_pop, pop, trait, dp_pct), by = c("pop", "trait"))

div_plast_tests <- div_plast %>%
  group_by(trait) %>%
  summarise(t = t.test(dp_pct, plast_pct, paired = TRUE)$statistic,
            p = t.test(dp_pct, plast_pct, paired = TRUE)$p.value,
            .groups = "drop") %>%
  mutate(p_fdr = p.adjust(p, method = "fdr"))

# Table S8 ####
#* mean_rate_pct = average direction; mean_abs_rate_pct = magnitude
tableS8 <- div_pop %>%
  group_by(trait) %>%
  summarise(temporal_div_pct = mean(dp_pct),
            mean_rate_pct = mean(rate_pct),
            mean_abs_rate_pct = mean(abs(rate_pct)), .groups = "drop") %>%
  left_join(dplyr::select(pop_div, trait, pop_div_pct), by = "trait") %>%
  left_join(tp_long %>%
              group_by(trait, time) %>%
              summarise(m = mean(dp_plasticity_pct), .groups = "drop") %>%
              group_by(trait) %>%
              summarise(plasticity_pct = mean(m)) %>%
              mutate(trait = factor(trait, levels = trait_labels[traits_var])),
            by = "trait") %>%
  left_join(div_plast_tests, by = "trait") %>%
  dplyr::select(trait, pop_div_pct, temporal_div_pct, plasticity_pct, t, p, p_fdr,
                mean_rate_pct, mean_abs_rate_pct) %>%
  mutate(across(c(pop_div_pct, temporal_div_pct, plasticity_pct), ~ round(.x, 1)),
         t = round(t, 2),
         across(c(p, p_fdr), ~ round(.x, 3)),
         across(c(mean_rate_pct, mean_abs_rate_pct), ~ round(.x, 2)))

write.csv(tableS8, file.path(tab_dir, "TableS8_divergence_plasticity_rates.csv"),
          row.names = FALSE)

# Fig. 3b ####
#* Layout as old script 06: blue box on the tick, orange to its left (-0.30),
#* diamond to the right (+0.27). Stars from FDR-corrected p (Table S8).
div_plast_long <- div_plast %>%
  pivot_longer(c(dp_pct, plast_pct), names_to = "metric", values_to = "pct") %>%
  mutate(metric = factor(metric, levels = c("dp_pct", "plast_pct")),
         xpos = as.numeric(trait) + ifelse(metric == "dp_pct", -0.30, 0))

sig_df <- div_plast_tests %>%
  mutate(label = case_when(p_fdr < 0.001 ~ "***", p_fdr < 0.01 ~ "**",
                           p_fdr < 0.05 ~ "*", TRUE ~ NA_character_)) %>%
  filter(!is.na(label)) %>%
  left_join(div_plast_long %>% group_by(trait) %>%
              summarise(y = max(pct) * 1.15), by = "trait") %>%
  mutate(x = as.numeric(trait) - 0.40, xend = as.numeric(trait) + 0.10)

metric_cols <- c(dp_pct = "#E69F00", plast_pct = "#56B4E9")

fig3b <- ggplot(div_plast_long, aes(trait, pct, fill = metric)) +
  geom_vline(xintercept = seq(1.5, length(traits_var) - 0.5),
             linetype = "dotted", colour = "grey60", alpha = 0.6) +
  expand_limits(y = 0) +
  geom_boxplot(aes(x = xpos, group = interaction(trait, metric)),
               width = 0.25, outlier.shape = NA, alpha = 0.75, colour = "black") +
  geom_point(aes(x = xpos, colour = metric),
             position = position_jitter(width = 0.04, height = 0, seed = 1),
             size = 2.5, alpha = 0.35, show.legend = FALSE) +
  geom_segment(data = sig_df, aes(x = x, xend = xend, y = y, yend = y),
               inherit.aes = FALSE, linewidth = 0.5) +
  geom_text(data = sig_df, aes(x = (x + xend) / 2, y = y, label = label),
            inherit.aes = FALSE, vjust = -0.3, size = 8) +
  geom_errorbar(data = pop_div, aes(x = trait, ymin = pop_div_lo, ymax = pop_div_hi),
                inherit.aes = FALSE, width = 0, linewidth = 0.6, colour = "grey20",
                position = position_nudge(x = 0.27)) +
  geom_point(data = pop_div,
             aes(x = trait, y = pop_div_pct, shape = "Among-population divergence"),
             inherit.aes = FALSE, size = 3.5, fill = "grey20", colour = "black",
             position = position_nudge(x = 0.27)) +
  scale_x_discrete() +
  scale_shape_manual(values = c("Among-population divergence" = 23),
                     labels = c("Among-population divergence" = "Among-population\ndivergence"),
                     name = NULL) +
  scale_y_continuous(trans = scales::pseudo_log_trans(base = 10),
                     breaks = c(0, 5, 10, 20, 50, 100, 200, 500),
                     expand = expansion(mult = c(0, 0.1))) +
  coord_cartesian(clip = "off") +
  scale_fill_manual(values = metric_cols, name = NULL,
                    labels = c(dp_pct = "Temporal divergence",
                               plast_pct = "Thermal plasticity")) +
  scale_colour_manual(values = metric_cols, guide = "none") +
  labs(x = NULL, y = "Proportional deviation (%)") +
  ThemeWithLegend +
  guides(fill = guide_legend(order = 1, ncol = 1,
                             override.aes = list(shape = NA, alpha = 0.75)),
         shape = guide_legend(order = 2, override.aes = list(size = 4))) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        axis.title.y = element_text(size = 18, colour = "black", face = "plain"),
        legend.position = "right",
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.justification = c(0, 0.5),
        legend.box.just = "left",
        legend.title = element_text(size = 13),
        legend.text = element_text(size = 13),
        legend.key.size = unit(0.7, "cm"),
        legend.spacing.y = unit(0.1, "cm"))

# Fig. 3 ####
fig3a <- readRDS(file.path(fig_dir, "Fig3a_panel.rds")) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

fig3 <- plot_grid(fig3a, fig3b, ncol = 1, rel_heights = c(0.8, 1),
                  labels = c("(a)", "(b)"), label_size = 14, label_x = 0, hjust = 0,
                  align = "v", axis = "lr")

ggsave(file.path(fig_dir, "Fig3_plasticity_and_divergence.svg"),
       fig3, width = 11.5, height = 9.5, bg = "white")
ggsave(file.path(fig_dir, "Fig3_plasticity_and_divergence.png"),
       fig3, width = 3250, height = 2660, units = "px", dpi = 300, bg = "white")

# Evolutionary rates (Fig. S6) ####
figS6 <- ggplot(div_pop, aes(trait, rate_pct)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_jitter(aes(colour = pop), width = 0.15, size = 3, alpha = 0.7) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.4, colour = "black",
               linewidth = 0.6) +
  labs(x = NULL, y = "Evolutionary rate (% per year)", colour = "Population") +
  ThemeWithLegend +
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 5))) +
  theme(axis.text.x      = element_text(angle = 35, hjust = 1),
        legend.direction = "horizontal",
        legend.box       = "horizontal",
        legend.title     = element_text(size = 18, face = "bold"),
        legend.text      = element_text(size = 16),
        legend.key.size  = unit(0.9, "cm"))

save_plot(figS6, "FigS6_rates", width = 8, height = 5)