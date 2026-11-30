#* Transplant: does divergence follow selection? ####
#* Divergence (dz) is the difference between the descendant and ancestral mean
#* of the mean-standardised traits, for each population at each site (flower
#* area square-root transformed). This puts it on the same scale as the
#* selection gradients (beta) from script 09.
#* Outputs: angles between dz and beta (Table S12), regressions of dz on beta,
#* Fig. 6 and the trait-level alignment dz x beta (Fig. S7).

source("scripts/00_setup.R")
plants <- load_plants(sqrt_area = TRUE)
B_G <- read.csv(file.path(tab_dir, "Table3_selection_gradients.csv"))

#* dz for each site, population and trait, joined with beta from the same site.
#* projection = dz x beta is positive when a trait diverged in the direction
#* favoured by selection.
div_sel <- lapply(c("SUS", "HEL"), function(s) {
  meanst_site(plants, s, vars = traits_sel) %>%
    filter(pop %in% c("C3", "C4", "C5")) %>%
    group_by(pop, time) %>%
    summarise(across(all_of(traits_sel), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
    pivot_longer(all_of(traits_sel), names_to = "Trait", values_to = "mean") %>%
    pivot_wider(names_from = time, values_from = mean) %>%
    transmute(site = s, pop = as.character(pop), Trait, dz = descendant - ancestral)
}) %>%
  bind_rows() %>%
  left_join(dplyr::select(B_G, site, Trait, beta = estimates.B, p_beta = P.value.B),
            by = c("site", "Trait")) %>%
  mutate(site = factor(site, levels = c("SUS", "HEL")),
         Trait = factor(Trait, levels = traits_sel),
         projection = dz * beta)

#* Angles between divergence and selection (Table S12) ####
#* 0 degrees = same direction, 90 = unrelated, 180 = opposite directions
tableS12 <- div_sel %>%
  group_by(site, pop) %>%
  summarise(angle = acos(sum(beta * dz) / (sqrt(sum(beta^2)) * sqrt(sum(dz^2)))) * 180 / pi,
            .groups = "drop") %>%
  mutate(cosine = cos(angle * pi / 180),
         across(c(angle, cosine), ~ round(.x, 2)))

write.csv(tableS12, file.path(tab_dir, "TableS12_angles_dz_beta.csv"), row.names = FALSE)

#* Regression of dz on beta across the six traits, per population ####
dz_beta_lm <- div_sel %>%
  group_by(site, pop) %>%
  summarise(r = cor(beta, dz),
            slope = coef(lm(dz ~ beta))[2],
            p = summary(lm(dz ~ beta))$coefficients[2, 4], .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

write.csv(dz_beta_lm, file.path(tab_dir, "dz_vs_beta_regressions.csv"), row.names = FALSE)

#* Fig. 6 ####
#* Bars show dz per population. The horizontal line shows beta (thick when
#* p <= 0.1), with a grey shading that fades from beta towards zero.
x_labels <- c(length = "Height", leaf_pairs = "Leaf\npairs", dof = "Flowering\nday",
              diameter = "Flower\ndiameter", area = "Flower\narea",
              flower_total = "Flower\nnumber")

#* Half the width of a group of three bars, so the beta line spans all three
half_w <- 0.8 / 3 + 0.7 / 3 / 2

#* Builds the beta line and the faded shading under it. The shading is made of
#* many thin rectangles whose transparency grows towards beta. Non-significant
#* gradients get a lighter shading.
beta_layers <- function(b, n = 60) {
  fade <- lapply(seq_len(nrow(b)), function(i) {
    br <- seq(0, b$beta[i], length.out = n + 1)
    top <- if (b$p_beta[i] <= 0.1) 0.28 else 0.12
    data.frame(xmin = i - half_w, xmax = i + half_w,
               ymin = pmin(br[-1], br[-(n + 1)]), ymax = pmax(br[-1], br[-(n + 1)]),
               alpha = top * seq(0, 1, length.out = n)^2)
  }) %>% bind_rows()
  line <- data.frame(x = seq_len(nrow(b)) - half_w, xend = seq_len(nrow(b)) + half_w,
                     y = b$beta, sig = b$p_beta <= 0.1)
  list(fade = fade, line = line)
}

div_sel_barplot <- function(s) {
  df <- filter(div_sel, site == s)
  bl <- beta_layers(distinct(df, Trait, beta, p_beta) %>% arrange(Trait))
  ggplot(df, aes(Trait, dz, fill = pop)) +
    geom_rect(data = bl$fade, aes(xmin = xmin, xmax = xmax, ymin = ymin,
                                  ymax = ymax, alpha = alpha),
              inherit.aes = FALSE, fill = "grey30", colour = NA) +
    geom_col(position = position_dodge(width = 0.8), colour = "black", width = 0.7) +
    geom_segment(data = bl$line, aes(x = x, xend = xend, y = y, yend = y,
                                      linewidth = sig),
                 inherit.aes = FALSE, lineend = "butt") +
    scale_alpha_identity() +
    scale_linewidth_manual(values = c(`TRUE` = 1.5, `FALSE` = 0.3), guide = "none") +
    scale_fill_manual(values = pop_colors, name = "Temporal divergence (\u0394z) per population ") +
    scale_x_discrete(labels = x_labels, drop = FALSE) +
    labs(x = NULL, y = "Δz and β (mean-scaled)") +
    ThemeWithLegend +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 14),
          legend.title = element_text(size = 13), legend.text = element_text(size = 12))
}

#* Sussex and Helsinki side by side, with one shared legend below
no_leg <- function(p) p + theme(legend.position = "none")
fig6 <- plot_grid(
  plot_grid(plot_grid(site_title("Sussex"), no_leg(div_sel_barplot("SUS")),
                      ncol = 1, rel_heights = c(0.07, 1)),
            plot_grid(site_title("Helsinki"), no_leg(div_sel_barplot("HEL")),
                      ncol = 1, rel_heights = c(0.07, 1)),
            nrow = 1, labels = c("(a)", "(b)"), label_size = 14,
            label_x = 0, hjust = 0, label_y = 1, vjust = 1),
  get_legend(div_sel_barplot("SUS")),
  ncol = 1, rel_heights = c(1, 0.08))

save_plot(fig6, "Fig6_divergence_vs_selection", width = 12.6, height = 5.2,
          png_px = c(3800, 1560), margin = margin(4, 2, 0, 2))

#* Fig. S7: trait-level alignment (dz x beta) ####
#* Positive bars mean divergence in the direction of selection. The dashed line
#* separates the two sites.
figS7 <- ggplot(div_sel, aes(Trait, projection, fill = pop)) +
  geom_col(position = "dodge", colour = "black") +
  geom_vline(xintercept = 6.6, linetype = "dashed", colour = "grey25",
             linewidth = 0.4) +
  facet_wrap(~ site, labeller = as_labeller(site_names)) +
  scale_fill_manual(values = pop_colors, name = "Population") +
  scale_x_discrete(labels = trait_labels[traits_sel]) +
  labs(x = NULL, y = "Δz × β (alignment)") +
  ThemeWithLegend +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.background = element_blank(),
        strip.text = element_text(size = 14),
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 13))

save_plot(figS7, "FigS7_trait_alignment", width = 11.5, height = 5.7,
          png_px = c(3440, 1720))
