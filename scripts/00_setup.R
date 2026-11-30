#* Setup ####
#* This script is sourced at the start of every other script. It loads the
#* packages, sets the folder paths, and defines the trait names, colours,
#* helper functions and figure themes used throughout the project.

rm(list = ls())
options(stringsAsFactors = FALSE)

#* Packages (any missing ones are installed the first time)
pkgs <- c("dplyr", "tidyr", "purrr", "broom", "lubridate", "ggplot2",
          "lme4", "lmerTest", "emmeans", "lavaan", "corrplot", "vegan", "mgcv",
          "gratia", "patchwork", "cowplot", "ggsignif", "scales", "RColorBrewer",
          "here", "fs")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))
rm(to_install)

#* gsg (selection gradients) is no longer on CRAN, so we install it from the archive
if (!requireNamespace("gsg", quietly = TRUE)) {
  install.packages("https://cran.r-project.org/src/contrib/Archive/gsg/gsg_2.0.tar.gz",
                   repos = NULL, type = "source")
}
library(gsg)

#* Folders, relative to the project root
gh_raw_dir <- here::here("data", "raw", "greenhouse")
tr_raw_dir <- here::here("data", "raw", "transplant")
clean_dir  <- here::here("data", "clean")
fig_dir    <- here::here("outputs", "figures")
tab_dir    <- here::here("outputs", "tables")
mod_dir    <- here::here("outputs", "models")
invisible(lapply(c(clean_dir, fig_dir, tab_dir, mod_dir), fs::dir_create))

#* Traits ####
#* All greenhouse traits
traits_all <- c("length", "leafpairs", "branches", "dof", "diameter", "area",
                "flowertotal", "capsules", "fruitset")
#* Greenhouse traits used for plasticity, divergence and evolutionary rates
#* (capsules and fruit set are fitness components, so we leave them out)
traits_var <- c("length", "leafpairs", "branches", "dof", "diameter", "area",
                "flowertotal")
#* Transplant traits used for selection and divergence
traits_sel <- c("length", "leaf_pairs", "dof", "diameter", "area", "flower_total")

#* Trait names for tables, and for axis titles (with units)
trait_labels <- c(length = "Height", leafpairs = "Leaf pairs",
                  leaf_pairs = "Leaf pairs", branches = "Branches",
                  dof = "Flowering day", diameter = "Flower diameter",
                  area = "Flower area", flowertotal = "Flower number",
                  flower_total = "Flower number", capsules = "Capsules",
                  fruits_corrected = "Capsules", fruitset = "Fruit set")

axis_labels <- c(length = "height (cm)", leafpairs = "leaf pairs",
                 leaf_pairs = "leaf pairs", branches = "branches",
                 dof = "flowering day", diameter = "flower diameter (mm)",
                 area = "flower area (mm²)", flowertotal = "flower number",
                 flower_total = "flower number", capsules = "capsules",
                 fruits_corrected = "capsules", fruitset = "fruit set")

#* Colours for temporal origins and for the three Sussex populations
time_colors <- c(ancestral = "#F8766D", descendant = "#00BFC4")
pop_colors  <- c(C3 = "#D55E00", C4 = "#56B4E9", C5 = "#009E73")
site_names  <- c(SUS = "Sussex", HEL = "Helsinki")

#* Proportional divergence, d_p (Opedal et al. 2023) ####
#* calc_d: variance of the log-transformed means
#* calc_dp: turns d into the expected proportional deviation from the grand mean
#* (e.g. 1.05 means a 5% deviation)
calc_d  <- function(vals) var(log(vals))
calc_dp <- function(d) exp(sqrt(d) * sqrt(2 / pi))

#* Transplant data ####
#* Loads the plant-level transplant data (created by script 06) and adds fruit
#* set. Set sqrt_area = TRUE to square-root transform flower area.
load_plants <- function(sqrt_area = FALSE) {
  plants <- read.csv(file.path(clean_dir, "Hyp2023_transplant_by_plant.csv")) %>%
    mutate(fruitset = fruits_corrected / flower_total,
           fruitset = ifelse(is.finite(fruitset) & fruitset <= 1, fruitset, NA),
           site = factor(site, levels = c("SUS", "MEI", "HEL", "OUL")),
           time = factor(time), pop = factor(pop))
  if (sqrt_area) plants$area <- sqrt(plants$area)
  plants
}

#* Keeps the plants that flowered at one site and divides traits and fitness
#* by their mean at that site (mean-standardisation)
meanst_site <- function(plants, site_name, vars = c(traits_sel, "fruits_corrected")) {
  plants %>%
    filter(site == site_name, flower_total != 0) %>%
    droplevels() %>%
    mutate(across(all_of(vars), ~ .x / mean(.x, na.rm = TRUE)))
}

#* Figure themes ####
#* Themes for the transplant figures
ThemeMain <- theme(
  legend.position = "none",
  panel.spacing = unit(0, "npc"),
  panel.background = element_blank(),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  plot.title = element_text(face = "bold", size = 10),
  axis.line = element_line(colour = "black"),
  axis.text.y = element_text(size = 12, colour = "black"),
  axis.text.x = element_text(size = 12, colour = "black"),
  axis.title.x = element_text(size = 13, colour = "black", face = "plain"),
  axis.title.y = element_text(size = 13, colour = "black", face = "plain")
)

ThemeWithLegend <- theme(
  legend.position = "bottom",
  panel.spacing = unit(0, "npc"),
  panel.background = element_blank(),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  legend.key = element_blank(),
  title = element_text(face = "bold", size = 10),
  plot.title = element_text(hjust = 0.5),
  axis.line = element_line(colour = "black"),
  axis.text.y = element_text(size = 16, colour = "black"),
  axis.text.x = element_text(size = 16, colour = "black"),
  axis.ticks.y = element_blank(),
  axis.title.x = element_text(size = 16, colour = "black", face = "plain"),
  axis.title.y = element_text(size = 16, colour = "black", face = "plain")
)

#* Theme for the greenhouse figures. Text sizes change between figures, so they
#* are arguments. Legend titles come out bold.
theme_gh <- function(text = 18, title = 20) {
  theme(legend.position = "none",
        panel.spacing = unit(c(0, 0, 0, 0), "npc"),
        panel.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.key = element_blank(),
        title = element_text(face = "bold", size = 10),
        axis.line = element_line(colour = "black"),
        axis.text.x = element_text(size = text, colour = "black"),
        axis.text.y = element_text(size = text, colour = "black"),
        axis.title.x = element_text(size = title, colour = "black", face = "plain"),
        axis.title.y = element_text(size = title, colour = "black", face = "plain"))
}

ThemeWithLegendGH <- theme_gh(text = 16, title = 18) +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5),
        axis.ticks.y = element_blank())

#* Saves a figure as svg and png (300 dpi). Some figures use a different size
#* for the png, given in pixels with png_px = c(width, height). margin adds
#* white space around the whole figure.
save_plot <- function(p, name, width, height, png_px = NULL, margin = NULL) {
  if (!is.null(margin)) p <- ggdraw(p) + theme(plot.margin = margin)
  ggsave(file.path(fig_dir, paste0(name, ".svg")), p,
         width = width, height = height, bg = "white")
  if (is.null(png_px)) {
    ggsave(file.path(fig_dir, paste0(name, ".png")), p,
           width = width, height = height, dpi = 300, bg = "white")
  } else {
    ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = png_px[1],
           height = png_px[2], units = "px", dpi = 300, bg = "white")
  }
}

#* Bold site name used as a title above the figure panels
site_title <- function(txt) {
  ggdraw() + draw_label(txt, fontface = "bold", size = 14, hjust = 0.5,
                        y = 1, vjust = 1)
}
