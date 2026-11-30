#* Greenhouse: data preparation ####
#* Merges the plant measurements, flowering dates and flower sizes into one
#* dataset and keeps only the populations that have both an ancestral and a
#* descendant accession (Hpe.pairwise). The result is saved in data/clean/.

source("scripts/00_setup.R")

#* Plant measurements and flowering day ####
meas <- read.csv(file.path(gh_raw_dir, "Greenhouse_final_measurements.csv"))
names(meas) <- tolower(names(meas))
meas <- meas %>%
  rename(ind = uniqueind, chamber = replicate, length = lenghtlongestbranch,
         leafpairs = numbleafpairs, branches = numbbranches,
         buds = buds_number, flowers = flowers_number,
         withered = withered_number, capsules = seedcaps_number) %>%
  dplyr::select(ind, accession, chamber, length, leafpairs, branches,
                buds, flowers, withered, capsules)

pheno <- read.csv(file.path(gh_raw_dir, "Greenhouse_FlowPhen_DataCollection.csv")) %>%
  dplyr::select(ind = UniqueInd, dateflow = DateFlow) %>%
  mutate(dateflow = suppressWarnings(as.numeric(dateflow)))

#* To convert flowering dates into day of the year
doy <- read.csv(file.path(gh_raw_dir, "Greenhouse_doy_vs_date.csv"))

meas <- meas %>%
  left_join(pheno, by = "ind") %>%
  left_join(doy, by = c("dateflow" = "date")) %>%
  rename(dof = doy)

#* Flower size (mean of up to three flowers per plant) ####
flower_size <- read.csv(file.path(gh_raw_dir, "Greenhouse_flower_measurements.csv")) %>%
  rename(ind = plantID, diameter = feret) %>%
  mutate(area = as.numeric(gsub("NA", NA, area)))

flower_means <- flower_size %>%
  group_by(ind) %>%
  summarise(area     = mean(area,     na.rm = TRUE),
            diameter = mean(diameter, na.rm = TRUE),
            age      = mean(age,      na.rm = TRUE),
            .groups = "drop")

#* Year of seed collection of each accession, used later for the haldanes
accession_years <- flower_size %>%
  mutate(time = ifelse(historic == "historical", "ancestral", "descendant")) %>%
  group_by(pop, time) %>%
  summarise(year = first(as.numeric(as.character(year))), .groups = "drop")

#* Final dataset (Hpe.pairwise) ####
#* Ancestral accessions have "_H" in their name. Flower number counts buds,
#* open and withered flowers. Treatment temperatures come from the room names.
allsp <- meas %>%
  left_join(flower_means, by = "ind") %>%
  mutate(
    time = ifelse(grepl("_H", accession), "ancestral", "descendant"),
    pop  = substr(accession, nchar(accession) - 1, nchar(accession)),
    flowertotal = buds + flowers + withered,
    fruitset = capsules / flowertotal,
    fruitset = ifelse(is.finite(fruitset) & fruitset <= 1, fruitset, NA),
    treat = case_when(chamber %in% c("CA", "CB") ~ 16,
                      chamber %in% c("MA", "MB") ~ 20,
                      chamber %in% c("WA", "WB") ~ 24,
                      chamber %in% c("HA", "HB") ~ 28)
  )

#* Populations with both temporal origins
pops_paired <- allsp %>%
  distinct(pop, time) %>%
  count(pop) %>%
  filter(n == 2) %>%
  pull(pop)

Hpe.pairwise <- allsp %>%
  filter(pop %in% pops_paired) %>%
  mutate(across(c(accession, chamber, pop, time), factor),
         treat = factor(treat)) %>%
  droplevels()

#* Quick check of the number of plants per accession and treatment
table(Hpe.pairwise$accession, Hpe.pairwise$treat)

saveRDS(Hpe.pairwise, file.path(clean_dir, "Hpe_pairwise.rds"))
write.csv(filter(accession_years, pop %in% pops_paired),
          file.path(clean_dir, "accession_years.csv"), row.names = FALSE)
