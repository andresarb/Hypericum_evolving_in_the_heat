#* Transplant: data preparation ####
#* Merges the plant measurements from all four sites with the flower sizes,
#* and calculates flowering day as days since sowing at each site.
#* fruits_corrected keeps the higher of the two capsule counts (end of season
#* and a few weeks earlier), because some ripe capsules had fallen off by the
#* last count.

source("scripts/00_setup.R")

#* Ancestral accessions have "_H" in their name. Flower number counts buds,
#* open, withered and fruiting flowers.
plants <- read.csv(file.path(tr_raw_dir, "Transplant_merged_data.csv")) %>%
  mutate(flower_total = flowers + buds + wilted + fruits,
         fruits_corrected = pmax(fruits, fruits_end_of_season, na.rm = TRUE),
         pop = substr(accession, nchar(accession) - 1, nchar(accession)),
         time = ifelse(grepl("_H", accession), "ancestral", "descendant"),
         date_flow = dmy(ifelse(date_flow == "YYYYMMDD", NA, date_flow)))

#* Flower size: mean per plant. The plant ID is the first four parts of the
#* flower ID, because some IDs lack the flower number or end in "_BIS".
size <- read.csv(file.path(tr_raw_dir, "Transplant_diameter_area_by_flower.csv")) %>%
  mutate(ind = sub("^([^_]+_[^_]+_[^_]+_[^_]+).*$", "\\1", ID)) %>%
  group_by(ind) %>%
  summarise(diameter = mean(diameter, na.rm = TRUE),
            area = mean(area, na.rm = TRUE), .groups = "drop")

#* Sowing dates at each site
sowing <- data.frame(site = c("MEI", "SUS", "HEL", "OUL"),
                     sowing = as.Date(c("2023-04-17", "2023-04-18",
                                        "2023-05-15", "2023-05-29")))

plants <- plants %>%
  left_join(size, by = c("unique_ind" = "ind")) %>%
  left_join(sowing, by = "site") %>%
  mutate(dof = as.numeric(date_flow - sowing)) %>%
  dplyr::select(ind = unique_ind, accession, pop, time, site, length,
                leaf_pairs, dof, diameter, area, flower_total, fruits_corrected)

write.csv(plants, file.path(clean_dir, "Hyp2023_transplant_by_plant.csv"),
          row.names = FALSE)
