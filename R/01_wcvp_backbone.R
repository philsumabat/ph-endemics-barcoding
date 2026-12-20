# 01_wcvp_backbone.R
# Pull native, non-hybrid Philippine endemic vascular plant species and their
# species-rank synonyms from WCVP (rWCVPdata, CC BY 4.0). Also saves a
# distribution lookup so later scripts can catch foreign homonyms.

library(dplyr)
library(stringr)
library(rWCVPdata)

norm_name <- function(x) str_squish(str_replace_all(as.character(x), "\\s*×\\s*", " × "))

# Native, extant, non-doubtful Philippine endemic plant_name_ids
ph_dist <- wcvp_distributions %>%
  filter(area_code_l3 == "PHI", introduced == 0, extinct == 0, location_doubtful == 0)

non_ph_ids <- wcvp_distributions %>%
  filter(area_code_l3 != "PHI", introduced == 0, extinct == 0, location_doubtful == 0) %>%
  distinct(plant_name_id) %>%
  pull(plant_name_id)

ph_endemic_ids <- setdiff(unique(ph_dist$plant_name_id), non_ph_ids)

# Accepted non-hybrid Philippine endemic species
wcvp_acc <- wcvp_names %>%
  filter(
    plant_name_id %in% ph_endemic_ids,
    taxon_status == "Accepted",
    taxon_rank == "Species",
    is.na(species_hybrid) | species_hybrid == "",
    is.na(genus_hybrid) | genus_hybrid == ""
  ) %>%
  mutate(taxon_name_norm = norm_name(taxon_name)) %>%
  distinct(taxon_name_norm, .keep_all = TRUE) %>%
  arrange(taxon_name_norm)

accepted_rows <- wcvp_acc %>%
  transmute(
    query_name = taxon_name_norm,
    status = "Accepted",
    plant_name_id = plant_name_id,
    ipni_id = ipni_id,
    powo_id = powo_id,
    taxon_rank = taxon_rank,
    infraspecific_rank = infraspecific_rank,
    infraspecies = infraspecies,
    family = family,
    genus = genus,
    species = species,
    taxon_authors = taxon_authors,
    first_published = first_published,
    lifeform_description = lifeform_description,
    climate_description = climate_description,
    homotypic_synonym = homotypic_synonym,
    nomenclatural_remarks = nomenclatural_remarks,
    accepted_name = taxon_name_norm
  )

# Species-rank non-hybrid synonyms pointing to accepted PH endemics
acc_lookup <- wcvp_acc %>%
  select(
    accepted_plant_name_id = plant_name_id,
    accepted_name = taxon_name_norm,
    acc_family = family,
    acc_powo_id = powo_id,
    acc_first_published = first_published,
    acc_lifeform_description = lifeform_description,
    acc_climate_description = climate_description
  )

synonym_rows <- wcvp_names %>%
  filter(
    accepted_plant_name_id %in% wcvp_acc$plant_name_id,
    taxon_status == "Synonym",
    taxon_rank == "Species",
    is.na(species_hybrid) | species_hybrid == "",
    is.na(genus_hybrid) | genus_hybrid == ""
  ) %>%
  mutate(taxon_name_norm = norm_name(taxon_name)) %>%
  inner_join(acc_lookup, by = "accepted_plant_name_id") %>%
  filter(taxon_name_norm != accepted_name, !(taxon_name_norm %in% wcvp_acc$taxon_name_norm)) %>%
  transmute(
    query_name = taxon_name_norm,
    status = "Synonym",
    plant_name_id = plant_name_id,
    ipni_id = ipni_id,
    powo_id = acc_powo_id,
    taxon_rank = taxon_rank,
    infraspecific_rank = infraspecific_rank,
    infraspecies = infraspecies,
    family = acc_family,
    genus = genus,
    species = species,
    taxon_authors = taxon_authors,
    first_published = acc_first_published,
    lifeform_description = acc_lifeform_description,
    climate_description = acc_climate_description,
    homotypic_synonym = homotypic_synonym,
    nomenclatural_remarks = nomenclatural_remarks,
    accepted_name = accepted_name
  )

ph_query_names <- bind_rows(accepted_rows, synonym_rows) %>%
  distinct(query_name, accepted_name, status, .keep_all = TRUE) %>%
  arrange(accepted_name, desc(status == "Accepted"), query_name)

# Distribution summary used by later scripts to flag foreign homonyms and non-PH infraspecific names
wcvp_dist_summary <- wcvp_distributions %>%
  filter(introduced == 0, extinct == 0, location_doubtful == 0) %>%
  group_by(plant_name_id) %>%
  summarise(
    has_phi = any(area_code_l3 == "PHI"),
    has_non_phi = any(area_code_l3 != "PHI"),
    wcvp_phi_endemic = has_phi & !has_non_phi,
    wcvp_native_areas = paste(sort(unique(area_code_l3)), collapse = "; "),
    .groups = "drop"
  )

wcvp_clean <- wcvp_names %>%
  mutate(taxon_name_norm = norm_name(taxon_name)) %>%
  left_join(wcvp_dist_summary, by = "plant_name_id")

wcvp_acc_area <- wcvp_clean %>%
  filter(taxon_status == "Accepted") %>%
  select(
    acc_plant_name_id = plant_name_id,
    acc_wcvp_phi_endemic = wcvp_phi_endemic,
    acc_wcvp_has_phi = has_phi,
    acc_wcvp_native_areas = wcvp_native_areas
  )

wcvp_clean <- wcvp_clean %>%
  left_join(wcvp_acc_area, by = c("accepted_plant_name_id" = "acc_plant_name_id")) %>%
  mutate(
    eff_phi_endemic = if_else(taxon_status == "Accepted", coalesce(wcvp_phi_endemic, FALSE), coalesce(acc_wcvp_phi_endemic, FALSE)),
    eff_has_phi = if_else(taxon_status == "Accepted", coalesce(has_phi, FALSE), coalesce(acc_wcvp_has_phi, FALSE))
  )

dup_q <- ph_query_names %>%
  count(query_name) %>%
  filter(n > 1L) %>%
  pull(query_name)

foreign_wcvp_homonym_names <- wcvp_clean %>%
  filter(
    taxon_name_norm %in% ph_query_names$query_name[ph_query_names$status == "Synonym"],
    !eff_phi_endemic,
    !is.na(coalesce(wcvp_native_areas, acc_wcvp_native_areas))
  ) %>%
  pull(taxon_name_norm) %>%
  unique()

sp_query_pool <- unique(ph_query_names$query_name[ph_query_names$taxon_rank == "Species"])
non_ph_infra_trinomials <- wcvp_clean %>%
  filter(
    taxon_rank != "Species",
    paste(genus, species) %in% sp_query_pool,
    !eff_has_phi,
    !is.na(coalesce(wcvp_native_areas, acc_wcvp_native_areas))
  ) %>%
  pull(taxon_name_norm) %>%
  unique()

ph_query_names <- ph_query_names %>%
  mutate(
    has_foreign_wcvp_homonym = (status == "Synonym") & (query_name %in% foreign_wcvp_homonym_names),
    is_homonym_query_name = (query_name %in% dup_q) | has_foreign_wcvp_homonym
  )
attr(ph_query_names, "non_ph_infra_trinomials") <- non_ph_infra_trinomials

dir.create("data/cache", recursive = TRUE, showWarnings = FALSE)
saveRDS(ph_query_names, "data/cache/ph_query_names.rds")

message(sprintf(
  "Saved data/cache/ph_query_names.rds: %d total query rows (%d WCVP accepted PH endemics + %d species-rank synonyms; %d internal dup + %d foreign homonym synonyms flagged).",
  nrow(ph_query_names),
  sum(ph_query_names$status == "Accepted"),
  sum(ph_query_names$status == "Synonym"),
  length(dup_q),
  sum(ph_query_names$has_foreign_wcvp_homonym)
))
