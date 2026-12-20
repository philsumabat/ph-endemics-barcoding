# 07_export_web_db.R
# Export the merged WCVP + NCBI + IUCN + DENR DAO 2026-20 + CITES dataset
# to a compact static JSON payload (docs/data.json) for the browser search app.

library(dplyr)
library(jsonlite)

master_path <- "outputs/ph_endemics_master.csv"
query_names_path <- "data/cache/ph_query_names.rds"
out_json <- "docs/data.json"

m <- read.csv(master_path, stringsAsFactors = FALSE)
qn <- readRDS(query_names_path)

syn_map <- qn %>%
  filter(status == "Synonym") %>%
  group_by(accepted_name) %>%
  summarise(synonyms = paste(sort(unique(query_name)), collapse = "; "), .groups = "drop")

df <- m %>%
  left_join(syn_map, by = "accepted_name") %>%
  transmute(
    sp = accepted_name,
    fam = coalesce(family, ""),
    auth = coalesce(taxon_authors, ""),
    yr = ifelse(is.na(first_published), "", as.character(first_published)),
    powo = coalesce(powo_id, ""),
    life = coalesce(lifeform_description, ""),
    clim = coalesce(climate_description, ""),
    syn = coalesce(synonyms, ""),
    syn_gb = coalesce(synonyms_with_counts, ""),
    taxid = coalesce(as.character(accepted_taxid), ""),
    seq = coalesce(as.integer(total_sequences), 0L),
    rbcl = coalesce(as.integer(total_rbcL), 0L),
    matk = coalesce(as.integer(total_matK), 0L),
    its = coalesce(as.integer(total_ITS), 0L),
    psba = coalesce(as.integer(total_psbA_trnH), 0L),
    trnl = coalesce(as.integer(total_trnL_F), 0L),
    plast = coalesce(as.integer(total_plastome), 0L),
    genes = coalesce(ncbi_genes_detected, ""),
    prov = coalesce(ncbi_prov_class, ""),
    ph_geo = coalesce(as.integer(ncbi_n_ph_geo), 0L),
    ph_vch = coalesce(as.integer(ncbi_n_ph_vouchered), 0L),
    non_ph = coalesce(as.integer(ncbi_n_non_ph_geo), 0L),
    vch = coalesce(as.integer(ncbi_n_with_voucher), 0L),
    vch_iso = if ("ncbi_n_isolate_voucher" %in% names(.)) coalesce(as.integer(ncbi_n_isolate_voucher), 0L) else 0L,
    vch_lit = if ("ncbi_n_lit_voucher" %in% names(.)) coalesce(as.integer(ncbi_n_lit_voucher), 0L) else 0L,
    syn_only = coalesce(as.logical(hidden_in_synonym_only), FALSE),
    iucn = coalesce(iucn_status, ""),
    iucn_yr = ifelse(is.na(iucn_year), NA_integer_, as.integer(iucn_year)),
    dao = coalesce(dao_2026_20_status, ""),
    cites = coalesce(cites_appendix, ""),
    prio = coalesce(is_threatened, FALSE) | coalesce(is_cites_listed, FALSE)
  ) %>%
  arrange(sp)

meta <- list(
  total_species = nrow(df),
  sequenced_species = sum(df$seq > 0L),
  ph_geo_species = sum(df$ph_geo > 0L),
  ph_vouchered_species = sum(df$ph_vch > 0L),
  priority_gaps = sum(df$prio & df$seq == 0L),
  cbol_2_species = sum(df$rbcl > 0L & df$matk > 0L),
  plastome_species = sum(df$plast > 0L),
  total_families = length(unique(df$fam[nzchar(df$fam)])),
  generated_at = format(Sys.Date(), "%Y-%m-%d"),
  backbone = "WCVP (rWCVPdata, CC BY 4.0)"
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(list(meta = meta, records = df), out_json, auto_unbox = TRUE, na = "null")

message(sprintf(
  "Wrote %s (%.2f MB): %d species, %d sequenced, %d PH-locality (%d vouchered), %d priority gaps.",
  out_json,
  file.info(out_json)$size / 1048576,
  meta$total_species,
  meta$sequenced_species,
  meta$ph_geo_species,
  meta$ph_vouchered_species,
  meta$priority_gaps
))
