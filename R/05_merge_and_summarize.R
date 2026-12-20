# 05_merge_and_summarize.R
# Merge NCBI (all-genes esummary + direct source provenance), IUCN, DENR DAO 2026-20,
# and CITES onto the 4,947 WCVP non-hybrid Philippine endemic species.

library(dplyr)
library(stringr)

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x
norm_name <- function(x) str_squish(str_replace_all(as.character(x), "\\s*×\\s*", " × "))

extract_canonical_regex <- function(x) {
  x <- gsub("\\s+", " ", trimws(as.character(x)))
  m <- regexec(
    "^([A-Z][a-z-]+\\s+(?:×\\s*)?[a-z-]+(?:\\s+(?:subsp\\.|ssp\\.|var\\.|subvar\\.|f\\.|forma|subf\\.)\\s+[a-z-]+)?)",
    x, perl = TRUE
  )
  res <- regmatches(x, m)
  out <- vapply(res, function(v) if (length(v) >= 2L) v[2] else NA_character_, character(1))
  out <- sub("\\sssp\\.\\s", " subsp. ", out)
  sub("\\sforma\\s", " f. ", out)
}

status_severity_rank <- function(x) {
  x <- as.character(x %||% "")
  case_when(
    is.na(x) | !nzchar(trimws(x)) ~ 99L,
    grepl("Extinct in the Wild|\\bEW\\b", x, ignore.case = TRUE) ~ 0L,
    grepl("Critically Endangered|possibly Extinct|\\bCR\\b|\\bEX\\b|Appendix\\s*I\\b|^I\\b", x, ignore.case = TRUE) ~ 1L,
    grepl("^Endangered|\\bEndangered\\b|\\bEN\\b|Appendix\\s*II\\b|^II\\b", x, ignore.case = TRUE) &
      !grepl("Critically Endangered", x, ignore.case = TRUE) ~ 2L,
    grepl("Vulnerable|\\bVU\\b|Appendix\\s*III\\b|^III\\b", x, ignore.case = TRUE) ~ 3L,
    grepl("Other Threatened|\\bOTS\\b", x, ignore.case = TRUE) ~ 4L,
    grepl("Near Threatened|\\bNT\\b|LR/cd|LR/nt", x, ignore.case = TRUE) ~ 5L,
    grepl("Data Deficient|\\bDD\\b", x, ignore.case = TRUE) ~ 6L,
    grepl("Least Concern|\\bLC\\b|LR/lc|Other Wildlife|\\bOWS\\b", x, ignore.case = TRUE) ~ 7L,
    TRUE ~ 8L
  )
}

read_csv_safe <- function(path, char_cols = character(0), int_cols = character(0), lgl_cols = character(0)) {
  if (!file.exists(path)) stop("Missing required input file: ", path)
  df <- read.csv(path, stringsAsFactors = FALSE)
  for (cc in intersect(char_cols, names(df))) df[[cc]] <- as.character(df[[cc]])
  for (ic in intersect(int_cols, names(df))) df[[ic]] <- as.integer(df[[ic]])
  for (lc in intersect(lgl_cols, names(df))) df[[lc]] <- as.logical(df[[lc]])
  df
}

match_external_conservation_csv <- function(csv_path, ph_query_names, name_col_candidates, status_col_candidates) {
  if (!file.exists(csv_path)) return(NULL)
  ext <- read.csv(csv_path, stringsAsFactors = FALSE)
  if (nrow(ext) == 0L) return(NULL)

  nm_col <- intersect(name_col_candidates, names(ext))[1]
  st_col <- intersect(status_col_candidates, names(ext))[1]
  if (is.na(nm_col) || is.na(st_col)) {
    warning("External CSV ", csv_path, " is missing expected name/status columns; skipping join.")
    return(NULL)
  }

  raw_nms <- norm_name(ext[[nm_col]])
  canon_nms <- extract_canonical_regex(raw_nms)
  ext_clean <- ext %>%
    transmute(
      query_name_norm = coalesce(canon_nms, raw_nms),
      ext_status = str_squish(as.character(.data[[st_col]])),
      .sev = status_severity_rank(ext_status)
    ) %>%
    filter(!is.na(query_name_norm), nzchar(query_name_norm), !is.na(ext_status), nzchar(ext_status)) %>%
    arrange(query_name_norm, .sev) %>%
    distinct(query_name_norm, .keep_all = TRUE)

  ph_query_names %>%
    mutate(q_norm = norm_name(query_name), is_acc = (status == "Accepted")) %>%
    inner_join(ext_clean, by = c("q_norm" = "query_name_norm")) %>%
    arrange(accepted_name, desc(is_acc), .sev) %>%
    group_by(accepted_name) %>%
    summarise(
      ext_status = first(ext_status),
      ext_matched_via = first(if_else(is_acc, "accepted", query_name)),
      .groups = "drop"
    )
}

run_merge_pipeline <- function(
    query_names_file = "data/cache/ph_query_names.rds",
    ncbi_path = "outputs/ncbi_barcoding_summary.csv",
    ncbi_prov_path = "outputs/ncbi_provenance_summary.csv",
    iucn_path = "outputs/iucn_status_summary.csv",
    dao_csv_path = "data/dao_2026_20.csv",
    cites_csv_path = "data/cites.csv",
    master_out = "outputs/ph_endemics_master.csv",
    family_out = "outputs/family_gap_summary.csv",
    priority_out = "outputs/priority_threatened_gaps.csv"
) {
  ph_query_names <- readRDS(query_names_file)
  accepted_base <- ph_query_names %>%
    filter(status == "Accepted") %>%
    distinct(accepted_name, .keep_all = TRUE) %>%
    arrange(accepted_name) %>%
    select(any_of(c(
      "accepted_name", "family", "ipni_id", "plant_name_id", "powo_id",
      "taxon_authors", "first_published", "lifeform_description", "climate_description"
    )))

  ncbi <- read_csv_safe(
    ncbi_path,
    char_cols = c("accepted_name", "family", "accepted_taxid", "ncbi_status", "synonyms_with_counts", "ncbi_genes_detected"),
    int_cols = c(
      "acc_total", "acc_rbcL", "acc_matK", "acc_ITS", "acc_psbA_trnH", "acc_trnL_F", "acc_plastome",
      "syn_only_total", "syn_only_rbcL", "syn_only_matK", "syn_only_ITS", "syn_only_psbA_trnH", "syn_only_trnL_F", "syn_only_plastome",
      "total_sequences", "total_rbcL", "total_matK", "total_ITS", "total_psbA_trnH", "total_trnL_F", "total_plastome"
    ),
    lgl_cols = c("homonym_synonym_hit")
  ) %>%
    select(-any_of("family"))

  iucn <- read_csv_safe(
    iucn_path,
    char_cols = c("accepted_name", "ipni_id", "iucn_query_status", "iucn_status", "matched_via", "iucn_notes"),
    int_cols = c("iucn_year")
  ) %>%
    select(any_of(c("accepted_name", "iucn_query_status", "iucn_status", "iucn_year", "matched_via", "iucn_notes")))

  dao_tbl <- match_external_conservation_csv(
    dao_csv_path, ph_query_names,
    name_col_candidates = c("scientific_name", "taxon_name", "accepted_name", "species", "Scientific_Name"),
    status_col_candidates = c("dao_status", "category", "status", "dao_category", "Category", "Status")
  )
  cites_tbl <- match_external_conservation_csv(
    cites_csv_path, ph_query_names,
    name_col_candidates = c("scientific_name", "taxon_name", "accepted_name", "FullName", "species", "Scientific_Name"),
    status_col_candidates = c("cites_appendix", "appendix", "CurrentListing", "Appendix", "status")
  )

  ncbi_prov <- if (file.exists(ncbi_prov_path)) {
    read_csv_safe(
      ncbi_prov_path,
      char_cols = c("accepted_name", "ncbi_prov_class", "ncbi_voucher_tier"),
      int_cols = c(
        "ncbi_n_uids_checked", "ncbi_n_with_geo", "ncbi_n_ph_geo",
        "ncbi_n_non_ph_geo", "ncbi_n_with_voucher", "ncbi_n_ph_vouchered",
        "ncbi_n_isolate_voucher", "ncbi_n_lit_voucher",
        "ncbi_n_any_voucher", "ncbi_n_ph_any_voucher"
      )
    )
  } else {
    tibble(
      accepted_name = character(0), ncbi_n_uids_checked = integer(0),
      ncbi_n_with_geo = integer(0), ncbi_n_ph_geo = integer(0),
      ncbi_n_non_ph_geo = integer(0), ncbi_n_with_voucher = integer(0),
      ncbi_n_ph_vouchered = integer(0), ncbi_n_isolate_voucher = integer(0),
      ncbi_n_lit_voucher = integer(0), ncbi_n_any_voucher = integer(0),
      ncbi_n_ph_any_voucher = integer(0), ncbi_voucher_tier = character(0),
      ncbi_prov_class = character(0)
    )
  }

  master <- accepted_base %>%
    left_join(ncbi, by = "accepted_name") %>%
    left_join(ncbi_prov, by = "accepted_name") %>%
    left_join(iucn, by = "accepted_name")

  if (!is.null(dao_tbl)) {
    master <- master %>%
      left_join(dao_tbl %>% rename(dao_2026_20_status = ext_status, dao_matched_via = ext_matched_via), by = "accepted_name")
  } else {
    master$dao_2026_20_status <- NA_character_
    master$dao_matched_via <- NA_character_
  }

  if (!is.null(cites_tbl)) {
    master <- master %>%
      left_join(cites_tbl %>% rename(cites_appendix = ext_status, cites_matched_via = ext_matched_via), by = "accepted_name")
  } else {
    master$cites_appendix <- NA_character_
    master$cites_matched_via <- NA_character_
  }

  master <- master %>%
    mutate(
      ncbi_status = coalesce(ncbi_status, "unqueried"),
      ncbi_queried = ncbi_status != "unqueried",
      iucn_query_status = coalesce(iucn_query_status, "unqueried"),
      iucn_queried = iucn_query_status != "unqueried",
      iucn_assessed = (iucn_query_status == "ok") & !is.na(iucn_status) & nzchar(iucn_status),
      any_ncbi = case_when(
        !is.na(total_sequences) & total_sequences > 0L ~ TRUE,
        !is.na(acc_total) & acc_total > 0L ~ TRUE,
        ncbi_status == "ok" ~ FALSE,
        TRUE ~ NA
      ),
      any_sequence = any_ncbi,
      .loc_hits = coalesce(total_rbcL, acc_rbcL, 0L) + coalesce(total_matK, acc_matK, 0L) +
        coalesce(total_ITS, acc_ITS, 0L) + coalesce(total_psbA_trnH, acc_psbA_trnH, 0L) +
        coalesce(total_trnL_F, acc_trnL_F, 0L),
      any_barcode_locus = case_when(
        .loc_hits > 0L ~ TRUE,
        ncbi_status == "ok" ~ FALSE,
        TRUE ~ NA
      ),
      ncbi_has_ph_geo = coalesce(ncbi_n_ph_geo, 0L) > 0L,
      ncbi_has_ph_vouchered = coalesce(ncbi_n_ph_vouchered, 0L) > 0L,
      hidden_in_synonym_only = case_when(
        ncbi_status == "ok" ~ (acc_total == 0L) & (syn_only_total > 0L),
        TRUE ~ NA
      ),
      is_iucn_threatened = case_when(
        iucn_query_status %in% c("unqueried", "failed") ~ NA,
        TRUE ~ iucn_status %in% c("CR", "EN", "VU")
      ),
      eff_dao_status = dao_2026_20_status,
      is_dao_threatened = !is.na(eff_dao_status) &
        grepl("Critically Endangered|Endangered|Vulnerable|Other Threatened|\\bCR\\b|\\bEN\\b|\\bVU\\b|\\bOTS\\b", eff_dao_status, ignore.case = TRUE),
      is_cites_listed = !is.na(cites_appendix) & nzchar(cites_appendix),
      is_threatened = coalesce(is_iucn_threatened, FALSE) | is_dao_threatened
    ) %>%
    select(-.loc_hits) %>%
    arrange(desc(coalesce(total_sequences, -1L)), accepted_name)

  dir.create(dirname(master_out), recursive = TRUE, showWarnings = FALSE)
  write.csv(master, master_out, row.names = FALSE)

  family_summary <- master %>%
    group_by(family) %>%
    summarise(
      n_species = n(),
      n_ncbi_ok = sum(ncbi_status == "ok"),
      n_iucn_queried = sum(iucn_queried),
      n_iucn_assessed = sum(iucn_assessed),
      n_with_any_seq = sum(coalesce(any_sequence, FALSE)),
      pct_with_any_seq_of_queried = if_else(
        n_ncbi_ok > 0L,
        round(100 * sum(coalesce(any_sequence, FALSE) & ncbi_status == "ok") / n_ncbi_ok, 1),
        NA_real_
      ),
      pct_with_any_seq_all = round(100 * n_with_any_seq / n_species, 1),
      n_with_barcode_locus = sum(coalesce(any_barcode_locus, FALSE)),
      n_with_plastome = sum(coalesce(total_plastome, 0L) > 0L),
      n_ph_geo_ncbi = sum(coalesce(ncbi_has_ph_geo, FALSE)),
      n_ph_vouchered_ncbi = sum(coalesce(ncbi_has_ph_vouchered, FALSE)),
      n_iucn_threatened = sum(coalesce(is_iucn_threatened, FALSE)),
      n_dao_threatened = sum(is_dao_threatened),
      n_cites_listed = sum(is_cites_listed),
      n_threatened_unsequenced = sum(
        (coalesce(is_threatened, FALSE) | is_cites_listed) & (any_sequence %in% FALSE) &
          ncbi_status == "ok"
      ),
      .groups = "drop"
    ) %>%
    arrange(desc(n_species), family)

  write.csv(family_summary, family_out, row.names = FALSE)

  priority_gaps <- master %>%
    filter(
      coalesce(is_threatened, FALSE) | is_cites_listed,
      ncbi_status == "ok",
      any_sequence %in% FALSE
    ) %>%
    mutate(
      .sev_iucn = status_severity_rank(iucn_status),
      .sev_dao  = status_severity_rank(eff_dao_status),
      .sev_cites = status_severity_rank(cites_appendix),
      .worst_sev = pmin(.sev_iucn, .sev_dao, .sev_cites, na.rm = TRUE)
    ) %>%
    arrange(.worst_sev, .sev_iucn, .sev_dao, .sev_cites, family, accepted_name) %>%
    select(
      accepted_name, family, ipni_id, powo_id,
      iucn_status, matched_via,
      dao_2026_20_status, cites_appendix
    )

  write.csv(priority_gaps, priority_out, row.names = FALSE)

  message(sprintf(
    "Master: %d WCVP endemic species | %d NCBI ok | %d with verified NCBI seq (%d PH locality, %d PH+voucher) | %d hidden in synonyms only | %d priority unsequenced.",
    nrow(master),
    sum(master$ncbi_status == "ok"),
    sum(coalesce(master$any_sequence, FALSE)),
    sum(coalesce(master$ncbi_has_ph_geo, FALSE)),
    sum(coalesce(master$ncbi_has_ph_vouchered, FALSE)),
    sum(coalesce(master$hidden_in_synonym_only, FALSE)),
    nrow(priority_gaps)
  ))

  invisible(list(master = master, family_summary = family_summary, priority_gaps = priority_gaps))
}

if (!exists("skip_main") || !isTRUE(skip_main)) {
  run_merge_pipeline()
  if (file.exists("R/07_export_web_db.R")) {
    source("R/07_export_web_db.R")
  }
}
