# 02b_ncbi_provenance.R
# Fetch NCBI GenBank source provenance qualifiers (geo_loc_name/country,
# specimen_voucher/bio_material/culture_collection, and isolate/strain) via
# batched E-utilities esummary v2.0 JSON for all verified UIDs of sequenced
# Philippine endemic species, and optionally merge literature-verified vouchers
# from data/voucher_overrides.csv.

library(dplyr)
library(httr2)

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

query_names_file <- "data/cache/ph_query_names.rds"
ncbi_cache_file  <- "data/cache/ncbi_cache.rds"
prov_cache_file  <- "data/cache/ncbi_provenance_cache.rds"
override_file    <- "data/voucher_overrides.csv"
out_file         <- "outputs/ncbi_provenance_summary.csv"

# Set TRUE to backfill /isolate metadata for previously cached UIDs
backfill_isolate <- TRUE

api_key <- trimws(Sys.getenv("NCBI_API_KEY", Sys.getenv("ENTREZ_KEY", "")))
sleep_sec <- if (nzchar(api_key)) 0.15 else 0.40

ph_query_names <- readRDS(query_names_file)
ncbi_cache     <- readRDS(ncbi_cache_file)

# Collect exact verified UIDs per accepted_name using the same foreign-homonym guard as 02_ncbi_counts.R
acc_names <- ph_query_names %>%
  filter(status == "Accepted") %>%
  distinct(accepted_name) %>%
  arrange(accepted_name) %>%
  pull(accepted_name)

group_split <- split(ph_query_names, ph_query_names$accepted_name)

species_uids <- lapply(acc_names, function(acc) {
  g_df <- group_split[[acc]]
  syn_q <- unique(g_df$query_name[g_df$status == "Synonym"])
  all_q <- unique(c(acc, syn_q))

  foreign_hom_syns <- if ("has_foreign_wcvp_homonym" %in% names(g_df)) {
    unique(g_df$query_name[g_df$status == "Synonym" & coalesce(g_df$has_foreign_wcvp_homonym, FALSE)])
  } else {
    character(0)
  }

  rejected_foreign_syns <- character(0)
  for (hs in intersect(foreign_hom_syns, names(ncbi_cache))) {
    r_hs <- ncbi_cache[[hs]]
    if (isTRUE(r_hs$nuccore_total > 0L)) {
      sci_nms <- r_hs$tax_sci_names %||% character(0)
      if (length(sci_nms) == 0L || any(!(sci_nms %in% all_q))) {
        rejected_foreign_syns <- c(rejected_foreign_syns, hs)
      }
    }
  }

  valid_names <- setdiff(intersect(all_q, names(ncbi_cache)), rejected_foreign_syns)
  uids <- unique(unlist(lapply(valid_names, function(nm) ncbi_cache[[nm]]$total_uids %||% character(0))))
  uids[nzchar(uids)]
})
names(species_uids) <- acc_names

all_uids <- unique(unlist(species_uids))
message(sprintf("Resolved %d unique verified NCBI UIDs across %d sequenced species.",
                length(all_uids), sum(lengths(species_uids) > 0L)))

# Heuristic detector for herbarium voucher strings stored in /isolate or /strain
HERBARIUM_CODES <- paste(c(
  "PNH", "CAHUP", "PUH", "USTH", "CEBU", "LBC", "CMUH", "FEUH", "PNI", "PPI",
  "L", "K", "US", "MO", "NY", "SING", "BO", "E", "A", "GH", "BM", "P", "B",
  "G", "W", "UC", "MICH", "F", "CANB", "NSW", "BRI", "TI", "KYO", "TNS",
  "PE", "KUN", "TAI", "SAN", "KEP", "BKF", "BRIT", "CAS", "DS", "MIN", "OS"
), collapse = "|")

is_voucher_like_isolate <- function(x) {
  if (is.na(x) || !nzchar(trimws(x))) return(FALSE)
  s <- trimws(x)
  # 1. Explicit voucher mention
  if (grepl("\\bvoucher\\b", s, ignore.case = TRUE)) return(TRUE)
  # 2. Index Herbariorum code in parentheses or paired with a catalog/collector number
  if (grepl(sprintf("\\((?:%s)\\)", HERBARIUM_CODES), s, perl = TRUE)) return(TRUE)
  if (grepl(sprintf("\\b(?:%s)[-\\s:#]*\\d{2,}", HERBARIUM_CODES), s, perl = TRUE)) return(TRUE)
  # 3. Collector surname + collection number (e.g. "Pelser 1234", "Co 3456", "Merrill 987")
  if (grepl("^[A-Z][a-z]{1,20}(?:\\s+(?:et\\s+al\\.?|[A-Z][a-z]{1,20}))?\\s+[A-Z]{0,3}[- ]?\\d{2,6}\\b", s, perl = TRUE)) {
    return(TRUE)
  }
  FALSE
}

parse_qualifiers <- function(subtype_str, subname_str) {
  if (is.null(subtype_str) || !nzchar(subtype_str) || is.null(subname_str)) {
    return(list(
      geo = NA_character_, voucher = NA_character_,
      isolate = NA_character_, isolate_voucher_like = FALSE,
      is_cultivated = FALSE
    ))
  }
  keys <- strsplit(as.character(subtype_str), "|", fixed = TRUE)[[1]]
  vals <- strsplit(as.character(subname_str), "|", fixed = TRUE)[[1]]
  n <- min(length(keys), length(vals))
  if (n == 0L) {
    return(list(
      geo = NA_character_, voucher = NA_character_,
      isolate = NA_character_, isolate_voucher_like = FALSE,
      is_cultivated = FALSE
    ))
  }
  keys <- tolower(trimws(keys[seq_len(n)]))
  vals <- trimws(vals[seq_len(n)])

  geo_idx <- which(keys %in% c("country", "geo_loc_name"))
  vch_idx <- which(keys %in% c("specimen_voucher", "bio_material", "culture_collection"))
  iso_idx <- which(keys %in% c("isolate", "strain"))

  geo_val <- if (length(geo_idx) > 0L) paste(unique(vals[geo_idx][nzchar(vals[geo_idx])]), collapse = "; ") else NA_character_
  vch_val <- if (length(vch_idx) > 0L) paste(unique(vals[vch_idx][nzchar(vals[vch_idx])]), collapse = "; ") else NA_character_
  iso_val <- if (length(iso_idx) > 0L) paste(unique(vals[iso_idx][nzchar(vals[iso_idx])]), collapse = "; ") else NA_character_

  if (!is.na(geo_val) && !nzchar(geo_val)) geo_val <- NA_character_
  if (!is.na(vch_val) && !nzchar(vch_val)) vch_val <- NA_character_
  if (!is.na(iso_val) && !nzchar(iso_val)) iso_val <- NA_character_

  iso_vch_flag <- is.na(vch_val) && !is.na(iso_val) &&
    any(vapply(vals[iso_idx], is_voucher_like_isolate, logical(1)))

  cult_flag <- any(keys == "cultivar") ||
    (!is.na(geo_val) && grepl("botanic|garden|cultivated|greenhouse", geo_val, ignore.case = TRUE))

  list(
    geo = geo_val,
    voucher = vch_val,
    isolate = iso_val,
    isolate_voucher_like = iso_vch_flag,
    is_cultivated = cult_flag
  )
}

prov_cache <- if (file.exists(prov_cache_file)) readRDS(prov_cache_file) else list()
missing_uids <- setdiff(all_uids, names(prov_cache))
if (isTRUE(backfill_isolate) && length(prov_cache) > 0L) {
  stale_uids <- intersect(
    all_uids,
    names(prov_cache)[vapply(prov_cache, function(x) !isTRUE(x$isolate_checked), logical(1))]
  )
  missing_uids <- unique(c(missing_uids, stale_uids))
}
message(sprintf("Cached UIDs: %d | Remaining to fetch/backfill: %d", length(prov_cache), length(missing_uids)))

if (length(missing_uids) > 0L) {
  batch_size <- 200L
  batches <- split(missing_uids, ceiling(seq_along(missing_uids) / batch_size))
  message(sprintf("Fetching %d esummary v2.0 batches (batch_size = %d)...", length(batches), batch_size))

  for (bi in seq_along(batches)) {
    b_uids <- batches[[bi]]
    form_body <- list(
      db = "nuccore",
      id = paste(b_uids, collapse = ","),
      retmode = "json",
      version = "2.0"
    )
    if (nzchar(api_key)) form_body$api_key <- api_key

    Sys.sleep(sleep_sec)
    resp <- request("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi") %>%
      req_body_form(!!!form_body) %>%
      req_retry(
        max_tries = 6,
        is_transient = ~ resp_status(.x) %in% c(429L, 500L, 502L, 503L, 504L),
        backoff = ~ 2 * .x
      ) %>%
      req_timeout(45) %>%
      req_perform()

    js <- resp_body_json(resp, simplifyVector = FALSE)
    res <- js$result %||% list()

    for (u in b_uids) {
      rec <- res[[u]]
      if (is.null(rec) || !is.list(rec)) {
        prov_cache[[u]] <- list(
          uid = u, accession = NA_character_, geo = NA_character_,
          voucher = NA_character_, isolate = NA_character_,
          isolate_voucher_like = FALSE, isolate_checked = TRUE,
          is_cultivated = FALSE, status = "missing"
        )
      } else {
        q <- parse_qualifiers(rec$subtype %||% "", rec$subname %||% "")
        prov_cache[[u]] <- list(
          uid = u,
          accession = as.character(rec$accessionversion %||% rec$caption %||% NA_character_),
          geo = q$geo,
          voucher = q$voucher,
          isolate = q$isolate,
          isolate_voucher_like = q$isolate_voucher_like,
          isolate_checked = TRUE,
          is_cultivated = q$is_cultivated,
          status = "ok"
        )
      }
    }
    if (bi %% 5L == 0L || bi == length(batches)) {
      saveRDS(prov_cache, prov_cache_file)
      message(sprintf("  Batch %d/%d complete (%d cached).", bi, length(batches), length(prov_cache)))
    }
  }
}

# Optional manual curation table for literature-verified vouchers
norm_acc <- function(x) toupper(sub("\\.\\d+$", "", trimws(as.character(x %||% ""))))
override_accs <- character(0)
if (file.exists(override_file)) {
  ov_df <- read.csv(override_file, stringsAsFactors = FALSE)
  if ("accession" %in% names(ov_df) && nrow(ov_df) > 0L) {
    override_accs <- unique(norm_acc(ov_df$accession))
    override_accs <- override_accs[nzchar(override_accs)]
    message(sprintf("Loaded %d literature-verified voucher override accessions from %s.",
                    length(override_accs), override_file))
  }
}

# Build per-UID table
uid_df <- bind_rows(lapply(all_uids, function(u) {
  x <- prov_cache[[u]]
  acc_clean <- norm_acc(x$accession %||% "")
  has_formal <- !is.na(x$voucher %||% NA_character_) && nzchar(x$voucher %||% "")
  has_iso    <- !has_formal && isTRUE(x$isolate_voucher_like)
  has_lit    <- nzchar(acc_clean) && (acc_clean %in% override_accs)
  tibble(
    uid = u,
    accession = x$accession %||% NA_character_,
    geo = x$geo %||% NA_character_,
    voucher = x$voucher %||% NA_character_,
    isolate = x$isolate %||% NA_character_,
    is_ph_geo = !is.na(x$geo) & grepl("^Philippines\\b|\\bPhilippines\\b", x$geo, ignore.case = TRUE),
    has_geo = !is.na(x$geo) & nzchar(x$geo),
    has_voucher = has_formal,
    has_isolate_voucher = has_iso,
    has_lit_voucher = has_lit,
    has_any_voucher = has_formal | has_iso | has_lit
  )
}))

# Summarize provenance per accepted species
prov_summary <- bind_rows(lapply(acc_names, function(acc) {
  uids <- species_uids[[acc]]
  if (length(uids) == 0L) {
    return(tibble(
      accepted_name = acc,
      ncbi_n_uids_checked = 0L,
      ncbi_n_with_geo = 0L,
      ncbi_n_ph_geo = 0L,
      ncbi_n_non_ph_geo = 0L,
      ncbi_n_with_voucher = 0L,
      ncbi_n_ph_vouchered = 0L,
      ncbi_n_isolate_voucher = 0L,
      ncbi_n_lit_voucher = 0L,
      ncbi_n_any_voucher = 0L,
      ncbi_n_ph_any_voucher = 0L,
      ncbi_voucher_tier = "unsequenced",
      ncbi_prov_class = "unsequenced"
    ))
  }
  sub <- uid_df[match(uids, uid_df$uid), , drop = FALSE]
  n_geo        <- sum(sub$has_geo, na.rm = TRUE)
  n_ph         <- sum(sub$is_ph_geo, na.rm = TRUE)
  n_non_ph     <- sum(sub$has_geo & !sub$is_ph_geo, na.rm = TRUE)
  n_vch        <- sum(sub$has_voucher, na.rm = TRUE)
  n_ph_vch     <- sum(sub$is_ph_geo & sub$has_voucher, na.rm = TRUE)
  n_iso_vch    <- sum(sub$has_isolate_voucher, na.rm = TRUE)
  n_lit_vch    <- sum(sub$has_lit_voucher, na.rm = TRUE)
  n_any_vch    <- sum(sub$has_any_voucher, na.rm = TRUE)
  n_ph_any_vch <- sum(sub$is_ph_geo & sub$has_any_voucher, na.rm = TRUE)

  vtier <- case_when(
    n_vch > 0L ~ "formal",
    n_lit_vch > 0L ~ "literature_verified",
    n_iso_vch > 0L ~ "isolate_only",
    TRUE ~ "none"
  )

  pclass <- case_when(
    n_ph_vch > 0L ~ "PH locality + voucher",
    n_ph > 0L ~ "PH locality (no voucher)",
    n_non_ph > 0L ~ "Non-PH locality only",
    TRUE ~ "No locality metadata"
  )

  tibble(
    accepted_name = acc,
    ncbi_n_uids_checked = nrow(sub),
    ncbi_n_with_geo = as.integer(n_geo),
    ncbi_n_ph_geo = as.integer(n_ph),
    ncbi_n_non_ph_geo = as.integer(n_non_ph),
    ncbi_n_with_voucher = as.integer(n_vch),
    ncbi_n_ph_vouchered = as.integer(n_ph_vch),
    ncbi_n_isolate_voucher = as.integer(n_iso_vch),
    ncbi_n_lit_voucher = as.integer(n_lit_vch),
    ncbi_n_any_voucher = as.integer(n_any_vch),
    ncbi_n_ph_any_voucher = as.integer(n_ph_any_vch),
    ncbi_voucher_tier = vtier,
    ncbi_prov_class = pclass
  )
}))

write.csv(prov_summary, out_file, row.names = FALSE)
cat(sprintf("\n=== NCBI GenBank Provenance Summary (%d endemic species) ===\n", nrow(prov_summary)))
print(table(prov_summary$ncbi_prov_class))
cat("\n=== Voucher Metadata Tier ===\n")
print(table(prov_summary$ncbi_voucher_tier))
cat(sprintf(
  "Total UIDs checked: %d | With geo: %d (%.1f%%) | PH geo: %d (%.1f%%) | Formal voucher: %d (%.1f%%) | Isolate-only: %d (%.1f%%) | Lit-verified: %d (%.1f%%)\n",
  nrow(uid_df),
  sum(uid_df$has_geo), 100 * mean(uid_df$has_geo),
  sum(uid_df$is_ph_geo), 100 * mean(uid_df$is_ph_geo),
  sum(uid_df$has_voucher), 100 * mean(uid_df$has_voucher),
  sum(uid_df$has_isolate_voucher), 100 * mean(uid_df$has_isolate_voucher),
  sum(uid_df$has_lit_voucher), 100 * mean(uid_df$has_lit_voucher)
))
