# 04_iucn_status.R
# Fetch IUCN Red List categories for accepted Philippine endemics (with binomial-only synonym fallback)
# Enforces latest == TRUE, Global scope (code == "1"), kingdom == "PLANTAE", and WCVP authority checks.

library(rredlist)
library(dplyr)
library(stringr)

test_mode <- FALSE
test_n <- 200L
max_minutes <- 60
max_consec_failures <- 15L
use_cache <- TRUE
cache_file <- "data/cache/iucn_cache.rds"
out_file <- "outputs/iucn_status_summary.csv"
save_every <- 25L
req_sleep <- 0.2

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

clean_auth <- function(x) {
  if (is.null(x) || length(x) == 0L || is.na(x) || !nzchar(trimws(x))) return(NA_character_)
  x <- gsub("&amp;", "&", x, fixed = TRUE)
  x <- gsub("&#39;|&apos;", "'", x)
  conv <- suppressWarnings(iconv(x, to = "ASCII//TRANSLIT"))
  if (!is.na(conv)) x <- conv
  x <- tolower(x)
  x <- gsub("\\band\\b", "&", x)
  x <- gsub("\\bmerrill\\b", "merr", x)
  x <- gsub("\\blinnaeus\\b", "l", x)
  x <- gsub("\\bde\\s+candolle\\b", "dc", x)
  x <- gsub("\\blamarck\\b", "lam", x)
  x <- gsub("\\bwilldenow\\b", "willd", x)
  x <- gsub("\\bblume\\b", "bl", x)
  x <- gsub("(?:\\b[a-z]\\.\\s*)+(?=[a-z]{2,})", "", x, perl = TRUE)
  gsub("[[:space:].'\"`^~,-]+", "", x)
}

authors_compatible <- function(wcvp_auth, iucn_auth) {
  w_raw <- clean_auth(wcvp_auth)
  i_raw <- clean_auth(iucn_auth)
  if (is.na(w_raw) || is.na(i_raw)) return(TRUE)
  if (identical(w_raw, i_raw)) return(TRUE)

  w_str <- gsub("&amp;", "&", wcvp_auth, fixed = TRUE)
  i_str <- gsub("&amp;", "&", iucn_auth, fixed = TRUE)
  w_has_par <- grepl("\\([^)]+\\)", w_str)
  i_has_par <- grepl("\\([^)]+\\)", i_str)
  if (w_has_par && i_has_par) {
    w_bas <- clean_auth(str_match(w_str, "\\(([^)]+)\\)")[, 2])
    i_bas <- clean_auth(str_match(i_str, "\\(([^)]+)\\)")[, 2])
    if (!is.na(w_bas) && !is.na(i_bas) && nzchar(w_bas) && nzchar(i_bas) && !identical(w_bas, i_bas)) {
      return(FALSE)
    }
  }

  w_np <- gsub("\\([^)]*\\)", "", w_str)
  i_np <- gsub("\\([^)]*\\)", "", i_str)

  get_parts <- function(s) {
    s <- trimws(s)
    if (!nzchar(s)) return(character(0))
    parts <- c(s)
    if (grepl("\\bex\\b", s, ignore.case = TRUE)) {
      parts <- c(
        parts,
        sub("^.*\\bex\\s+", "", s, ignore.case = TRUE),
        sub("\\s+ex\\b.*$", "", s, ignore.case = TRUE)
      )
    }
    unique(na.omit(vapply(parts, clean_auth, character(1))))
  }

  w_parts <- get_parts(w_np)
  i_parts <- get_parts(i_np)
  if (length(intersect(w_parts, i_parts)) > 0L) return(TRUE)
  FALSE
}

CAT_SEVERITY <- c("EX" = 9L, "EW" = 8L, "CR" = 7L, "EN" = 6L, "VU" = 5L,
                  "NT" = 4L, "LR/cd" = 4L, "LR/nt" = 4L, "LC" = 3L, "LR/lc" = 3L, "DD" = 2L, "NE" = 1L)

rl_query_one <- function(genus_val, species_val, expected_authors, key,
                         attempts = 3L, base_wait = 0.6, sleep_sec = req_sleep,
                         query_fn = NULL) {
  if (is.null(query_fn)) query_fn <- rredlist::rl_species
  if (is.na(genus_val) || is.na(species_val) || !nzchar(trimws(genus_val)) || !nzchar(trimws(species_val))) {
    return(list(state = "not_found"))
  }

  res <- NULL
  last_err <- NULL
  for (k in seq_len(attempts)) {
    Sys.sleep(sleep_sec)
    out <- tryCatch(
      query_fn(genus = str_squish(genus_val), species = str_squish(species_val), key = key),
      error = function(e) e
    )
    if (!inherits(out, "error")) {
      res <- out
      break
    }
    msg <- conditionMessage(out)
    if (grepl("HTTP 401|Token not valid|Unauthorized", msg, ignore.case = TRUE)) {
      stop("IUCN API authentication failed (HTTP 401): check IUCN_REDLIST_KEY.")
    }
    if (grepl("HTTP 404|No results returned|status 404|\\(404\\)", msg, ignore.case = TRUE)) {
      return(list(state = "not_found"))
    }
    last_err <- msg
    if (k < attempts) Sys.sleep(base_wait * 2^(k - 1L))
  }

  if (is.null(res)) {
    return(list(state = "failed", error = last_err %||% "unknown IUCN error"))
  }

  king <- toupper(trimws(as.character(res$taxon$kingdom_name %||% "")))
  if (!identical(king, "PLANTAE")) {
    reason <- paste0("kingdom=", king)
    warning(sprintf("IUCN non-PLANTAE match rejected for %s %s (%s)", genus_val, species_val, reason))
    return(list(state = "rejected_homonym", reason = reason))
  }

  iucn_auth <- as.character(res$taxon$authority %||% "")
  if (!authors_compatible(expected_authors, iucn_auth)) {
    reason <- sprintf("WCVP='%s' vs IUCN='%s'", expected_authors %||% "NA", iucn_auth)
    warning(sprintf("IUCN authority mismatch rejected for %s %s (%s)", genus_val, species_val, reason))
    return(list(state = "rejected_homonym", reason = reason))
  }

  a <- res$assessments
  if (is.null(a) || !is.data.frame(a) || nrow(a) == 0L) {
    return(list(state = "not_found"))
  }
  if ("latest" %in% names(a)) {
    a <- a[!is.na(a$latest) & a$latest, , drop = FALSE]
  }
  if ("scopes" %in% names(a) && nrow(a) > 0L) {
    is_global <- vapply(a$scopes, function(sc) {
      if (is.data.frame(sc) && "code" %in% names(sc)) {
        return(any(as.character(sc$code) == "1", na.rm = TRUE))
      }
      if (is.list(sc) && length(sc) > 0L) {
        if ("code" %in% names(sc)) return(any(as.character(sc$code) == "1", na.rm = TRUE))
        return(any(vapply(sc, function(item) {
          is.list(item) && identical(as.character(item$code %||% ""), "1")
        }, logical(1))))
      }
      FALSE
    }, logical(1))
    a <- a[is_global, , drop = FALSE]
  }
  if (nrow(a) == 0L) {
    return(list(state = "not_found"))
  }

  sev_vec <- coalesce(unname(CAT_SEVERITY[as.character(a$red_list_category_code)]), 0L)
  a <- a[order(-suppressWarnings(as.integer(a$year_published)), -sev_vec), , drop = FALSE]
  cat_code <- as.character(a$red_list_category_code[1])
  yr <- suppressWarnings(as.integer(a$year_published[1]))
  if (is.na(cat_code) || !nzchar(cat_code)) {
    return(list(state = "not_found"))
  }

  list(
    state = "ok",
    category = cat_code,
    year_published = yr,
    iucn_authority = iucn_auth
  )
}

query_iucn_species <- function(row_acc, syn_tbl, key, sleep_sec = req_sleep, query_fn = NULL) {
  acc <- row_acc$accepted_name[1]
  notes <- character(0)

  acc_res <- rl_query_one(
    row_acc$genus[1], row_acc$species[1],
    row_acc$taxon_authors[1], key, sleep_sec = sleep_sec, query_fn = query_fn
  )

  if (acc_res$state == "ok") {
    return(data.frame(
      accepted_name = acc,
      ipni_id = row_acc$ipni_id[1],
      iucn_query_status = "ok",
      iucn_status = acc_res$category,
      iucn_year = acc_res$year_published,
      matched_via = "accepted",
      iucn_notes = "",
      stringsAsFactors = FALSE
    ))
  }

  if (acc_res$state == "failed") {
    return(data.frame(
      accepted_name = acc,
      ipni_id = row_acc$ipni_id[1],
      iucn_query_status = "failed",
      iucn_status = NA_character_,
      iucn_year = NA_integer_,
      matched_via = NA_character_,
      iucn_notes = paste0("accepted_failed: ", acc_res$error),
      stringsAsFactors = FALSE
    ))
  }

  if (acc_res$state == "rejected_homonym") {
    notes <- c(notes, sprintf("rejected_accepted(%s): %s", acc, acc_res$reason))
  }

  syn_matches <- list()
  any_failed <- FALSE

  if (!is.null(syn_tbl) && nrow(syn_tbl) > 0L) {
    for (j in seq_len(nrow(syn_tbl))) {
      r_j <- rl_query_one(
        syn_tbl$genus[j], syn_tbl$species[j],
        syn_tbl$taxon_authors[j], key, sleep_sec = sleep_sec, query_fn = query_fn
      )
      if (r_j$state == "ok") {
        r_j$query_name <- syn_tbl$query_name[j]
        syn_matches[[length(syn_matches) + 1L]] <- r_j
      } else if (r_j$state == "rejected_homonym") {
        notes <- c(notes, sprintf("rejected_syn(%s): %s", syn_tbl$query_name[j], r_j$reason))
      } else if (r_j$state == "failed") {
        any_failed <- TRUE
        notes <- c(notes, sprintf("failed_syn(%s): %s", syn_tbl$query_name[j], r_j$error))
      }
    }
  }

  if (any_failed) {
    return(data.frame(
      accepted_name = acc,
      ipni_id = row_acc$ipni_id[1],
      iucn_query_status = "failed",
      iucn_status = NA_character_,
      iucn_year = NA_integer_,
      matched_via = NA_character_,
      iucn_notes = paste(notes, collapse = "; "),
      stringsAsFactors = FALSE
    ))
  }

  if (length(syn_matches) == 0L) {
    return(data.frame(
      accepted_name = acc,
      ipni_id = row_acc$ipni_id[1],
      iucn_query_status = "not_found",
      iucn_status = NA_character_,
      iucn_year = NA_integer_,
      matched_via = NA_character_,
      iucn_notes = paste(notes, collapse = "; "),
      stringsAsFactors = FALSE
    ))
  }

  cats <- vapply(syn_matches, `[[`, character(1), "category")
  yrs <- vapply(syn_matches, function(x) x$year_published %||% NA_integer_, integer(1))
  qns <- vapply(syn_matches, `[[`, character(1), "query_name")
  sev <- coalesce(unname(CAT_SEVERITY[cats]), 0L)

  ord <- order(-coalesce(yrs, 0L), -sev)
  best <- syn_matches[[ord[1]]]

  if (length(unique(cats)) > 1L) {
    conflict_msg <- paste(sprintf("%s=%s(%s)", qns, cats, yrs), collapse = ", ")
    notes <- c(notes, paste0("synonym_conflict: ", conflict_msg))
    warning("Multiple IUCN synonym categories for ", acc, ": ", conflict_msg)
    matched_label <- best$query_name
  } else {
    matched_label <- paste(unique(qns), collapse = "; ")
  }

  data.frame(
    accepted_name = acc,
    ipni_id = row_acc$ipni_id[1],
    iucn_query_status = "ok",
    iucn_status = best$category,
    iucn_year = best$year_published %||% NA_integer_,
    matched_via = matched_label,
    iucn_notes = paste(notes, collapse = "; "),
    stringsAsFactors = FALSE
  )
}

run_iucn_pipeline <- function(
    query_names_file = "data/cache/ph_query_names.rds",
    cache_path = cache_file,
    output_path = out_file,
    target_accepted = NULL,
    use_test_mode = test_mode,
    n_test = test_n,
    limit_minutes = max_minutes,
    enable_cache = use_cache,
    checkpoint_every = save_every,
    sleep_sec = req_sleep,
    query_fn = NULL
) {
  iucn_key <- Sys.getenv("IUCN_REDLIST_KEY")
  if (is.null(query_fn) && !nzchar(iucn_key)) stop("Set IUCN_REDLIST_KEY in .Renviron before running.")

  ph_query_names <- readRDS(query_names_file)
  req_cols <- c("query_name", "status", "accepted_name", "genus", "species",
                "taxon_rank", "infraspecific_rank", "infraspecies", "taxon_authors", "homotypic_synonym")
  if (!all(req_cols %in% names(ph_query_names))) {
    stop("ph_query_names.rds is missing required columns (",
         paste(setdiff(req_cols, names(ph_query_names)), collapse = ", "),
         "); re-run R/01_wcvp_backbone.R first.")
  }

  accepted_rows <- ph_query_names %>%
    filter(status == "Accepted") %>%
    distinct(accepted_name, .keep_all = TRUE) %>%
    arrange(accepted_name)

  if (!is.null(target_accepted)) {
    accepted_rows <- accepted_rows %>% filter(accepted_name %in% target_accepted)
  } else if (use_test_mode) {
    set.seed(42)
    acc_pool <- accepted_rows$accepted_name
    sample_acc <- sample(acc_pool, min(n_test, length(acc_pool)))
    accepted_rows <- accepted_rows %>% filter(accepted_name %in% sample_acc)
  }

  # Binomial-only synonym fallback (exclude infraspecific ranks so varieties do not inherit parent species status)
  syns_by_accepted <- ph_query_names %>%
    filter(
      status == "Synonym",
      taxon_rank == "Species",
      is.na(infraspecific_rank) | !nzchar(infraspecific_rank),
      is.na(infraspecies) | !nzchar(infraspecies)
    ) %>%
    group_by(accepted_name) %>%
    summarise(
      syn_pairs = list(tibble(
        query_name = query_name,
        genus = genus,
        species = species,
        taxon_authors = taxon_authors,
        homotypic_synonym = homotypic_synonym
      )),
      .groups = "drop"
    )

  lookup_tbl <- accepted_rows %>%
    left_join(syns_by_accepted, by = "accepted_name")

  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)

  old_warn <- getOption("warn")
  options(warn = 1)
  on.exit(options(warn = old_warn), add = TRUE)

  iucn_cache <- if (enable_cache && file.exists(cache_path)) readRDS(cache_path) else list()
  failed_rows <- list()
  total_n <- nrow(lookup_tbl)
  dirty <- 0L
  consec_failures <- 0L
  start_time <- Sys.time()
  hit_limit <- FALSE

  for (i in seq_len(total_n)) {
    acc <- lookup_tbl$accepted_name[i]
    if (enable_cache && acc %in% names(iucn_cache)) next

    if (is.finite(limit_minutes) && as.numeric(difftime(Sys.time(), start_time, units = "mins")) >= limit_minutes) {
      message("Reached max_minutes (", limit_minutes, "); stopping batch cleanly.")
      hit_limit <- TRUE
      break
    }

    message(sprintf("[%d/%d] Checking IUCN: %s", i, total_n, acc))
    row_res <- query_iucn_species(lookup_tbl[i, ], lookup_tbl$syn_pairs[[i]], iucn_key, sleep_sec = sleep_sec, query_fn = query_fn)

    if (row_res$iucn_query_status == "failed") {
      failed_rows[[acc]] <- row_res
      consec_failures <- consec_failures + 1L
      if (consec_failures >= max_consec_failures) {
        warning(sprintf("Stopping IUCN batch early after %d consecutive failures (possible network outage).", consec_failures))
        hit_limit <- TRUE
        break
      }
    } else {
      consec_failures <- 0L
      iucn_cache[[acc]] <- row_res
      dirty <- dirty + 1L
      if (enable_cache && dirty >= checkpoint_every) {
        saveRDS(iucn_cache, cache_path)
        dirty <- 0L
      }
    }
  }
  if (enable_cache && dirty > 0L) {
    saveRDS(iucn_cache, cache_path)
    dirty <- 0L
  }

  if (!hit_limit && length(failed_rows) > 0L) {
    retry_accs <- names(failed_rows)
    message(sprintf("=== IUCN Pass 2 retry (%d failed species) ===", length(retry_accs)))
    Sys.sleep(3)
    for (acc in retry_accs) {
      if (is.finite(limit_minutes) && as.numeric(difftime(Sys.time(), start_time, units = "mins")) >= limit_minutes) {
        message("Reached max_minutes (", limit_minutes, ") during Pass 2 retry; stopping cleanly.")
        break
      }
      idx <- match(acc, lookup_tbl$accepted_name)
      message("Retrying IUCN: ", acc)
      row_res <- query_iucn_species(lookup_tbl[idx, ], lookup_tbl$syn_pairs[[idx]], iucn_key, sleep_sec = sleep_sec, query_fn = query_fn)
      if (row_res$iucn_query_status != "failed") {
        iucn_cache[[acc]] <- row_res
        failed_rows[[acc]] <- NULL
        dirty <- dirty + 1L
        if (enable_cache && dirty >= checkpoint_every) {
          saveRDS(iucn_cache, cache_path)
          dirty <- 0L
        }
      } else {
        failed_rows[[acc]] <- row_res
      }
    }
    if (enable_cache && dirty > 0L) saveRDS(iucn_cache, cache_path)
  }

  all_rows <- c(iucn_cache[intersect(lookup_tbl$accepted_name, names(iucn_cache))], failed_rows)
  ordered_names <- intersect(lookup_tbl$accepted_name, names(all_rows))
  iucn_df <- if (length(ordered_names) > 0L) {
    bind_rows(all_rows[ordered_names])
  } else {
    data.frame(
      accepted_name = character(0), ipni_id = character(0),
      iucn_query_status = character(0), iucn_status = character(0),
      iucn_year = integer(0), matched_via = character(0),
      iucn_notes = character(0), stringsAsFactors = FALSE
    )
  }

  write.csv(iucn_df, output_path, row.names = FALSE)
  message(sprintf(
    "Wrote %s (%d accepted species: %d ok, %d not_found, %d failed).",
    output_path, nrow(iucn_df),
    sum(iucn_df$iucn_query_status == "ok", na.rm = TRUE),
    sum(iucn_df$iucn_query_status == "not_found", na.rm = TRUE),
    sum(iucn_df$iucn_query_status == "failed", na.rm = TRUE)
  ))
  invisible(iucn_df)
}

if (!exists("skip_main") || !isTRUE(skip_main)) {
  run_iucn_pipeline()
}
