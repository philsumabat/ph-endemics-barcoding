# 02_ncbi_counts.R
# Query NCBI Taxonomy ([All Names] + Viridiplantae) and verified nuccore UIDs + esummary metadata
# Excludes UNVERIFIED / UNVERIFIED_CONTAM GenBank submissions, discovers all genes/plastomes via
# esummary, deduplicates UIDs across synonyms, and guards against foreign homonyms.

library(rentrez)
library(dplyr)
library(stringr)

if (nzchar(Sys.getenv("ENTREZ_KEY"))) {
  rentrez::set_entrez_key(Sys.getenv("ENTREZ_KEY"))
}

test_mode <- FALSE
test_n <- 200L
max_minutes <- 60
max_consec_failures <- 15L
cache_file <- "data/cache/ncbi_cache.rds"
out_file <- "outputs/ncbi_barcoding_summary.csv"
save_every <- 25L
retmax_uids <- 1000L
esummary_cap <- 500L
req_sleep <- if (nzchar(Sys.getenv("ENTREZ_KEY"))) 0.12 else 0.35

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

with_retry <- function(fn, attempts = 3L, base_wait = 0.6, sleep_sec = req_sleep) {
  for (k in seq_len(attempts)) {
    Sys.sleep(sleep_sec)
    res <- tryCatch(fn(), error = function(e) e)
    if (!inherits(res, "error")) return(res)
    if (k < attempts) Sys.sleep(base_wait * 2^(k - 1L))
  }
  stop(res)
}

check_entrez_res <- function(r, db_label) {
  if (length(r$count) != 1L || is.na(r$count)) {
    stop("Malformed Entrez ", db_label, " response: missing count")
  }
  if (!is.null(r$file)) {
    err_nodes <- tryCatch(XML::xpathSApply(r$file, "/eSearchResult/ERROR", XML::xmlValue), error = function(e) character(0))
    if (length(err_nodes) > 0L && any(nzchar(err_nodes))) {
      stop("Entrez ", db_label, " error: ", paste(err_nodes, collapse = "; "))
    }
  }
  r
}

nuccore_query <- function(term, retmax = retmax_uids, sleep_sec = req_sleep) {
  res <- with_retry(function() {
    r <- entrez_search(db = "nuccore", term = term, retmax = retmax)
    check_entrez_res(r, "nuccore")
  }, sleep_sec = sleep_sec)
  cnt <- as.integer(res$count)
  ids <- if (length(res$ids) > 0L) as.character(res$ids) else character(0)
  if (retmax > 0L && cnt > 0L && length(ids) == 0L) {
    stop("Malformed Entrez nuccore response: positive count with empty IdList")
  }
  list(count = cnt, ids = ids, truncated = isTRUE(cnt > length(ids)))
}

# Synced with KNOWN_GENE_PATTERNS (R-16)
LOCUS_FILTERS <- list(
  total     = NULL,
  rbcL      = '(rbcL[Gene] OR rbcL[Title] OR "ribulose-1,5-bisphosphate carboxylase"[Title])',
  matK      = '(matK[Gene] OR matK[Title] OR "maturase K"[Title])',
  ITS       = '("internal transcribed spacer"[Title] OR ITS1[Title] OR ITS2[Title] OR "5.8S ribosomal RNA"[Title])',
  psbA_trnH = '(psbA[Gene] OR psbA[Title] OR "psbA-trnH"[Title] OR "trnH-psbA"[Title])',
  trnL_F    = '(trnL[Gene] OR trnF[Gene] OR "trnL-trnF"[Title] OR "trnL-F"[Title] OR "tRNA-Leu"[Title])',
  plastome  = '(chloroplast[Filter] OR plastid[Filter]) AND ("complete genome"[Title] OR "complete plastid genome"[Title] OR "complete chloroplast genome"[Title] OR plastome[Title])'
)

KNOWN_GENE_PATTERNS <- list(
  "plastome"   = "(complete (chloroplast|plastid) genome|chloroplast, complete genome|plastid, complete genome|\\bplastome\\b)",
  "rbcL"       = "(\\brbcL\\b|\\brbc-?l\\b|ribulose-1,5-bisphosphate carboxylase)",
  "matK"       = "(\\bmatK\\b|\\bmat\\s*-?\\s*k\\b|maturase K)",
  "ITS"        = "(internal transcribed spacer|\\bITS1\\b|\\bITS2\\b|5\\.8S ribosomal RNA)",
  "psbA-trnH"  = "(\\bpsbA\\b|psbA-trnH|trnH-psbA)",
  "trnL-trnF"  = "(\\btrnL\\b|\\btrnF\\b|trnL-trnF|trnL-F|tRNA-Leu)",
  "ycf1"       = "\\bycf1\\b",
  "ycf2"       = "\\bycf2\\b",
  "ndhF"       = "\\bndhF\\b",
  "rps16"      = "\\brps16\\b",
  "rps4"       = "\\brps4\\b",
  "rpl16"      = "\\brpl16\\b",
  "rpl32"      = "\\brpl32\\b",
  "rpoB"       = "\\brpoB\\b",
  "rpoC1"      = "\\brpoC1\\b",
  "rpoC2"      = "\\brpoC2\\b",
  "atpB"       = "\\batpB\\b",
  "atpF-atpH"  = "(atpF-atpH|atpH-atpF|\\batpF\\b|\\batpH\\b)",
  "petB-petD"  = "(petB-petD|petD-petB|\\bpetB\\b|\\bpetD\\b)",
  "trnK"       = "\\btrnK\\b",
  "trnH"       = "\\btrnH\\b",
  "trnG"       = "\\btrnG\\b",
  "trnS-trnG"  = "(trnS-trnG|trnG-trnS|\\btrnS\\b)",
  "trnD-trnT"  = "(trnD-trnT|trnT-trnD|\\btrnD\\b|\\btrnT\\b)",
  "18S rRNA"   = "(18S ribosomal RNA|small subunit ribosomal RNA)",
  "26S/28S rRNA" = "(26S ribosomal RNA|28S ribosomal RNA|large subunit ribosomal RNA)",
  "5S rRNA"    = "5S ribosomal RNA",
  "ETS"        = "external transcribed spacer|\\bETS\\b",
  "CCS1"       = "\\bccsA\\b|\\bCCS1\\b",
  "LFY"        = "\\bLFY\\b|LEAFY",
  "RPB2"       = "\\bRPB2\\b",
  "SSR/microsatellite" = "microsatellite|simple sequence repeat"
)

# Exclude tRNA anticodons and herbarium codes from parenthetical gene symbol extraction (R-09)
PAREN_EXCLUDE_CODES <- c(
  "FLAS", "PNH", "US", "NY", "BM", "K", "L", "A", "MO", "CAS", "SEL", "SING",
  "UAA", "GAA", "UGA", "GUU", "CAU", "GAU", "CAA", "UUU", "UUC", "UUG", "CUU",
  "CUC", "CUA", "CUG", "AUU", "AUC", "AUA", "AUG", "GUU", "GUC", "GUA", "GUG",
  "GGU", "GGC", "GGA", "GGG", "CCU", "CCC", "CCA", "CCG", "ACU", "ACC", "ACA",
  "ACG", "GCU", "GCC", "GCA", "GCG", "UCU", "UCC", "UCA", "UCG", "AGU", "AGC"
)

# Component symbols already covered by composite spacer/locus labels in KNOWN_GENE_PATTERNS (R-09)
COMPOSITE_COMPONENT_MAP <- list(
  "psbA-trnH" = c("psba", "trnh"),
  "trnL-trnF" = c("trnl", "trnf"),
  "atpF-atpH" = c("atpf", "atph"),
  "petB-petD" = c("petb", "petd"),
  "trnS-trnG" = c("trns", "trng"),
  "trnD-trnT" = c("trnd", "trnt")
)

parse_esummary_record <- function(title_str, genome_str, slen_val, subname_str) {
  combined <- paste(title_str %||% "", subname_str %||% "")
  g_str <- tolower(as.character(genome_str %||% ""))
  slen_num <- suppressWarnings(as.integer(slen_val %||% 0L))
  if (is.na(slen_num)) slen_num <- 0L

  is_plastid_org <- g_str %in% c("chloroplast", "plastid") ||
    grepl("chloroplast|plastid", title_str %||% "", ignore.case = TRUE)
  is_mito_org <- g_str %in% c("mitochondrion", "mitochondrial") ||
    grepl("mitochondri", title_str %||% "", ignore.case = TRUE)

  # Bound plastome length heuristic to 50,000-250,000 bp and exclude nuclear WGS scaffolds/chromosomes (R-01 / R-09)
  is_wgs_or_chrom <- grepl("scaffold|chromosome|whole genome shotgun|contig", title_str %||% "", ignore.case = TRUE)
  is_plastome <- is_plastid_org && !is_wgs_or_chrom && (
    grepl("complete genome|complete plastid genome|complete chloroplast genome|\\bplastome\\b", title_str %||% "", ignore.case = TRUE) ||
      (slen_num >= 50000L && slen_num <= 250000L && !grepl("ribosomal RNA|spacer|partial cds", title_str %||% "", ignore.case = TRUE))
  )

  hits <- character(0)
  if (is_plastome) hits <- c(hits, "plastome")

  for (nm in setdiff(names(KNOWN_GENE_PATTERNS), "plastome")) {
    if (grepl(KNOWN_GENE_PATTERNS[[nm]], combined, ignore.case = TRUE, perl = TRUE)) {
      hits <- c(hits, nm)
    }
  }

  # Avoid redundant component tokens when composite locus is already matched (e.g. trnH when psbA-trnH is present)
  if ("psbA-trnH" %in% hits) hits <- setdiff(hits, "trnH")
  if ("trnS-trnG" %in% hits) hits <- setdiff(hits, "trnG")
  if ("trnL-trnF" %in% hits && grepl("trnT-trnL|trnL-trnT", combined, ignore.case = TRUE)) {
    # Do not falsely emit trnD-trnT when a sequence is trnT-trnL unless trnD is also present
    if (!grepl("trnD", combined, ignore.case = TRUE)) hits <- setdiff(hits, "trnD-trnT")
  }

  # Also extract parenthetical gene symbols like "(accD) gene" not in KNOWN_GENE_PATTERNS
  covered_components <- unlist(COMPOSITE_COMPONENT_MAP[intersect(names(COMPOSITE_COMPONENT_MAP), hits)], use.names = FALSE)
  paren_m <- str_match_all(title_str %||% "", "\\(([A-Za-z]{3,6}[0-9A-Za-z-]*)\\)\\s*(?:gene|pseudogene)")[[1]]
  if (nrow(paren_m) > 0L) {
    extra_g <- paren_m[, 2]
    extra_g <- extra_g[
      !tolower(extra_g) %in% tolower(hits) &
        !tolower(extra_g) %in% covered_components &
        !toupper(extra_g) %in% PAREN_EXCLUDE_CODES
    ]
    hits <- unique(c(hits, extra_g))
  }

  if (length(hits) == 0L) {
    if (is_plastid_org) {
      hits <- "other_plastid"
    } else if (is_mito_org) {
      hits <- "other_mitochondrial"
    } else {
      hits <- "other_nuclear_or_unclassified"
    }
  }

  list(
    genes = paste(unique(hits), collapse = ";"),
    is_rbcL = "rbcL" %in% hits,
    is_matK = "matK" %in% hits,
    is_ITS = "ITS" %in% hits,
    is_psbA_trnH = "psbA-trnH" %in% hits,
    is_trnL_F = "trnL-trnF" %in% hits,
    is_plastome = is_plastome
  )
}

fetch_uid_summaries <- function(uids, sleep_sec = req_sleep) {
  uids <- unique(as.character(uids[nzchar(as.character(uids))]))
  if (length(uids) == 0L) {
    return(tibble(
      uid = character(0), genes = character(0),
      is_rbcL = logical(0), is_matK = logical(0), is_ITS = logical(0),
      is_psbA_trnH = logical(0), is_trnL_F = logical(0), is_plastome = logical(0)
    ))
  }
  chunks <- split(uids, ceiling(seq_along(uids) / 200L))
  rows <- list()

  for (ch in chunks) {
    es <- with_retry(function() {
      entrez_summary(db = "nuccore", id = ch, always_return_list = TRUE)
    }, sleep_sec = sleep_sec)

    for (item in es) {
      u <- as.character(item$uid %||% "")
      parsed <- parse_esummary_record(item$title, item$genome, item$slen, item$subname)
      rows[[length(rows) + 1L]] <- tibble(
        uid = u,
        genes = parsed$genes,
        is_rbcL = parsed$is_rbcL,
        is_matK = parsed$is_matK,
        is_ITS = parsed$is_ITS,
        is_psbA_trnH = parsed$is_psbA_trnH,
        is_trnL_F = parsed$is_trnL_F,
        is_plastome = parsed$is_plastome
      )
    }
  }
  bind_rows(rows)
}

get_ncbi_info <- function(species_name, retmax = retmax_uids, sleep_sec = req_sleep) {
  tax <- with_retry(function() {
    r <- entrez_search(
      db = "taxonomy",
      term = paste0('"', species_name, '"[All Names] AND Viridiplantae[Organism]'),
      retmax = 5L
    )
    check_entrez_res(r, "taxonomy")
  }, sleep_sec = sleep_sec)
  taxids <- if (length(tax$ids) > 0L) as.character(tax$ids) else character(0)
  taxid <- if (length(taxids) > 0L) taxids[1] else NA_character_

  tax_sci_names <- character(0)
  if (length(taxids) > 0L) {
    tx_sum <- tryCatch(
      with_retry(function() {
        entrez_summary(db = "taxonomy", id = taxids, always_return_list = TRUE)
      }, sleep_sec = sleep_sec),
      error = function(e) list()
    )
    tax_sci_names <- unique(vapply(tx_sum, function(x) as.character(x$scientificname %||% ""), character(1)))
    tax_sci_names <- tax_sci_names[nzchar(tax_sci_names)]
  }

  org_q <- paste0('"', species_name, '"[Organism] AND Viridiplantae[Organism] NOT UNVERIFIED[Keyword] NOT UNVERIFIED[Title] NOT UNVERIFIED_CONTAM[Title]')
  tot <- nuccore_query(org_q, retmax = retmax, sleep_sec = sleep_sec)

  if (tot$count == 0L) {
    return(list(
      taxon_name = species_name,
      taxid = taxid,
      tax_sci_names = tax_sci_names,
      nuccore_total = 0L, total_uids = character(0), total_truncated = FALSE,
      esummary_complete = TRUE,
      uid_table = fetch_uid_summaries(character(0)),
      rbcL = 0L, rbcL_uids = character(0), rbcL_truncated = FALSE,
      matK = 0L, matK_uids = character(0), matK_truncated = FALSE,
      ITS = 0L, ITS_uids = character(0), ITS_truncated = FALSE,
      psbA_trnH = 0L, psbA_trnH_uids = character(0), psbA_trnH_truncated = FALSE,
      trnL_F = 0L, trnL_F_uids = character(0), trnL_F_truncated = FALSE,
      plastome = 0L, plastome_uids = character(0), plastome_truncated = FALSE
    ))
  }

  # If count <= esummary_cap (500), esummary on all UIDs discovers all genes + exact locus UIDs
  if (!tot$truncated && length(tot$ids) <= esummary_cap) {
    uid_tbl <- fetch_uid_summaries(tot$ids, sleep_sec = sleep_sec)
    rbcl_u <- uid_tbl$uid[uid_tbl$is_rbcL]
    matk_u <- uid_tbl$uid[uid_tbl$is_matK]
    its_u  <- uid_tbl$uid[uid_tbl$is_ITS]
    psba_u <- uid_tbl$uid[uid_tbl$is_psbA_trnH]
    trnl_u <- uid_tbl$uid[uid_tbl$is_trnL_F]
    plas_u <- uid_tbl$uid[uid_tbl$is_plastome]

    return(list(
      taxon_name = species_name,
      taxid = taxid,
      tax_sci_names = tax_sci_names,
      nuccore_total = tot$count, total_uids = tot$ids, total_truncated = FALSE,
      esummary_complete = TRUE,
      uid_table = uid_tbl,
      rbcL = length(rbcl_u), rbcL_uids = rbcl_u, rbcL_truncated = FALSE,
      matK = length(matk_u), matK_uids = matk_u, matK_truncated = FALSE,
      ITS = length(its_u), ITS_uids = its_u, ITS_truncated = FALSE,
      psbA_trnH = length(psba_u), psbA_trnH_uids = psba_u, psbA_trnH_truncated = FALSE,
      trnL_F = length(trnl_u), trnL_F_uids = trnl_u, trnL_F_truncated = FALSE,
      plastome = length(plas_u), plastome_uids = plas_u, plastome_truncated = FALSE
    ))
  }

  # Fallback for > esummary_cap sequence taxa (R-02): run targeted locus queries FIRST and merge their UIDs
  # with head(tot$ids, 200L) so ncbi_genes_detected is never blinded by WGS scaffolds
  r_rbcl <- nuccore_query(paste0(org_q, " AND ", LOCUS_FILTERS$rbcL),      retmax = retmax, sleep_sec = sleep_sec)
  r_matk <- nuccore_query(paste0(org_q, " AND ", LOCUS_FILTERS$matK),      retmax = retmax, sleep_sec = sleep_sec)
  r_its  <- nuccore_query(paste0(org_q, " AND ", LOCUS_FILTERS$ITS),       retmax = retmax, sleep_sec = sleep_sec)
  r_psba <- nuccore_query(paste0(org_q, " AND ", LOCUS_FILTERS$psbA_trnH), retmax = retmax, sleep_sec = sleep_sec)
  r_trnl <- nuccore_query(paste0(org_q, " AND ", LOCUS_FILTERS$trnL_F),    retmax = retmax, sleep_sec = sleep_sec)
  r_plas <- nuccore_query(paste0(org_q, " AND ", LOCUS_FILTERS$plastome),  retmax = retmax, sleep_sec = sleep_sec)

  locus_uids <- unique(c(
    head(r_rbcl$ids, 200L), head(r_matk$ids, 200L), head(r_its$ids, 200L),
    head(r_psba$ids, 200L), head(r_trnl$ids, 200L), head(r_plas$ids, 200L)
  ))
  sample_uids <- unique(c(locus_uids, head(tot$ids, 200L)))
  uid_tbl <- fetch_uid_summaries(sample_uids, sleep_sec = sleep_sec)

  # Ensure UIDs returned by targeted LOCUS_FILTERS (e.g. annotated plastomes or scaffolds with [Gene] tags)
  # reflect their matched barcode locus in uid_tbl and ncbi_genes_detected (R-02)
  if (nrow(uid_tbl) > 0L) {
    add_locus_token <- function(genes_vec, cond_vec, token) {
      ifelse(
        cond_vec,
        vapply(genes_vec, function(g) {
          toks <- setdiff(unlist(strsplit(g, ";", fixed = TRUE)), c("other_nuclear_or_unclassified", "other_plastid"))
          paste(unique(c(toks, token)), collapse = ";")
        }, character(1)),
        genes_vec
      )
    }
    uid_tbl <- uid_tbl %>%
      mutate(
        is_rbcL = is_rbcL | (uid %in% r_rbcl$ids),
        is_matK = is_matK | (uid %in% r_matk$ids),
        is_ITS = is_ITS | (uid %in% r_its$ids),
        is_psbA_trnH = is_psbA_trnH | (uid %in% r_psba$ids),
        is_trnL_F = is_trnL_F | (uid %in% r_trnl$ids),
        is_plastome = is_plastome | (uid %in% r_plas$ids),
        genes = add_locus_token(genes, is_rbcL, "rbcL"),
        genes = add_locus_token(genes, is_matK, "matK"),
        genes = add_locus_token(genes, is_ITS, "ITS"),
        genes = add_locus_token(genes, is_psbA_trnH, "psbA-trnH"),
        genes = add_locus_token(genes, is_trnL_F, "trnL-trnF"),
        genes = add_locus_token(genes, is_plastome, "plastome")
      )
  }

  list(
    taxon_name = species_name,
    taxid = taxid,
    tax_sci_names = tax_sci_names,
    nuccore_total = tot$count, total_uids = tot$ids, total_truncated = tot$truncated,
    esummary_complete = FALSE,
    uid_table = uid_tbl,
    rbcL = r_rbcl$count, rbcL_uids = r_rbcl$ids, rbcL_truncated = r_rbcl$truncated,
    matK = r_matk$count, matK_uids = r_matk$ids, matK_truncated = r_matk$truncated,
    ITS = r_its$count, ITS_uids = r_its$ids, ITS_truncated = r_its$truncated,
    psbA_trnH = r_psba$count, psbA_trnH_uids = r_psba$ids, psbA_trnH_truncated = r_psba$truncated,
    trnL_F = r_trnl$count, trnL_F_uids = r_trnl$ids, trnL_F_truncated = r_trnl$truncated,
    plastome = r_plas$count, plastome_uids = r_plas$ids, plastome_truncated = r_plas$truncated
  )
}

summarize_genes_detected <- function(uid_tables_list) {
  comb <- bind_rows(uid_tables_list) %>% distinct(uid, .keep_all = TRUE)
  if (nrow(comb) == 0L) return("")
  gene_tokens <- unlist(strsplit(comb$genes[nzchar(comb$genes)], ";", fixed = TRUE))
  if (length(gene_tokens) == 0L) return("")
  tb <- sort(table(gene_tokens), decreasing = TRUE)
  paste(sprintf("%s (%d)", names(tb), as.integer(tb)), collapse = "; ")
}

aggregate_ncbi_group <- function(acc, g_df, results_cache, failed_errors, sleep_sec = req_sleep) {
  fam <- g_df$family[g_df$status == "Accepted"][1]
  syn_q <- unique(g_df$query_name[g_df$status == "Synonym"])
  all_q <- unique(c(acc, syn_q))

  n_ok <- sum(all_q %in% names(results_cache))
  acc_ok <- acc %in% names(results_cache)
  complete_group <- (n_ok == length(all_q))

  # Foreign homonym guard on WCVP backup synonyms (R-03)
  foreign_hom_syns <- if ("has_foreign_wcvp_homonym" %in% names(g_df)) {
    unique(g_df$query_name[g_df$status == "Synonym" & coalesce(g_df$has_foreign_wcvp_homonym, FALSE)])
  } else {
    character(0)
  }

  rejected_foreign_syns <- character(0)
  for (hs in intersect(foreign_hom_syns, names(results_cache))) {
    r_hs <- results_cache[[hs]]
    if (isTRUE(r_hs$nuccore_total > 0L)) {
      sci_nms <- r_hs$tax_sci_names %||% character(0)
      if (length(sci_nms) == 0L || any(!(sci_nms %in% all_q))) {
        rejected_foreign_syns <- c(rejected_foreign_syns, hs)
        warning(sprintf(
          "Rejected foreign homonym synonym '%s' (n=%d, NCBI tax='%s') under %s",
          hs, r_hs$nuccore_total, paste(sci_nms, collapse = "; "), acc
        ))
      }
    }
  }

  homonym_syn_hit <- FALSE
  if ("is_homonym_query_name" %in% names(g_df)) {
    hom_syns <- setdiff(
      unique(g_df$query_name[g_df$status == "Synonym" & coalesce(g_df$is_homonym_query_name, FALSE)]),
      rejected_foreign_syns
    )
    for (hs in hom_syns) {
      if (hs %in% names(results_cache) && isTRUE(results_cache[[hs]]$nuccore_total > 0L)) {
        homonym_syn_hit <- TRUE
        warning("Homonym synonym '", hs, "' has >0 NCBI hits under ", acc)
      }
    }
  }

  if (!acc_ok) {
    return(data.frame(
      accepted_name = acc,
      family = fam,
      accepted_taxid = NA_character_,
      ncbi_status = if (n_ok == 0L) "failed" else "partial_or_failed",
      acc_total = NA_integer_, acc_rbcL = NA_integer_, acc_matK = NA_integer_,
      acc_ITS = NA_integer_, acc_psbA_trnH = NA_integer_, acc_trnL_F = NA_integer_, acc_plastome = NA_integer_,
      synonyms_with_counts = NA_character_,
      syn_only_total = NA_integer_, syn_only_rbcL = NA_integer_, syn_only_matK = NA_integer_,
      syn_only_ITS = NA_integer_, syn_only_psbA_trnH = NA_integer_, syn_only_trnL_F = NA_integer_, syn_only_plastome = NA_integer_,
      total_sequences = NA_integer_, total_rbcL = NA_integer_, total_matK = NA_integer_,
      total_ITS = NA_integer_, total_psbA_trnH = NA_integer_, total_trnL_F = NA_integer_, total_plastome = NA_integer_,
      ncbi_genes_detected = NA_character_,
      homonym_synonym_hit = homonym_syn_hit,
      stringsAsFactors = FALSE
    ))
  }

  acc_row <- results_cache[[acc]]
  syn_ok_names <- setdiff(intersect(syn_q, names(results_cache)), rejected_foreign_syns)
  syn_rows <- results_cache[syn_ok_names]

  syn_nz_labels <- vapply(syn_rows, function(r) {
    if (isTRUE(r$nuccore_total > 0L)) sprintf("%s (%d)", r$taxon_name, r$nuccore_total) else ""
  }, character(1))
  syn_nz_labels <- syn_nz_labels[nzchar(syn_nz_labels)]
  synonyms_with_counts <- paste(syn_nz_labels, collapse = "; ")

  compute_locus <- function(cnt_field, uid_field, trunc_field, locus_filter) {
    acc_cnt <- as.integer(acc_row[[cnt_field]])
    if (!complete_group) {
      return(list(acc = acc_cnt, syn_only = NA_integer_, total = NA_integer_, ok = FALSE))
    }

    syn_cnts <- vapply(syn_rows, function(r) as.integer(r[[cnt_field]]), integer(1))
    if (length(syn_rows) == 0L || all(syn_cnts == 0L)) {
      return(list(acc = acc_cnt, syn_only = 0L, total = acc_cnt, ok = TRUE))
    }

    any_trunc <- isTRUE(acc_row[[trunc_field]]) ||
      any(vapply(syn_rows, function(r) isTRUE(r[[trunc_field]]), logical(1)))

    if (!any_trunc) {
      all_ids <- unique(c(
        acc_row[[uid_field]],
        unlist(lapply(syn_rows, function(r) r[[uid_field]]), use.names = FALSE)
      ))
      tot_cnt <- length(all_ids)
      return(list(acc = acc_cnt, syn_only = max(0L, tot_cnt - acc_cnt), total = tot_cnt, ok = TRUE))
    }

    nz_names <- c(acc, names(syn_rows)[syn_cnts > 0L])
    comb_org <- paste0("(", paste0('"', nz_names, '"[Organism]', collapse = " OR "), ") AND Viridiplantae[Organism] NOT UNVERIFIED[Keyword] NOT UNVERIFIED[Title] NOT UNVERIFIED_CONTAM[Title]")
    comb_term <- if (is.null(locus_filter)) comb_org else paste0(comb_org, " AND ", locus_filter)
    res_comb <- tryCatch(nuccore_query(comb_term, retmax = 0L, sleep_sec = sleep_sec), error = function(e) e)
    if (inherits(res_comb, "error")) {
      warning("NCBI combined OR fallback failed for ", acc, ": ", res_comb$message)
      return(list(acc = acc_cnt, syn_only = NA_integer_, total = NA_integer_, ok = FALSE))
    }
    tot_cnt <- as.integer(res_comb$count)
    list(acc = acc_cnt, syn_only = max(0L, tot_cnt - acc_cnt), total = tot_cnt, ok = TRUE)
  }

  r_tot  <- compute_locus("nuccore_total", "total_uids",     "total_truncated",     LOCUS_FILTERS$total)
  r_rbcl <- compute_locus("rbcL",          "rbcL_uids",      "rbcL_truncated",      LOCUS_FILTERS$rbcL)
  r_matk <- compute_locus("matK",          "matK_uids",      "matK_truncated",      LOCUS_FILTERS$matK)
  r_its  <- compute_locus("ITS",           "ITS_uids",       "ITS_truncated",       LOCUS_FILTERS$ITS)
  r_psba <- compute_locus("psbA_trnH",     "psbA_trnH_uids", "psbA_trnH_truncated", LOCUS_FILTERS$psbA_trnH)
  r_trnl <- compute_locus("trnL_F",        "trnL_F_uids",    "trnL_F_truncated",    LOCUS_FILTERS$trnL_F)
  r_plas <- compute_locus("plastome",      "plastome_uids",  "plastome_truncated",  LOCUS_FILTERS$plastome)

  all_loci_ok <- complete_group && r_tot$ok && r_rbcl$ok && r_matk$ok && r_its$ok && r_psba$ok && r_trnl$ok && r_plas$ok
  genes_str <- summarize_genes_detected(c(list(acc_row$uid_table), lapply(syn_rows, `[[`, "uid_table")))

  data.frame(
    accepted_name = acc,
    family = fam,
    accepted_taxid = acc_row$taxid,
    ncbi_status = if (all_loci_ok) "ok" else "partial_or_failed",
    acc_total = r_tot$acc,
    acc_rbcL = r_rbcl$acc,
    acc_matK = r_matk$acc,
    acc_ITS = r_its$acc,
    acc_psbA_trnH = r_psba$acc,
    acc_trnL_F = r_trnl$acc,
    acc_plastome = r_plas$acc,
    synonyms_with_counts = synonyms_with_counts,
    syn_only_total = r_tot$syn_only,
    syn_only_rbcL = r_rbcl$syn_only,
    syn_only_matK = r_matk$syn_only,
    syn_only_ITS = r_its$syn_only,
    syn_only_psbA_trnH = r_psba$syn_only,
    syn_only_trnL_F = r_trnl$syn_only,
    syn_only_plastome = r_plas$syn_only,
    total_sequences = r_tot$total,
    total_rbcL = r_rbcl$total,
    total_matK = r_matk$total,
    total_ITS = r_its$total,
    total_psbA_trnH = r_psba$total,
    total_trnL_F = r_trnl$total,
    total_plastome = r_plas$total,
    ncbi_genes_detected = genes_str,
    homonym_synonym_hit = homonym_syn_hit,
    stringsAsFactors = FALSE
  )
}

run_ncbi_pipeline <- function(
    query_names_file = "data/cache/ph_query_names.rds",
    cache_path = cache_file,
    output_path = out_file,
    target_accepted = NULL,
    use_test_mode = test_mode,
    n_test = test_n,
    limit_minutes = max_minutes,
    checkpoint_every = save_every,
    sleep_sec = req_sleep
) {
  ph_query_names <- readRDS(query_names_file)
  if (!is.null(target_accepted)) {
    ph_query_names <- ph_query_names %>% filter(accepted_name %in% target_accepted)
  } else if (use_test_mode) {
    set.seed(42)
    acc_pool <- unique(ph_query_names$accepted_name)
    sample_acc <- sample(acc_pool, min(n_test, length(acc_pool)))
    ph_query_names <- ph_query_names %>% filter(accepted_name %in% sample_acc)
  }

  acc_groups <- unique(ph_query_names$accepted_name)
  group_map <- split(ph_query_names, ph_query_names$accepted_name)

  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)

  old_warn <- getOption("warn")
  options(warn = 1)
  on.exit(options(warn = old_warn), add = TRUE)

  results_cache <- if (file.exists(cache_path)) readRDS(cache_path) else list()
  failed_errors <- list()
  dirty <- 0L
  consec_failures <- 0L
  aborted_offline <- FALSE
  start_time <- Sys.time()
  hit_limit <- FALSE

  total_g <- length(acc_groups)
  for (g_idx in seq_along(acc_groups)) {
    acc <- acc_groups[g_idx]
    g_names <- unique(c(acc, group_map[[acc]]$query_name))
    pending_g <- setdiff(g_names, names(results_cache))
    if (length(pending_g) == 0L) next

    if (is.finite(limit_minutes) && as.numeric(difftime(Sys.time(), start_time, units = "mins")) >= limit_minutes) {
      message("Reached max_minutes (", limit_minutes, ") at group boundary; stopping batch cleanly.")
      hit_limit <- TRUE
      break
    }

    for (sp in pending_g) {
      if (sp %in% names(failed_errors)) next
      message(sprintf("[Group %d/%d] Querying NCBI: %s (accepted: %s)", g_idx, total_g, sp, acc))
      row <- tryCatch(get_ncbi_info(sp, sleep_sec = sleep_sec), error = function(e) e)
      if (!inherits(row, "error")) {
        results_cache[[sp]] <- row
        failed_errors[[sp]] <- NULL
        consec_failures <- 0L
        dirty <- dirty + 1L
        if (dirty >= checkpoint_every) {
          saveRDS(results_cache, cache_path)
          dirty <- 0L
        }
      } else {
        warning("NCBI Pass 1 failed for ", sp, ": ", row$message)
        failed_errors[[sp]] <- row$message
        consec_failures <- consec_failures + 1L
        if (consec_failures >= max_consec_failures) {
          warning(sprintf("Stopping NCBI batch early after %d consecutive failures (possible network outage).", consec_failures))
          aborted_offline <- TRUE
          hit_limit <- TRUE
          break
        }
      }
    }
    if (aborted_offline) break
  }
  if (dirty > 0L) {
    saveRDS(results_cache, cache_path)
    dirty <- 0L
  }

  if (!hit_limit && length(failed_errors) > 0L) {
    retry_names <- names(failed_errors)
    message(sprintf("=== NCBI Pass 2 retry (%d failed names) ===", length(retry_names)))
    Sys.sleep(3)
    for (sp in retry_names) {
      if (is.finite(limit_minutes) && as.numeric(difftime(Sys.time(), start_time, units = "mins")) >= limit_minutes) {
        message("Reached max_minutes (", limit_minutes, ") during Pass 2 retry; stopping cleanly.")
        break
      }
      message("Retrying NCBI: ", sp)
      row <- tryCatch(get_ncbi_info(sp, sleep_sec = sleep_sec), error = function(e) e)
      if (!inherits(row, "error")) {
        results_cache[[sp]] <- row
        failed_errors[[sp]] <- NULL
        dirty <- dirty + 1L
        if (dirty >= checkpoint_every) {
          saveRDS(results_cache, cache_path)
          dirty <- 0L
        }
      } else {
        warning("NCBI Pass 2 failed for ", sp, ": ", row$message)
        failed_errors[[sp]] <- row$message
      }
    }
    if (dirty > 0L) saveRDS(results_cache, cache_path)
  }

  queried_groups <- acc_groups[vapply(acc_groups, function(acc) {
    (acc %in% names(results_cache)) || (acc %in% names(failed_errors))
  }, logical(1))]

  summary_rows <- lapply(queried_groups, function(acc) {
    aggregate_ncbi_group(acc, group_map[[acc]], results_cache, failed_errors, sleep_sec = sleep_sec)
  })
  final_ncbi <- if (length(summary_rows) > 0L) {
    bind_rows(summary_rows) %>%
      arrange(desc(coalesce(total_sequences, -1L)), accepted_name)
  } else {
    data.frame(
      accepted_name = character(0), family = character(0), accepted_taxid = character(0),
      ncbi_status = character(0),
      acc_total = integer(0), acc_rbcL = integer(0), acc_matK = integer(0),
      acc_ITS = integer(0), acc_psbA_trnH = integer(0), acc_trnL_F = integer(0), acc_plastome = integer(0),
      synonyms_with_counts = character(0),
      syn_only_total = integer(0), syn_only_rbcL = integer(0), syn_only_matK = integer(0),
      syn_only_ITS = integer(0), syn_only_psbA_trnH = integer(0), syn_only_trnL_F = integer(0), syn_only_plastome = integer(0),
      total_sequences = integer(0), total_rbcL = integer(0), total_matK = integer(0),
      total_ITS = integer(0), total_psbA_trnH = integer(0), total_trnL_F = integer(0), total_plastome = integer(0),
      ncbi_genes_detected = character(0),
      homonym_synonym_hit = logical(0),
      stringsAsFactors = FALSE
    )
  }

  write.csv(final_ncbi, output_path, row.names = FALSE)
  message(sprintf(
    "Wrote %s (%d accepted species: %d ok, %d partial_or_failed, %d failed; %d cached names).",
    output_path, nrow(final_ncbi),
    sum(final_ncbi$ncbi_status == "ok", na.rm = TRUE),
    sum(final_ncbi$ncbi_status == "partial_or_failed", na.rm = TRUE),
    sum(final_ncbi$ncbi_status == "failed", na.rm = TRUE),
    length(results_cache)
  ))
  invisible(final_ncbi)
}

if (!exists("skip_main") || !isTRUE(skip_main)) {
  run_ncbi_pipeline()
}
