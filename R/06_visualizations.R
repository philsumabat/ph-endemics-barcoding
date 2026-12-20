# 06_visualizations.R
# Generate cohesive, minimalist 300-dpi PNG figures for the Philippine endemic
# vascular flora NCBI GenBank DNA barcoding audit.
#
# Fixed global semantic palette across all 4 figures:
#   - Deep slate-teal (#1F6E78): sequenced coverage / confirmed PH provenance / readiness benchmarks
#   - Soft teal (#70A8AE): confirmed PH locality without specimen voucher (Fig 1a tonal step)
#   - Muted terracotta (#C45B3B): threatened taxa (CR-VU) / priority unsequenced gaps / 0% blind spots
#   - Soft terracotta (#DF9F89): DENR DAO 2026-20 Other Threatened Species (OTS)
#   - Quiet neutrals (#222222 ink, #333D4B charcoal, #7A8694 slate, #B6C0CA light slate, #E5E7EB pale gray)

library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(patchwork)

dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

m <- read.csv("outputs/ph_endemics_master.csv", stringsAsFactors = FALSE)

m <- m %>%
  mutate(
    has_seq = coalesce(any_sequence, FALSE),
    has_ph_geo = coalesce(ncbi_has_ph_geo, FALSE),
    has_ph_vch = coalesce(ncbi_has_ph_vouchered, FALSE),
    is_iucn_t = coalesce(is_iucn_threatened, FALSE),
    is_dao_t = coalesce(is_dao_threatened, FALSE),
    is_cites = coalesce(is_cites_listed, FALSE),
    is_priority = coalesce(is_threatened, FALSE) | is_cites
  )

# Locked semantic palette (2 accents + quiet neutrals)
COL_INK      <- "#222222"
COL_CHARCOAL <- "#333D4B"
COL_SLATE_DK <- "#546A7B"
COL_SLATE    <- "#7A8694"
COL_SLATE_LT <- "#B6C0CA"
COL_PALE     <- "#DCE1E6"
COL_LIGHT    <- "#E5E7EB"
COL_TEAL     <- "#1F6E78"
COL_TEAL_LT  <- "#70A8AE"
COL_TERRA    <- "#C45B3B"
COL_TERRA_LT <- "#DF9F89"

theme_min <- function(base_size = 8.2, base_family = "sans") {
  theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      text = element_text(color = COL_INK),
      plot.title = element_text(size = rel(1.02), face = "bold", color = COL_INK,
                                hjust = 0, margin = margin(b = 2)),
      plot.subtitle = element_text(size = rel(0.86), color = "#525C68",
                                   hjust = 0, margin = margin(b = 5)),
      plot.title.position = "plot",
      axis.title = element_text(size = rel(0.92), color = "#374151"),
      axis.text = element_text(size = rel(0.88), color = COL_INK),
      axis.line = element_line(color = "#9AA5B1", linewidth = 0.35),
      axis.ticks = element_line(color = "#9AA5B1", linewidth = 0.3),
      axis.ticks.length = unit(2, "pt"),
      panel.grid = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.title = element_text(size = rel(0.86), face = "bold", color = COL_INK),
      legend.text = element_text(size = rel(0.84), color = "#374151"),
      strip.background = element_blank(),
      strip.text = element_text(size = rel(0.88), face = "bold", color = "#374151", hjust = 0),
      plot.margin = margin(5, 8, 5, 5)
    )
}

save_png <- function(plot_obj, stem, width_mm, height_mm) {
  ggsave(
    sprintf("outputs/figures/%s.png", stem), plot_obj,
    width = width_mm, height = height_mm, units = "mm",
    dpi = 300, device = ragg::agg_png, bg = "white"
  )
}

# ==============================================================================
# FIGURE 1: GenBank Source Provenance (a) + Marker Coverage & Readiness (b)
# ==============================================================================
prov_order <- c(
  "No locality metadata",
  "Non-PH locality only",
  "PH locality (no voucher)",
  "PH locality + voucher"
)

prov_labels <- c(
  "No locality metadata"     = "No locality\nmetadata",
  "Non-PH locality only"     = "Non-PH\nlocality",
  "PH locality (no voucher)" = "PH locality\n(no voucher)",
  "PH locality + voucher"    = "PH locality\n+ voucher"
)

n_seq_sp <- sum(m$has_seq)
sp_unit_lbl <- sprintf("Sequenced species (n = %s)", format(n_seq_sp, big.mark = ",", trim = TRUE))

prov_df <- m %>%
  filter(has_seq) %>%
  count(ncbi_prov_class) %>%
  transmute(
    tier = ncbi_prov_class,
    unit = sp_unit_lbl,
    n = n,
    pct = 100 * n / sum(n),
    lbl = sprintf("%.1f%% (%s)", pct, format(n, big.mark = ",", trim = TRUE))
  )

acc_prov_df <- m %>%
  filter(has_seq) %>%
  summarise(
    `PH locality + voucher` = sum(coalesce(ncbi_n_ph_vouchered, 0L)),
    `PH locality (no voucher)` = sum(pmax(0L, coalesce(ncbi_n_ph_geo, 0L) - coalesce(ncbi_n_ph_vouchered, 0L))),
    `Non-PH locality only` = sum(coalesce(ncbi_n_non_ph_geo, 0L)),
    `No locality metadata` = sum(pmax(0L, coalesce(ncbi_n_uids_checked, 0L) - coalesce(ncbi_n_with_geo, 0L)))
  ) %>%
  pivot_longer(everything(), names_to = "tier", values_to = "n")

n_acc_tot <- sum(acc_prov_df$n)
acc_unit_lbl <- sprintf("Species-matched accessions (n = %s)", format(n_acc_tot, big.mark = ",", trim = TRUE))
acc_prov_df <- acc_prov_df %>%
  transmute(
    tier = tier,
    unit = acc_unit_lbl,
    n = n,
    pct = 100 * n / sum(n),
    lbl = sprintf("%.1f%% (%s)", pct, format(n, big.mark = ",", trim = TRUE))
  )

prov_both <- bind_rows(prov_df, acc_prov_df) %>%
  mutate(
    tier = factor(tier, levels = prov_order),
    unit = factor(unit, levels = c(acc_unit_lbl, sp_unit_lbl))
  )

p1a <- ggplot(prov_both, aes(x = pct, y = tier, fill = unit)) +
  geom_col(position = position_dodge(width = 0.68), width = 0.60, color = NA) +
  geom_text(
    aes(label = lbl),
    position = position_dodge(width = 0.68),
    hjust = -0.10, size = 2.25, color = COL_INK
  ) +
  geom_hline(yintercept = 2.5, linetype = "dotted", color = "#CBD5E1", linewidth = 0.4) +
  scale_y_discrete(labels = prov_labels) +
  scale_fill_manual(
    values = setNames(c(COL_TEAL, COL_SLATE_LT), c(sp_unit_lbl, acc_unit_lbl)),
    breaks = c(sp_unit_lbl, acc_unit_lbl),
    name = NULL
  ) +
  scale_x_continuous(breaks = seq(0, 60, 20), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 74), clip = "off") +
  labs(
    title = "GenBank geographic & voucher provenance",
    subtitle = "Share of sequenced species vs. individual accessions",
    x = "Share of sequenced total (%)", y = NULL
  ) +
  theme_min() +
  theme(
    panel.grid.major.x = element_line(color = "#F1F3F5", linewidth = 0.3),
    axis.text.y = element_text(size = 7.6, lineheight = 0.92),
    legend.position = "bottom",
    legend.key.size = unit(6.5, "pt"),
    legend.text = element_text(size = 6.8),
    legend.margin = margin(t = 1, b = 0),
    plot.margin = margin(5, 30, 5, 5)
  ) +
  guides(fill = guide_legend(nrow = 2))

has_rbcl <- coalesce(m$total_rbcL, 0L) > 0L
has_matk <- coalesce(m$total_matK, 0L) > 0L
has_its  <- coalesce(m$total_ITS, 0L) > 0L
has_psba <- coalesce(m$total_psbA_trnH, 0L) > 0L
has_trnl <- coalesce(m$total_trnL_F, 0L) > 0L

loci_df <- tibble(
  key = c("its", "trnl", "matk", "rbcl", "psba"),
  marker_class = factor(
    c("Nuclear ribosomal", "Supplementary plastid", "CBOL core plastid", "CBOL core plastid", "Supplementary plastid"),
    levels = c("CBOL core plastid", "Supplementary plastid", "Nuclear ribosomal")
  ),
  count = c(sum(has_its), sum(has_trnl), sum(has_matk), sum(has_rbcl), sum(has_psba))
) %>%
  mutate(
    pct = 100 * count / nrow(m),
    label = sprintf("%d (%.1f%%)", count, pct),
    key = factor(key, levels = rev(key))
  )

bench_df <- tibble(
  key = c("depth3", "core2", "core3", "plastome"),
  count = c(
    sum(coalesce(m$total_sequences, 0L) >= 3L),
    sum(has_rbcl & has_matk),
    sum(has_rbcl & has_matk & has_its),
    sum(coalesce(m$total_plastome, 0L) > 0L)
  )
) %>%
  mutate(
    pct = 100 * count / nrow(m),
    label = sprintf("%d (%.1f%%)", count, pct),
    key = factor(key, levels = rev(key))
  )

y_expr_loci <- c(
  its  = expression(italic("ITS")),
  trnl = expression(italic("trnL-F")),
  matk = expression(italic("matK")),
  rbcl = expression(italic("rbcL")),
  psba = expression(italic("psbA-trnH"))
)

y_expr_bench <- c(
  depth3   = expression("" >= 3 * " NCBI sequences"),
  core2    = expression(italic("rbcL") * " + " * italic("matK")),
  core3    = expression(italic("rbcL") * " + " * italic("matK") * " + " * italic("ITS")),
  plastome = expression("Complete plastome")
)

p1b_1 <- ggplot(loci_df, aes(x = pct, y = key, fill = marker_class)) +
  geom_col(width = 0.56, color = NA) +
  geom_text(aes(label = label), hjust = -0.14, size = 2.45, color = COL_INK) +
  scale_y_discrete(labels = y_expr_loci) +
  scale_fill_manual(
    values = c(
      "CBOL core plastid"     = "#2B5B84",
      "Supplementary plastid" = "#9AA5B1",
      "Nuclear ribosomal"     = "#C27D38"
    ),
    name = NULL
  ) +
  scale_x_continuous(breaks = seq(0, 15, 5), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 15), clip = "off") +
  labs(
    title = "Marker coverage & readiness drop-off",
    subtitle = "Individual barcode loci (GenBank)",
    x = NULL, y = NULL
  ) +
  theme_min() +
  theme(
    plot.title.position = "plot",
    plot.subtitle = element_text(size = 7.7, face = "bold", color = "#4B5563", margin = margin(b = 3)),
    panel.grid.major.x = element_line(color = "#F1F3F5", linewidth = 0.3),
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.x = element_blank(),
    legend.position = "bottom",
    legend.key.size = unit(6.5, "pt"),
    legend.text = element_text(size = 6.7),
    legend.margin = margin(t = 1, b = 1),
    plot.margin = margin(5, 34, 0, 5)
  ) +
  guides(fill = guide_legend(nrow = 1))

p1b_2 <- ggplot(bench_df, aes(x = pct, y = key)) +
  geom_col(width = 0.56, fill = COL_TEAL, color = NA) +
  geom_text(aes(label = label), hjust = -0.14, size = 2.45, color = COL_INK) +
  scale_y_discrete(labels = y_expr_bench) +
  scale_x_continuous(breaks = seq(0, 15, 5), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 15), clip = "off") +
  labs(
    title = NULL,
    subtitle = "Multi-locus, depth & genomic benchmarks",
    x = sprintf("Share of all %s endemic species (%%)", comma(nrow(m))), y = NULL
  ) +
  theme_min() +
  theme(
    plot.title.position = "plot",
    plot.subtitle = element_text(size = 7.7, face = "bold", color = "#4B5563", margin = margin(b = 3)),
    panel.grid.major.x = element_line(color = "#F1F3F5", linewidth = 0.3),
    axis.text.x = element_text(color = COL_INK, size = 7.6),
    plot.margin = margin(4, 34, 5, 5)
  )

p1b_stack <- (p1b_1 / p1b_2) + plot_layout(heights = c(5.3, 4.1))

fig1 <- (free(p1a) | p1b_stack) + plot_layout(widths = c(1.06, 1.12)) +
  plot_annotation(tag_levels = list(c("a", "b", ""))) &
  theme(plot.tag = element_text(face = "bold", size = 10, color = COL_INK))

save_png(fig1, "fig1_coverage_loci_provenance", 183, 106)

# ==============================================================================
# FIGURE 2: Conservation Risk, DENR DAO 2026-20, & All 7 CITES Families
# ==============================================================================
flora_baseline <- 100 * mean(m$has_seq)

iucn_order <- c("CR", "EN", "VU", "NT", "LC", "DD", "Unassessed")
iucn_df <- m %>%
  mutate(iucn_cat = if_else(is.na(iucn_status) | !nzchar(iucn_status), "Unassessed", iucn_status)) %>%
  group_by(iucn_cat) %>%
  summarise(n = n(), n_seq = sum(has_seq), pct_seq = 100 * mean(has_seq), .groups = "drop") %>%
  mutate(
    iucn_cat = factor(iucn_cat, levels = iucn_order,
                      labels = c("CR", "EN", "VU", "NT", "LC", "DD", "Not\nassessed")),
    cat_grp = factor(case_when(
      iucn_cat %in% c("CR", "EN", "VU") ~ "CR-VU (IUCN & DAO)",
      iucn_cat %in% c("NT", "LC") ~ "NT-LC (IUCN)",
      TRUE ~ "DD / Not assessed (IUCN)"
    ), levels = c("CR-VU (IUCN & DAO)", "OTS (DAO only)", "NT-LC (IUCN)", "DD / Not assessed (IUCN)")),
    lbl = sprintf("%.1f%%\n(%s/%s)", pct_seq, comma(n_seq), comma(n)),
    inside_bar = pct_seq >= 11.5 & pct_seq < 15.0,
    y_lbl = if_else(inside_bar, pct_seq - 1.1, pct_seq + 1.1),
    vjust_lbl = if_else(inside_bar, 1, 0),
    col_lbl = if_else(inside_bar & cat_grp == "CR-VU (IUCN & DAO)", "white", COL_INK)
  )

dao_order <- c("CR", "EN", "VU", "OTS")
dao_df <- m %>%
  filter(!is.na(dao_2026_20_status) & nzchar(dao_2026_20_status)) %>%
  group_by(dao_cat = dao_2026_20_status) %>%
  summarise(n = n(), n_seq = sum(has_seq), pct_seq = 100 * mean(has_seq), .groups = "drop") %>%
  mutate(
    dao_cat = factor(dao_cat, levels = dao_order),
    cat_grp = factor(if_else(dao_cat == "OTS", "OTS (DAO only)", "CR-VU (IUCN & DAO)"),
                     levels = c("CR-VU (IUCN & DAO)", "OTS (DAO only)", "NT-LC (IUCN)", "DD / Not assessed (IUCN)")),
    lbl = sprintf("%.1f%%\n(%d/%d)", pct_seq, n_seq, n),
    inside_bar = pct_seq >= 11.5 & pct_seq < 15.0,
    y_lbl = if_else(inside_bar, pct_seq - 1.2, pct_seq + 1.1),
    vjust_lbl = if_else(inside_bar, 1, 0),
    col_lbl = if_else(inside_bar & cat_grp == "CR-VU (IUCN & DAO)", "white", COL_INK)
  )

pal_cons <- c(
  "CR-VU (IUCN & DAO)" = COL_TERRA,
  "OTS (DAO only)" = COL_TERRA_LT,
  "NT-LC (IUCN)" = COL_SLATE,
  "DD / Not assessed (IUCN)" = COL_LIGHT
)

p2a <- ggplot(iucn_df, aes(x = iucn_cat, y = pct_seq, fill = cat_grp)) +
  geom_hline(yintercept = flora_baseline, linetype = "dashed", color = "#6B7280", linewidth = 0.35) +
  geom_col(width = 0.60, color = NA, show.legend = TRUE) +
  geom_text(aes(y = y_lbl, label = lbl, vjust = vjust_lbl, color = col_lbl),
            size = 2.05, lineheight = 0.88, show.legend = FALSE) +
  annotate("text", x = 6.45, y = 34.5,
           label = sprintf("Dashed line:\nflora mean (%.1f%%)", flora_baseline),
           hjust = 0.5, size = 2.25, color = "#525C68", lineheight = 0.92) +
  scale_fill_manual(values = pal_cons, drop = FALSE, name = NULL) +
  scale_color_identity() +
  scale_y_continuous(limits = c(0, 44), breaks = seq(0, 40, 10), expand = c(0, 0)) +
  scale_x_discrete(expand = expansion(add = 0.65)) +
  labs(title = "IUCN Red List Global", subtitle = sprintf("All %s endemic species", comma(nrow(m))),
       x = NULL, y = "Sequenced species (%)") +
  theme_min() +
  theme(
    axis.text.x = element_text(size = 7.4, lineheight = 0.92),
    panel.grid.major.y = element_line(color = "#F1F3F5", linewidth = 0.3)
  )

p2b <- ggplot(dao_df, aes(x = dao_cat, y = pct_seq, fill = cat_grp)) +
  geom_hline(yintercept = flora_baseline, linetype = "dashed", color = "#6B7280", linewidth = 0.35) +
  geom_col(width = 0.66, color = NA, show.legend = FALSE) +
  geom_text(aes(y = y_lbl, label = lbl, vjust = vjust_lbl, color = col_lbl),
            size = 2.0, lineheight = 0.88, show.legend = FALSE) +
  scale_fill_manual(values = pal_cons, drop = FALSE, name = NULL) +
  scale_color_identity() +
  scale_y_continuous(limits = c(0, 44), breaks = seq(0, 40, 10), expand = c(0, 0)) +
  scale_x_discrete(expand = expansion(add = 0.60)) +
  labs(title = "DENR DAO 2026-20", subtitle = sprintf("Matched endemics (n = %s)", comma(sum(dao_df$n))),
       x = NULL, y = NULL) +
  theme_min() +
  theme(
    axis.text.x = element_text(size = 7.4),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    panel.grid.major.y = element_line(color = "#F1F3F5", linewidth = 0.3)
  )

top_fig2 <- ((p2a | p2b) + plot_layout(widths = c(1.52, 1.08), guides = "collect")) &
  theme(
    legend.position = "bottom",
    legend.key.size = unit(7.5, "pt"),
    legend.text = element_text(size = 7.0)
  )

cites_df <- m %>%
  filter(is_cites) %>%
  mutate(grp_key = paste0(family, "_", cites_appendix)) %>%
  group_by(grp_key, family, cites_appendix) %>%
  summarise(
    n = n(),
    n_seq = sum(has_seq),
    n_ph = sum(has_ph_geo),
    pct_seq = 100 * mean(has_seq),
    pct_ph = 100 * mean(has_ph_geo),
    pct_non_ph = pct_seq - pct_ph,
    .groups = "drop"
  ) %>%
  arrange(desc(n), desc(pct_seq)) %>%
  mutate(
    grp_key = factor(grp_key, levels = rev(grp_key)),
    lbl = case_when(
      n_seq == 0L ~ sprintf("0/%d (0.0%%)", n),
      TRUE ~ sprintf("%d/%d (%.1f%%; %d PH)", n_seq, n, pct_seq, n_ph)
    )
  )

cites_y_expr <- c(
  "Orchidaceae_Appendix II"   = expression("Orchidaceae (App. II)"),
  "Nepenthaceae_Appendix II"  = expression("Nepenthaceae: " * italic("Nepenthes") * " (App. II)"),
  "Cyatheaceae_Appendix II"   = expression("Cyatheaceae: " * italic("Alsophila, Sphaeropteris") * " (App. II)"),
  "Cycadaceae_Appendix II"    = expression("Cycadaceae: " * italic("Cycas") * " (App. II)"),
  "Orchidaceae_Appendix I"    = expression("Orchidaceae: " * italic("Paphiopedilum") * " (App. I)"),
  "Thymelaeaceae_Appendix II" = expression("Thymelaeaceae: " * italic("Aquilaria, Gonystylus") * " (App. II)"),
  "Fabaceae_Appendix II"      = expression("Fabaceae: " * italic("Dalbergia") * " (App. II)"),
  "Zingiberaceae_Appendix II" = expression("Zingiberaceae: " * italic("H. philippinense") * " (App. II)")
)

cites_stack <- cites_df %>%
  select(grp_key, pct_ph, pct_non_ph) %>%
  pivot_longer(cols = c(pct_ph, pct_non_ph), names_to = "prov", values_to = "pct") %>%
  mutate(
    prov = factor(
      prov,
      levels = c("pct_non_ph", "pct_ph"),
      labels = c("Non-PH / unlocalized sequence (GenBank)", "Confirmed Philippine locality (GenBank)")
    )
  )

p2c <- ggplot(cites_stack, aes(x = pct, y = grp_key, fill = prov)) +
  geom_col(width = 0.56, color = NA) +
  geom_text(
    data = cites_df,
    aes(x = -4.5, y = grp_key, label = comma(n)),
    inherit.aes = FALSE, hjust = 1, size = 2.4, color = "#525C68"
  ) +
  annotate("text", x = -4.5, y = 8.68, label = "CITES n", hjust = 1, size = 2.35,
           fontface = "italic", color = "#525C68") +
  annotate("segment", x = 0, xend = 100, y = 0.35, yend = 0.35, color = "#9AA5B1", linewidth = 0.35) +
  annotate("segment", x = 0, xend = 0, y = 0.35, yend = 8.45, color = "#9AA5B1", linewidth = 0.35) +
  geom_text(
    data = cites_df,
    aes(x = pct_seq, y = grp_key, label = lbl),
    inherit.aes = FALSE, hjust = -0.10, size = 2.35, color = COL_INK
  ) +
  scale_y_discrete(labels = cites_y_expr, expand = expansion(add = c(0.65, 0.95))) +
  scale_fill_manual(
    values = c(
      "Non-PH / unlocalized sequence (GenBank)" = COL_SLATE_LT,
      "Confirmed Philippine locality (GenBank)" = COL_TEAL
    ),
    name = NULL
  ) +
  scale_x_continuous(breaks = seq(0, 100, 25), expand = c(0, 0)) +
  coord_cartesian(xlim = c(-14, 100), clip = "off") +
  labs(
    title = sprintf("All %d families with CITES-listed Philippine endemics", length(unique(cites_df$family))),
    subtitle = sprintf("Ordered by CITES-listed species count (n = %s total); nested GenBank Philippine-locality coverage", comma(sum(cites_df$n))),
    x = "CITES-listed endemics sequenced (%)", y = NULL
  ) +
  theme_min() +
  theme(
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = 7.4),
    panel.grid.major.x = element_line(color = "#F1F3F5", linewidth = 0.3),
    legend.position = "bottom",
    legend.key.size = unit(7.5, "pt"),
    legend.text = element_text(size = 7.0),
    legend.margin = margin(t = 0),
    plot.margin = margin(6, 78, 5, 5)
  ) +
  guides(fill = guide_legend(reverse = TRUE))

fig2 <- top_fig2 / free(p2c) +
  plot_layout(heights = c(1.02, 1.18)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 10, color = COL_INK))

save_png(fig2, "fig2_conservation_and_cites_gaps", 183, 154)

# ==============================================================================
# FIGURE 3: Top 25 Richness + % Sequenced Column, & Large-Family Blind Spots
# ==============================================================================
fam_calc <- m %>%
  group_by(family) %>%
  summarise(
    n_total = n(),
    seq_any = sum(has_seq),
    unseq_priority = sum(!has_seq & is_priority),
    unseq_other = sum(!has_seq & !is_priority),
    pct_seq = 100 * mean(has_seq),
    .groups = "drop"
  )

top25_rich <- fam_calc %>%
  arrange(desc(n_total), family) %>%
  slice_head(n = 25)

top25_levels <- rev(top25_rich$family)
CAP_X <- 300

top25_plot <- top25_rich %>%
  mutate(
    plot_seq = pmin(seq_any, CAP_X),
    plot_prio = pmin(unseq_priority, pmax(0, CAP_X - plot_seq)),
    plot_other = pmin(unseq_other, pmax(0, CAP_X - plot_seq - plot_prio)),
    family_f = factor(family, levels = top25_levels)
  )

top25_long <- top25_plot %>%
  pivot_longer(cols = c(plot_seq, plot_prio, plot_other), names_to = "status", values_to = "count") %>%
  mutate(
    status = factor(status,
      levels = c("plot_other", "plot_prio", "plot_seq"),
      labels = c("Unsequenced (other)", "Unsequenced priority", "Sequenced")
    )
  )

top_fam1 <- top25_rich$family[1]
top_fam1_n <- top25_rich$n_total[1]
top_fam2 <- top25_rich$family[2]
top_fam2_n <- top25_rich$n_total[2]

p3a_bars <- ggplot(top25_long, aes(x = count, y = family_f, fill = status)) +
  geom_col(width = 0.64, color = NA) +
  annotate("segment", x = 272, xend = 280, y = 24.62, yend = 25.38, color = "white", linewidth = 1.6) +
  annotate("segment", x = 279, xend = 287, y = 24.62, yend = 25.38, color = "white", linewidth = 1.6) +
  annotate("segment", x = 272, xend = 280, y = 24.62, yend = 25.38, color = "#525C68", linewidth = 0.35) +
  annotate("segment", x = 279, xend = 287, y = 24.62, yend = 25.38, color = "#525C68", linewidth = 0.35) +
  annotate("text", x = 304, y = 25, label = comma(top_fam1_n), hjust = 0, size = 2.35, color = COL_TERRA, fontface = "bold") +
  annotate("segment", x = 272, xend = 280, y = 23.62, yend = 24.38, color = "white", linewidth = 1.6) +
  annotate("segment", x = 279, xend = 287, y = 23.62, yend = 24.38, color = "white", linewidth = 1.6) +
  annotate("segment", x = 272, xend = 280, y = 23.62, yend = 24.38, color = "#525C68", linewidth = 0.35) +
  annotate("segment", x = 279, xend = 287, y = 23.62, yend = 24.38, color = "#525C68", linewidth = 0.35) +
  annotate("text", x = 304, y = 24, label = comma(top_fam2_n), hjust = 0, size = 2.35, color = "#525C68", fontface = "bold") +
  scale_fill_manual(values = c(
    "Unsequenced (other)" = COL_LIGHT,
    "Unsequenced priority" = COL_TERRA,
    "Sequenced" = COL_TEAL
  ), name = NULL) +
  scale_x_continuous(breaks = seq(0, 300, 100), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 300), clip = "off") +
  labs(title = "Top 25 most speciose families",
       subtitle = sprintf("%s (%s) & %s (%s) broken at 300", top_fam1, comma(top_fam1_n), top_fam2, comma(top_fam2_n)),
       x = "Endemic species", y = NULL) +
  theme_min() +
  theme(
    panel.grid.major.x = element_line(color = "#F1F3F5", linewidth = 0.3),
    legend.position = "bottom",
    legend.key.size = unit(7.5, "pt"),
    legend.text = element_text(size = 6.9),
    plot.margin = margin(5, 22, 5, 5)
  ) +
  guides(fill = guide_legend(nrow = 1, reverse = TRUE))

p3a_pct <- ggplot(top25_plot, aes(x = pct_seq, y = family_f)) +
  geom_hline(yintercept = seq_len(nrow(top25_plot)), color = "#F4F6F8", linewidth = 0.25) +
  geom_point(color = COL_TEAL, shape = 16, size = 1.95) +
  geom_text(aes(label = sprintf("%.1f%%", pct_seq)), hjust = -0.20, size = 2.25, color = "#374151") +
  scale_x_continuous(breaks = c(0, 20, 40), expand = expansion(mult = c(0.06, 0.02))) +
  coord_cartesian(xlim = c(0, 56), clip = "off") +
  labs(title = "", subtitle = "% Sequenced", x = "%", y = NULL) +
  theme_min() +
  theme(
    plot.title.position = "panel",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    panel.grid.major.x = element_line(color = "#F1F3F5", linewidth = 0.3),
    plot.margin = margin(5, 14, 5, 2)
  )

worst_large <- fam_calc %>%
  filter(n_total >= 20) %>%
  arrange(pct_seq, desc(n_total)) %>%
  slice_head(n = 15) %>%
  mutate(
    lbl = sprintf("%d/%d (%d)", seq_any, n_total, unseq_priority),
    cov_grp = factor(if_else(seq_any == 0L, "0% blind spot", ">0% sequenced"),
                     levels = c("0% blind spot", ">0% sequenced")),
    family_f = factor(family, levels = rev(family))
  )

p3b <- ggplot(worst_large, aes(x = pct_seq, y = family_f)) +
  geom_hline(yintercept = seq_len(nrow(worst_large)), color = "#F1F3F5", linewidth = 0.35) +
  geom_point(aes(size = unseq_priority, color = cov_grp), shape = 16, alpha = 0.90) +
  geom_text(aes(label = lbl), hjust = -0.28, size = 2.4, color = COL_INK) +
  scale_size_area(max_size = 6.2, breaks = c(25, 75, 150), name = "Priority unseq.") +
  scale_color_manual(values = c("0% blind spot" = COL_TERRA, ">0% sequenced" = COL_SLATE), name = NULL) +
  scale_x_continuous(breaks = seq(0, 8, 2), expand = expansion(mult = c(0.08, 0.04))) +
  coord_cartesian(xlim = c(0, 9.6), clip = "off") +
  labs(
    title = "Lowest-coverage large families",
    subtitle = expression("Families " >= "20 spp.; label: seq/total (priority)"),
    x = "Sequenced coverage (%)", y = NULL
  ) +
  theme_min() +
  theme(
    panel.grid.major.x = element_line(color = "#F1F3F5", linewidth = 0.3),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(1, "pt"),
    legend.margin = margin(t = 2),
    plot.margin = margin(5, 34, 5, 6)
  ) +
  guides(
    color = guide_legend(nrow = 1, order = 1, override.aes = list(size = 2.8)),
    size = guide_legend(
      nrow = 1, order = 2,
      override.aes = list(shape = 21, fill = NA, color = "#374151", stroke = 0.65)
    )
  )

fig3 <- (p3a_bars | p3a_pct | free(p3b)) + plot_layout(widths = c(0.84, 0.50, 0.98)) +
  plot_annotation(tag_levels = list(c("a", "", "b"))) &
  theme(plot.tag = element_text(face = "bold", size = 10, color = COL_INK))

save_png(fig3, "fig3_family_barcoding_gaps", 183, 146)

# ==============================================================================
# FIGURE 4: Binned NCBI Depth Skew & Pixel-Aligned UpSet Priority Plot
# ==============================================================================
depth_df <- m %>%
  filter(coalesce(total_sequences, 0L) > 0L) %>%
  mutate(
    bin = cut(total_sequences, breaks = c(0, 1, 2, 5, 10, 50, 10000),
              labels = c("1", "2", "3-5", "6-10", "11-50", ">50")),
    meets_tier = total_sequences >= 3L
  ) %>%
  count(bin, meets_tier) %>%
  mutate(
    pct = 100 * n / sum(n),
    lbl = sprintf("%d\n(%.1f%%)", n, pct)
  )

seq_m <- m %>% filter(coalesce(total_sequences, 0L) > 0L)
pct_lt3 <- 100 * mean(seq_m$total_sequences < 3L)
pct_ge3 <- 100 * mean(seq_m$total_sequences >= 3L)
tot_seqs <- sum(seq_m$total_sequences)
top10_seqs <- sum(head(sort(seq_m$total_sequences, decreasing = TRUE), 10))
top10_pct <- 100 * top10_seqs / tot_seqs
max_seq_row <- seq_m %>% arrange(desc(total_sequences)) %>% slice(1)
max_sp_short <- sub("^([A-Z])[a-z-]+\\s+", "\\1. ", max_seq_row$accepted_name[1])

p4a <- ggplot(depth_df, aes(x = bin, y = n, fill = meets_tier)) +
  geom_col(width = 0.62, color = NA, show.legend = FALSE) +
  geom_vline(xintercept = 2.5, linetype = "dashed", color = "#6B7280", linewidth = 0.35) +
  geom_text(aes(label = lbl), vjust = -0.20, size = 2.35, color = COL_INK, lineheight = 0.88) +
  annotate("text", x = 1.50, y = 296, label = sprintf("<3 seqs (%.1f%%)", pct_lt3),
           hjust = 0.5, vjust = 1, size = 2.2, color = "#525C68") +
  annotate("text", x = 2.65, y = 296, label = sprintf("\u22653 seqs (%.1f%%)", pct_ge3),
           hjust = 0, vjust = 1, size = 2.2, color = COL_TEAL) +
  annotate("text", x = 6.45, y = 242, label = sprintf("Top 10 spp. hold %.1f%%\nof %s NCBI seqs", top10_pct, comma(tot_seqs)),
           hjust = 1, vjust = 1, size = 2.25, color = "#525C68", lineheight = 0.95) +
  annotate("text", x = 6.45, y = 211, label = sprintf("(max %d, %s)", max_seq_row$total_sequences[1], max_sp_short),
           hjust = 1, vjust = 1, size = 2.25, color = "#525C68", fontface = "italic") +
  scale_fill_manual(values = c("FALSE" = COL_SLATE_LT, "TRUE" = COL_TEAL)) +
  scale_y_continuous(limits = c(0, 310), breaks = seq(0, 250, 50), expand = c(0, 0)) +
  labs(
    title = "NCBI sequence depth per species",
    subtitle = sprintf("%s sequenced endemics (%s unsequenced)", comma(nrow(seq_m)), comma(nrow(m) - nrow(seq_m))),
    x = "Verified NCBI sequences per species", y = "Sequenced species (count)"
  ) +
  theme_min() +
  theme(panel.grid.major.y = element_line(color = "#F1F3F5", linewidth = 0.3))

prio_raw <- m %>%
  filter(!has_seq, is_priority) %>%
  mutate(
    iucn = is_iucn_t,
    dao = is_dao_t,
    cites = is_cites
  )

combos <- prio_raw %>%
  count(iucn, dao, cites) %>%
  arrange(desc(n)) %>%
  mutate(
    combo_id = row_number(),
    pct = 100 * n / sum(n),
    is_triple = iucn & dao & cites
  )

set_levels <- c("CITES", "IUCN Red List", "DENR DAO 2026-20")
set_totals <- tibble(
  set = factor(c("DENR DAO 2026-20", "IUCN Red List", "CITES"), levels = set_levels),
  total = c(sum(prio_raw$dao), sum(prio_raw$iucn), sum(prio_raw$cites))
)

# Exact shared discrete x-scale expansion guarantees pixel-locked column alignment
x_upset <- scale_x_discrete(expand = expansion(add = 0.55))

triple_row <- combos %>% filter(is_triple)
triple_x <- if (nrow(triple_row) > 0L) triple_row$combo_id[1] else 6
triple_n <- if (nrow(triple_row) > 0L) triple_row$n[1] else 0L
triple_pct <- if (nrow(triple_row) > 0L) triple_row$pct[1] else 0

# Place y-axis on the right of p4b_top so set labels sit directly adjacent to the dot matrix
p4b_top <- ggplot(combos, aes(x = factor(combo_id), y = n, fill = is_triple)) +
  geom_col(width = 0.58, color = NA, show.legend = FALSE) +
  geom_text(aes(label = comma(n)), vjust = -0.35, size = 2.4, color = COL_INK) +
  annotate("segment", x = triple_x - 0.6, xend = triple_x, y = 285, yend = max(triple_n + 65, 85), color = COL_TERRA, linewidth = 0.4,
           arrow = arrow(length = unit(3, "pt"), type = "closed")) +
  annotate("text", x = triple_x - 0.7, y = 300, label = sprintf("All 3 frameworks\n(%d spp., %.1f%%)", triple_n, triple_pct),
           hjust = 0.5, vjust = 0, size = 2.35, color = COL_TERRA, fontface = "bold", lineheight = 0.92) +
  scale_fill_manual(values = c("FALSE" = COL_CHARCOAL, "TRUE" = COL_TERRA)) +
  x_upset +
  scale_y_continuous(limits = c(0, 920), breaks = seq(0, 800, 200), expand = c(0, 0), position = "right") +
  labs(
    title = "Priority gap intersections",
    subtitle = sprintf("%s unsequenced threatened or CITES species", comma(nrow(prio_raw))),
    x = NULL, y = "Intersection size"
  ) +
  theme_min() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    panel.grid.major.y = element_line(color = "#F1F3F5", linewidth = 0.3),
    plot.margin = margin(5, 6, 0, 2)
  )

mat_df <- combos %>%
  select(combo_id, is_triple, `IUCN Red List` = iucn, `DENR DAO 2026-20` = dao, CITES = cites) %>%
  pivot_longer(cols = c(`IUCN Red List`, `DENR DAO 2026-20`, CITES), names_to = "set", values_to = "active") %>%
  mutate(set = factor(set, levels = set_levels))

seg_df <- mat_df %>%
  filter(active) %>%
  group_by(combo_id, is_triple) %>%
  summarise(ymin = min(as.numeric(set)), ymax = max(as.numeric(set)), n_sets = n(), .groups = "drop") %>%
  filter(n_sets > 1)

p4b_mat <- ggplot(mat_df, aes(x = factor(combo_id), y = set)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1.5, ymax = 2.5, fill = "#F4F6F8") +
  geom_point(color = "#DCE1E6", shape = 16, size = 2.7) +
  geom_segment(
    data = seg_df,
    aes(x = factor(combo_id), xend = factor(combo_id), y = ymin, yend = ymax, color = is_triple),
    inherit.aes = FALSE, linewidth = 0.75, show.legend = FALSE
  ) +
  geom_point(
    data = mat_df %>% filter(active),
    aes(color = is_triple), shape = 16, size = 2.8, show.legend = FALSE
  ) +
  scale_color_manual(values = c("FALSE" = COL_INK, "TRUE" = COL_TERRA)) +
  x_upset +
  labs(x = "Framework intersection", y = NULL) +
  theme_min() +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    plot.margin = margin(2, 6, 5, 2)
  )

p4b_sets <- ggplot(set_totals, aes(x = total, y = set)) +
  geom_col(width = 0.48, fill = COL_LIGHT, color = NA) +
  geom_text(aes(label = comma(total)), hjust = 1.15, size = 2.3, color = "#374151") +
  scale_y_discrete(position = "right") +
  scale_x_reverse(limits = c(2400, 0), breaks = c(0, 1500), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Set size", y = NULL) +
  theme_min() +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y.right = element_text(size = 7.3, color = COL_INK, hjust = 0, margin = margin(l = 4, r = 2)),
    axis.text.x = element_text(size = 7.0),
    plot.margin = margin(2, 2, 5, 10)
  )

# Flat 2x2 grid locks p4b_top and p4b_mat into exact column width & x-axis alignment
p4b_grid <- wrap_plots(
  plot_spacer(), p4b_top,
  p4b_sets, p4b_mat,
  ncol = 2, widths = c(0.46, 1), heights = c(2.6, 1.05)
)

fig4 <- (free(p4a) | p4b_grid) + plot_layout(widths = c(0.82, 1.28)) +
  plot_annotation(tag_levels = list(c("a", "b", "", ""))) &
  theme(plot.tag = element_text(face = "bold", size = 10, color = COL_INK))

save_png(fig4, "fig4_depth_and_priority_overlap", 183, 108)

cat("Saved 4 minimalist GenBank-core PNG figures to outputs/figures/\n")
