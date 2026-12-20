# Philippine Endemic Vascular Plants — DNA Barcoding Gap Database

An audit of DNA barcode coverage for the **4,947 non-hybrid Philippine endemic vascular plant species** (147 families) in the WCVP backbone, cross-referenced against NCBI GenBank, IUCN Red List, DENR DAO 2026-20, and CITES. Results feed the live static browser database at <https://philsumabat.github.io/ph-endemics-barcoding/>.

## Data Sources

| Source | Use |
|---|---|
| [WCVP](https://powo.science.kew.org/) via `rWCVPdata` (CC BY 4.0) | Taxonomic backbone: accepted endemic species + species-rank synonyms, with foreign-homonym and infraspecific guards |
| NCBI GenBank (E-utilities) | Barcode counts per locus (*rbcL*, *matK*, ITS, *psbA-trnH*, *trnL-F*), full plastomes, all detected markers, and sequence provenance (`geo_loc_name`, `specimen_voucher`) |
| IUCN Red List API v4 | Global, latest assessment categories (accepted names, binomial-only synonym fallback, PLANTAE + authority checks) |
| `data/dao_2026_20.csv` | DENR DAO 2026-20 conservation statuses (not committed; supply locally with `scientific_name` and `dao_status` columns) |
| `data/cites.csv` | CITES appendices from [Species+](https://speciesplus.net/) (not committed; supply locally with `FullName`/`scientific_name` and `CurrentListing`/`cites_appendix` columns) |

## Setup

1. Run `Rscript setup.R` once to install CRAN packages and `rWCVP`/`rWCVPdata` from GitHub. Figure generation additionally requires `ggplot2`, `scales`, and `patchwork`.
2. Copy `.Renviron.example` to `.Renviron` and add your `ENTREZ_KEY` and `IUCN_REDLIST_KEY` (`CITES_TOKEN` only if regenerating `data/cites.csv`).
3. Raw conservation overlays (`data/dao_2026_20.csv` and `data/cites.csv`) are gitignored and not redistributed here; download them locally from DENR DAO 2026-20 and CITES Species+ before re-running `R/05_merge_and_summarize.R` (if absent, those columns default to blank).

## Run Order

Run scripts from the project root:

1. `R/01_wcvp_backbone.R` — Builds the WCVP backbone of native, extant, non-doubtful Philippine endemic species and their species-rank synonyms; writes `data/cache/ph_query_names.rds`.
2. `R/02_ncbi_counts.R` — Queries NCBI Taxonomy (`[All Names] AND Viridiplantae[Organism]`) and verified `nuccore` UIDs (excluding UNVERIFIED / UNVERIFIED_CONTAM submissions), discovers all genes and plastomes via batched `esummary`, deduplicates UIDs across synonyms, and guards against foreign homonyms; writes `outputs/ncbi_barcoding_summary.csv`.
3. `R/02b_ncbi_provenance.R` — Fetches `geo_loc_name`/country and `specimen_voucher` provenance for every verified UID via E-utilities esummary v2.0 JSON; writes `outputs/ncbi_provenance_summary.csv`.
4. `R/04_iucn_status.R` — Fetches IUCN Red List categories (Global scope, `latest == TRUE`) with authority-compatible synonym fallback; writes `outputs/iucn_status_summary.csv`.
5. `R/05_merge_and_summarize.R` — Anchors on all 4,947 accepted species and merges NCBI, provenance, IUCN, DENR DAO 2026-20, and CITES into `outputs/ph_endemics_master.csv`, `outputs/family_gap_summary.csv`, and `outputs/priority_threatened_gaps.csv`.
6. `R/06_visualizations.R` — Generates the four 300-dpi figures in `outputs/figures/` (coverage by locus/provenance, conservation and CITES gaps, family gaps, depth and priority overlap).
7. `R/07_export_web_db.R` — Exports a compact JSON payload (`docs/data.json`) consumed by the static search app (`docs/index.html`).

The numbering skips `03`: the former BOLD/GBIF step was retired when the pipeline moved to the open WCVP backbone.

Query scripts (`R/02`, `R/02b`, `R/04`) default to `test_mode <- FALSE` and `max_minutes <- 60`, stopping cleanly at `accepted_name` group boundaries and checkpointing caches under `data/cache/`.

## Current Coverage Snapshot (4,947 species)

- **758** species have any GenBank sequence; **724** have at least one barcode locus
- ITS **537**, *trnL-F* **397**, *matK* **318**, *rbcL* **252**, *psbA-trnH* **160**, plastome **62**
- **318** with Philippine locality provenance, **272** of those with a specimen voucher
- IUCN-assessed **1,440**, of which **1,117** threatened; DENR DAO-2026-20 threatened **907**; CITES-listed **936**

## Outputs

- `outputs/ph_endemics_master.csv` — per-species master table
- `outputs/family_gap_summary.csv` — coverage per family
- `outputs/priority_threatened_gaps.csv` — threatened species lacking barcode coverage
- `outputs/ncbi_barcoding_summary.csv`, `outputs/ncbi_provenance_summary.csv`, `outputs/iucn_status_summary.csv` — stage outputs
- `outputs/figures/fig1–fig4*.png`
- `docs/index.html` + `docs/data.json` — static web database
