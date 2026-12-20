# Philippine Endemic Vascular Plants: DNA Barcoding Gaps

I put this together to check how much of the Philippine endemic vascular flora has public DNA barcode sequences on NCBI GenBank, and which threatened species are still missing. It covers 4,947 non-hybrid endemic species across 147 families from Kew's World Checklist of Vascular Plants (WCVP), paired with IUCN Red List, DENR DAO 2026-20, and CITES listings.

You can browse and filter the dataset here: <https://philsumabat.github.io/ph-endemics-barcoding/>

This builds on earlier Philippine barcode audits like Berba & Matias (2022, *PeerJ*, `doi:10.7717/peerj.13146`) using a checklist-first open backbone. Counts reflect public GenBank records only, so private BOLD records and unpublished lab sequences are not included. WCVP can also lag behind newly described Philippine species, so check Co's Digital Flora of the Philippines for the most recent taxonomic additions.

## Data sources

| Source | What it provides |
|---|---|
| [WCVP](https://powo.science.kew.org/) via `rWCVPdata` (CC BY 4.0) | Accepted endemic species, species-rank synonyms, lifeform, and climate data |
| NCBI GenBank (E-utilities) | Verified sequence counts (*rbcL*, *matK*, ITS, *psbA-trnH*, *trnL-F*, plastomes), detected genes, and voucher or locality metadata |
| IUCN Red List API v4 | Global latest assessment categories |
| DENR DAO 2026-20 | National threatened plant statuses (`data/dao_2026_20.csv`) |
| [CITES Species+](https://speciesplus.net/) | Appendix I and II trade listings (`data/cites.csv`) |

## Setup

1. Run `Rscript setup.R` to install CRAN packages along with `rWCVP` and `rWCVPdata`. Plots also use `ggplot2`, `scales`, and `patchwork`.
2. Copy `.Renviron.example` to `.Renviron` and add your `ENTREZ_KEY` and `IUCN_REDLIST_KEY` (`CITES_TOKEN` is only needed if you regenerate `data/cites.csv`).
3. Place local copies of `data/dao_2026_20.csv` and `data/cites.csv` in `data/` before running the merge step.

## Running the pipeline

Run these scripts in order from the project root:

1. `R/01_wcvp_backbone.R`: pulls native, extant Philippine endemic species and species-rank synonyms from WCVP into `data/cache/ph_query_names.rds`.
2. `R/02_ncbi_counts.R`: queries NCBI Taxonomy and curated `nuccore` records (skipping `UNVERIFIED` and `UNVERIFIED_CONTAM`), deduplicates across synonyms, and checks for foreign homonyms.
3. `R/02b_ncbi_provenance.R`: checks `geo_loc_name` and specimen voucher fields for every matched sequence UID.
4. `R/04_iucn_status.R`: fetches global IUCN Red List v4 categories with synonym fallback.
5. `R/05_merge_and_summarize.R`: joins everything onto the 4,947 WCVP species, writes the summary CSVs, and updates `docs/data.json`.
6. `R/06_visualizations.R`: generates the four 300 dpi figures in `outputs/figures/`.
7. `R/07_export_web_db.R`: exports `docs/data.json` for the web app in `docs/index.html`.

The API scripts (`R/02`, `R/02b`, `R/04`) checkpoint under `data/cache/` and stop cleanly at 60 minutes (`max_minutes <- 60`), so re-running picks up where the last run stopped.

## Current snapshot (4,947 species)

- 758 species (15.3%) have at least one verified GenBank sequence; 724 have a standard barcode locus
- Per locus: ITS 537, *trnL-F* 397, *matK* 318, *rbcL* 252, *psbA-trnH* 160, complete plastome 62
- 318 species have Philippine locality metadata, and 272 of those carry a formal specimen voucher
- 1,440 are assessed on the IUCN Red List (1,117 threatened), 907 match DENR DAO 2026-20, and 936 are listed under CITES

## Outputs

- `outputs/ph_endemics_master.csv`: per-species master table
- `outputs/family_gap_summary.csv`: coverage summary by family
- `outputs/priority_threatened_gaps.csv`: threatened species with missing barcode coverage
- `outputs/ncbi_barcoding_summary.csv`, `outputs/ncbi_provenance_summary.csv`, `outputs/iucn_status_summary.csv`: stage tables
- `outputs/figures/`: four summary figures
- `docs/index.html` and `docs/data.json`: static web database
