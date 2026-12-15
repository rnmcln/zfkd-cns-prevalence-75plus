# Five-year prevalence of malignant CNS tumours in older adults in Germany, 2008–2023

Data and code for the short report "Five-year prevalence of malignant central nervous system tumours in older adults in Germany, 2008–2023" (Lawson McLean A, Kahr J, Senft C).

The analysis uses published aggregate estimates from the German Centre for Cancer Registry Data (Zentrum für Krebsregisterdaten, ZfKD) at the Robert Koch Institute and population data from Eurostat. It

- divides the five-year prevalence of ICD-10 C70–C72 at ages 75 years and over into counts diagnosed <1, 1 to <2 and 2 to <5 years earlier, by differencing the published one-, two- and five-year counts;
- compares the 2008–2023 increase with that expected from population growth at constant rates;
- compares two ZfKD releases (19 November 2025 and 6 October 2026) in all published age groups, for prevalence and for the published incidence rates and period survival;
- reconstructs prevalence from published incidence and period survival as a supplementary analysis.

## Contents

| Path | Content |
|---|---|
| `analysis/prevalence75_analysis.py` | Complete analysis; writes every table and figure |
| `inputs/zfkd_release_2026-10/` | ZfKD query results, release of 6 October 2026, accessed 15 December 2026: prevalence (1, 2, 3, 5 years), incident cases, absolute and relative period survival; `incidence_crude_rate_5y_bands_export/`: CSV export of crude incidence rates by five-year age band, retrieved 16 December 2026 |
| `inputs/zfkd_release_2025-11/` | ZfKD CSV exports and metadata, release of 19 November 2025: five-, ten- and fifteen-year prevalence for all age groups (`exportCSV/`), crude incidence rates by five-year age band (`exportCSV-ExportF*`) and period absolute survival by sex (`exportCSV-ExportC-*`). This release is no longer available from the ZfKD query interface. |
| `inputs/eurostat/` | Eurostat `demo_pjangroup`, Germany, population on 1 January 2004–2025 |
| `outputs/tables/` | Tables 1 and 2, Supplementary Tables S1–S7 (CSV) |
| `outputs/figures/` | Figure 1, Supplementary Figures S1 and S2 (PNG, 600 dpi) |
| `outputs/key_numbers.json` | Values quoted in the text |

The October 2026 ZfKD values were transcribed from the query interface into plain-text files; each file states the release date, access date and query parameters in its header.

## Reproducing the results

Requirements: Python 3.9 or later with pandas, numpy and matplotlib (tested with Python 3.11, pandas 3.0, numpy 2.5, matplotlib 3.11).

```
pip install -r requirements.txt
python analysis/prevalence75_analysis.py
```

The script is deterministic (no random numbers) and overwrites the contents of `outputs/`. Two consecutive runs produce byte-identical files.

## Sources

- Zentrum für Krebsregisterdaten im Robert Koch-Institut. Datenbankabfrage mit Schätzung der Inzidenz, Prävalenz und des Überlebens von Krebs in Deutschland. https://www.krebsdaten.de/abfrage
- Eurostat. Population on 1 January by age group and sex (demo_pjangroup). https://ec.europa.eu/eurostat/databrowser/view/demo_pjangroup

The input files are copies of these public sources, included so that the analysis can be checked; use of the data is subject to the terms of the original providers, and they should be cited as above.

## Licence

Code: MIT licence (see `LICENSE`). Derived tables and figures: CC BY 4.0.
