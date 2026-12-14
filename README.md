# dengue_oni_projection

Data and code accompanying **"Global Predictability of Dengue from the El Niño–Southern Oscillation: Historical Validation and Prospective 2026–27 Outlook"**.

We use historical relationships between the Oceanic Niño Index (ONI) and dengue incidence, estimated via a distributed lag model (DLM) with leave-one-dengue-year-out (LOYO) cross-validation, to produce a prospective outlook of the 2026–27 dengue season conditioned on the IRI dynamical ENSO forecast ensemble.

---

## Repository structure

**`data/`**
- `dengue_country.csv` — Monthly dengue cases aggregated to country level
- `dengue_subnational.csv` — Monthly dengue cases by province/state
- `iri_enso_plume_2026_08_dynamical_long.csv` — IRI dynamical ENSO forecast ensemble, issued August 2026
- `iri_enso_plume_2026_11_dynamical_long.csv` — IRI dynamical ENSO forecast ensemble, issued November 2026

**`R code/`**
- `process_dengue_data.R` — Cleans and processes raw OpenDengue data; selects spatial resolution; outputs `dengue_country.csv` and `dengue_subnational.csv`
- `issue_projection.R` — Estimates ENSO–dengue relationships via DLNM, runs LOYO cross-validation, and generates prospective projections using the IRI ensemble
- `figs.R` — Produces all main text figures

---

## Data sources

- **Dengue surveillance**: [OpenDengue](https://figshare.com/articles/dataset/OpenDengue_V1_2/24259573) — global dengue case data compiled from national ministries of health, PAHO PLISA, WHO regional offices, Project Tycho, and published literature
- **ENSO forecasts**: IRI/CCSR dynamical model ensemble, extracted from the [IRI ENSO forecast plume](https://iri.columbia.edu/our-expertise/climate/forecasts/enso/current/) (August and November 2026 issuances)
- **Observed ONI**: [NOAA Climate Prediction Center](https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt)

---

## Requirements

All analysis is conducted in R. Key packages: `tidyverse`, `dlnm`, `lubridate`, `sf`, `rnaturalearth`.

---

## Citation

Adams QH et al. (in review). Global Predictability of Dengue from the El Niño–Southern Oscillation: Historical Validation and Prospective 2026–27 Outlook.
