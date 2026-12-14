# dengue_oni_forecast
Data and code accompanying "Global Predictability of Dengue from the El Niño–Southern Oscillation: Historical Validation and Prospective 2026-27 Outlook", in which we use historical ONI-dengue relationships and the ENSO forecast ensemble to produce a prospective outlook of the upcoming dengue season in light of predicted strong El Niño.

dengue_oni_projection/
├── data/
│   ├── dengue_country.csv                        # Monthly dengue cases aggregated to country level
│   ├── dengue_subnational.csv                    # Monthly dengue cases by province/state
│   ├── iri_enso_plume_2026_08_dynamical_long.csv # IRI dynamical ENSO forecast ensemble, issued August 2026
│   └── iri_enso_plume_2026_11_dynamical_long.csv # IRI dynamical ENSO forecast ensemble, issued November 2026
└── R code/
    ├── process_dengue_data.R  # Cleans and processes raw OpenDengue data; selects spatial resolution; outputs dengue_country.csv and dengue_subnational.csv
    ├── issue_projection.R     # Estimates ENSO-dengue relationships via DLM, runs LOYO cross-validation, and generates prospective projections using the IRI ensemble
    └── figs.R                 # Produces all main text figures
