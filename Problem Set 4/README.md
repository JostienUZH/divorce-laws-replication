# Replication Package, Problem Set 4

An interactive website replicating Stevenson, B. and Wolfers, J. (2006),
"Bargaining in the Shadow of the Law: Divorce Laws and Family Distress",
*Quarterly Journal of Economics* 121(1), 267-288.

Empirical Methods (03VL22MO0010), University of Zurich, HS 2026.
Jostien Bernard Calapés N'toum'Essia, Martin Thomas Muhmenthaler,
Maurin Isler and Thibault Schenkel.

## Live site

https://divorce-laws-replication-uzh-2026.streamlit.app/

## Running it locally

From the root of this repository:

```bash
pip install -r requirements.txt
streamlit run "Problem Set 4/streamlit_app.py"
```

Python 3.12 is what we used. Running from the repository root matches how
Streamlit Community Cloud starts the app.

## What each file does

| File | Purpose |
| --- | --- |
| `Problem Set 4/streamlit_app.py` | The website, built with Streamlit and Plotly. |
| `Problem Set 4/Replicates R Results.py` | The estimation layer: regressions from our Problem Set 3 R script, ported to Python with `pyfixest`. It is imported by the site and can also be run on its own to check the numbers. |
| `Problem Set 4/precompute.R` | Produces `precomputed.json`. Run once in R; not needed to view the site. |
| `Problem Set 4/precomputed.json` | Callaway-Sant'Anna and Goodman-Bacon estimates, stored because they are too slow to recompute interactively. |
| `Problem Set 4/us_states.geojson` | State outlines for the map, bundled so the page does not need network access at load. |
| `requirements.txt` | Python dependencies for the Streamlit app. |
| `.streamlit/config.toml` | Streamlit theme configuration used by Community Cloud. |

Most regressions on the site are computed from the panel when the app loads.
The Callaway-Sant'Anna and Goodman-Bacon results are read from
`precomputed.json`.

## Checking the numbers

From the root of the repository:

```bash
python "Problem Set 4/Replicates R Results.py"
```

This prints the headline specifications next to the values used in our report
and indicates whether they match.

## Data

`Problem Set 4/Stevenson_Wolfers_2006_divorce.csv` contains the authors' panel
for 51 jurisdictions over 1964-1996. The site locates the file automatically.
