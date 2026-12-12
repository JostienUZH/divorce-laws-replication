# Replication Package, Problem Set 4

An interactive website replicating Stevenson, B. and Wolfers, J. (2006),
"Bargaining in the Shadow of the Law: Divorce Laws and Family Distress",
*Quarterly Journal of Economics* 121(1), 267-288.

Empirical Methods (03VL22MO0010), University of Zurich, HS 2026.
Website and replication by the Divorce Laws Replication Team.

## Live site

https://divorce-laws-replication-uzh-2026.streamlit.app/

## Running it locally

From the root of this repository:

```bash
py -3.12 -m pip install -r requirements.txt
py -3.12 -m streamlit run "Problem Set 4/streamlit_app.py"
```

On macOS or Linux, use `python3.12` in place of `py -3.12`.

Launch from the repository root, not from inside `Problem Set 4/`. Streamlit
reads its theme only from the folder it is launched in, and the root is also
where Streamlit Community Cloud starts the app, so running it this way
reproduces the deployed site exactly.

## What each file does

| File | Purpose |
| --- | --- |
| `Problem Set 4/streamlit_app.py` | The website, built with Streamlit and Plotly. |
| `Problem Set 4/Replicates R Results.py` | The estimation layer: regressions from our Problem Set 3 R script, ported to Python with `pyfixest`. It is imported by the site and can also be run on its own to check the numbers. |
| `Problem Set 4/Stevenson_Wolfers_2006_divorce.csv` | The analysis panel: 51 jurisdictions, 1964-1996. Both scripts locate it automatically. |
| `Problem Set 4/precompute.R` | Produces `precomputed.json`. Run once in R; not needed to view the site. Requires `data.table`, `fixest`, `did`, `bacondecomp` and `jsonlite`. |
| `Problem Set 4/precomputed.json` | Callaway-Sant'Anna and Goodman-Bacon estimates, stored because they are too slow to recompute interactively. |
| `Problem Set 4/us_states.geojson` | State outlines for the map, bundled so the page does not need network access at load. |
| `requirements.txt` | Python dependencies. At the repository root because that is where Streamlit Community Cloud looks for them. |
| `.streamlit/config.toml` | Streamlit theme. At the repository root because Streamlit reads it only from the folder the app is launched in. |

Most regressions on the site are computed from the panel when the app loads.
The Callaway-Sant'Anna and Goodman-Bacon results are read from
`precomputed.json`.

## Checking the numbers

From the root of the repository:

```bash
py -3.12 "Problem Set 4/Replicates R Results.py"
```

This prints the headline specifications next to the values used in our report
and indicates whether they match.

## Data

`Problem Set 4/Stevenson_Wolfers_2006_divorce.csv` is the Stevenson and Wolfers
panel as distributed with the `bacondecomp` R package,
https://github.com/evanjflack/bacondecomp/tree/master/data (file `divorce.rda`),
converted to CSV. It covers 51 jurisdictions over 1964-1996, with one row per
state, year and sex.
