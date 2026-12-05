# Replication Package, Problem Set 4

An interactive website replicating Stevenson, B. and Wolfers, J. (2006),
"Bargaining in the Shadow of the Law: Divorce Laws and Family Distress",
*Quarterly Journal of Economics* 121(1), 267-288.

Empirical Methods (03VL22MO0010), University of Zurich, HS 2026.
Jostien Bernard Calapés N'toum'Essia, Martin Thomas Muhmenthaler,
Maurin Isler and Thibault Schenkel.

## Live site

<!-- paste the streamlit.app link here once the app is deployed -->

## Running it locally

From the root of this repository:

```
pip install -r "Replication Package Problem Set 4/requirements.txt"
streamlit run "Replication Package Problem Set 4/streamlit_app.py"
```

Python 3.12 is what we used. Running from the repository root rather than from
inside this folder matches how Streamlit Community Cloud starts the app.

## What each file does

| File | Purpose |
| --- | --- |
| `streamlit_app.py` | The website. Five pages, built with Streamlit and Plotly. |
| `Replicates R Results.py` | The estimation layer: the regressions from our Problem Set 3 R script, ported to Python with `pyfixest`. Importable by the site, and runnable on its own to self-check the numbers. |
| `precompute.R` | Produces `precomputed.json`. Run once in R; not needed to view the site. |
| `precomputed.json` | Callaway-Sant'Anna and Goodman-Bacon estimates, stored because they are too slow to compute while someone is clicking. |
| `us_states.geojson` | State outlines for the map, bundled so the page needs no network at load. |
| `requirements.txt` | Python dependencies. |
| `.streamlit/config.toml` | Theme. A copy also sits at the repository root, which is the only location Streamlit Community Cloud reads. |

Every regression on the site is computed live from the panel when the page
loads. The two exceptions above are read from `precomputed.json`.

## Checking the numbers

```
python "Replication Package Problem Set 4/Replicates R Results.py"
```

This prints six headline specifications next to the values from our report and
marks each one as matching or not.

## Data

`Stevenson_Wolfers_2006_divorce.csv`, the authors' own panel: 51 jurisdictions,
1964-1996. Suicide counts from death certificates (NCHS), homicide counts from
the FBI's Supplementary Homicide Reports, reform dates following Friedberg
(1998). The site locates the file automatically, whether it sits in this folder
or in the Problem Set 3 package alongside it.
