# Divorce Laws Replication — UZH Empirical Methods

Replication and interactive extension of Stevenson and Wolfers (2006),
*Bargaining in the Shadow of the Law: Divorce Laws and Family Distress*.

The analysis dataset is the Stevenson and Wolfers panel as distributed with the bacondecomp R package, https://github.com/evanjflack/bacondecomp/tree/master/data (file divorce.rda), converted to CSV.

## Interactive website

https://divorce-laws-replication-uzh-2026.streamlit.app/

## Repository structure

- `Replication Package Problem Set 3/` — replication code and data for Problem Set 3
- `Problem Set 4/` — Streamlit website and interactive extension
- Note on layout: .streamlit/config.toml and requirements.txt sit at the repository root rather than in Problem Set 4/, because Streamlit Community Cloud launches the app from the repository root and reads the theme and the dependencies from there. All other website files are in Problem Set 4/
