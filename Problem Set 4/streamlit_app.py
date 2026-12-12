"""
Website for our Stevenson & Wolfers (2006) replication.

Run locally:  py -3.12 -m streamlit run streamlit_app.py

Files it needs, all in this folder:
  "Replicates R Results.py"            the regressions, ported from our R script
  Stevenson_Wolfers_2006_divorce.csv   the authors' panel
  precomputed.json                     Callaway-Sant'Anna + Goodman-Bacon
  .streamlit/config.toml               theme

Layout follows the sketch: a row of tabs across the top, and next to most
blocks a small round button that opens the underlying numbers while you read.

Everything that can re-estimate live does. A TWFE regression on 1,683 rows
takes about 20 ms, so the state picker, the control blocks and the sample-period
slider all genuinely refit. The two exceptions are Callaway-Sant'Anna and
Goodman-Bacon: the CS bootstrap takes ~20 seconds, so those are read from
precomputed.json.
"""

import importlib.util
import json
from pathlib import Path
from urllib.parse import quote

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

HERE = Path(__file__).resolve().parent
BLUE, RED, GREEN, AMBER, GREY = "#1B4F72", "#7B241C", "#1E8449", "#B9770E", "#AEB6BF"

# "map" draws the real United States from us_states.geojson, which ships in
# this folder. Plotly's own usa map would instead fetch its geography from
# cdn.plot.ly every time a visitor loads the page, so we carry the outlines
# ourselves: the page then needs no network at all and cannot break if that CDN
# is slow or blocked. "tiles" is a fallback that draws one square per state.
MAP_STYLE = "map"

st.set_page_config(page_title="Divorce laws and female suicide",
                   page_icon="📉", layout="wide")

st.markdown("""
<style>
  .block-container {max-width: 1500px; padding-top: 1.5rem; padding-bottom: 4rem;
                    padding-left: 3.5rem; padding-right: 3.5rem;}
  p, li {font-size: 1.07rem; line-height: 1.62;}
  /* Charts, tables and the map take the full width. Running text stops a
     little short of it, because a line the whole width of a monitor is hard
     to follow, but not so short that it looks stranded in a corner. */
  .stMain [data-testid="stMarkdownContainer"] p,
  .stMain [data-testid="stMarkdownContainer"] li,
  .stMain [data-testid="stCaptionContainer"] p {max-width: 1150px;}
  /* the verdict callouts: aligned with the text column, text filling the box */
  .stMain [data-testid="stAlert"] {max-width: 1150px;}
  .stMain [data-testid="stAlert"] [data-testid="stMarkdownContainer"] p
      {max-width: none;}
  [data-testid="stSidebar"] [data-testid="stMarkdownContainer"] p,
  [data-testid="stSidebar"] [data-testid="stCaptionContainer"] p,
  [data-testid="stPopover"] [data-testid="stMarkdownContainer"] p,
  [data-testid="stPopover"] [data-testid="stCaptionContainer"] p
      {max-width: none;}
  h1 {letter-spacing: -0.5px;}
  h2 {margin-top: 0.4rem; padding-top: 0.6rem;}
  [data-testid="stMetricValue"] {font-size: 1.85rem;}
  [data-testid="stCaptionContainer"] {color: #5D6D7E;}
  /* the "show table" buttons from the sketch, labelled rather than bare */
  [data-testid="stPopoverButton"] {
      border-radius: 999px !important;
      height: 2.9rem !important; padding: 0 1.25rem !important;
      display: inline-flex !important;
      align-items: center !important; justify-content: center !important;
      border: 1.5px solid #1B4F72 !important; color: #1B4F72 !important;
      background: #fff !important; font-weight: 600 !important;
      white-space: nowrap !important;
  }
  [data-testid="stPopoverButton"] p {font-size: 1.02rem !important;
                                     margin: 0 !important;}
  [data-testid="stPopoverButton"]:hover {background: #1B4F72 !important;
                                         color: #fff !important;}
  [data-testid="stPopoverButton"]:hover p {color: #fff !important;}
  [data-testid="stPopoverButton"] svg {display: none !important;}
  /* the menu down the left */
  [data-testid="stSidebar"] {min-width: 310px; background: #F7F9FB;
                             border-right: 1px solid #E3E8EC;}
  [data-testid="stSidebar"] .block-container {padding-top: 2rem;}
  [data-testid="stSidebar"] [role="radiogroup"] {gap: 0.15rem;}
  [data-testid="stSidebar"] [role="radiogroup"] label {
      font-size: 1.12rem; padding: 0.55rem 0.7rem; border-radius: 7px;
      width: 100%; transition: background 0.12s;}
  [data-testid="stSidebar"] [role="radiogroup"] label:hover {background: #E8EEF4;}
  [data-testid="stSidebar"] [role="radiogroup"] label p {font-size: 1.12rem;}
</style>
""", unsafe_allow_html=True)


# --- our own code -----------------------------------------------------------
# The estimation file has spaces in its name, so it cannot be imported with a
# plain `import`. This loads it by path instead.
@st.cache_resource
def _estimation():
    spec = importlib.util.spec_from_file_location(
        "replication", HERE / "Replicates R Results.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@st.cache_data
def _precomputed():
    return json.loads((HERE / "precomputed.json").read_text())


@st.cache_data
def _geometry():
    """State outlines, keyed by two-letter code. Bundled, not fetched."""
    return json.loads((HERE / "us_states.geojson").read_text())


@st.cache_data
def _projected():
    """Project the outlines to flat x/y and hand back plain coordinates.

    We do the projection here rather than letting Plotly do it, because every
    Plotly `geo` subplot downloads a basemap from cdn.plot.ly before it will
    draw anything, even with the basemap switched off. Drawing the polygons on
    ordinary axes instead means the map needs no network at all.

    This is the standard Albers equal-area conic used for maps of the United
    States: standard parallels 29.5 and 45.5 degrees, central meridian 96 West.
    """
    from math import radians, sin, cos, sqrt

    p1, p2, p0, lon0 = radians(29.5), radians(45.5), radians(37.5), radians(-96)
    n = (sin(p1) + sin(p2)) / 2
    C = cos(p1) ** 2 + 2 * n * sin(p1)
    rho0 = sqrt(C - 2 * n * sin(p0)) / n

    def project(lon, lat):
        lat, lon = radians(lat), radians(lon)
        rho = sqrt(max(C - 2 * n * sin(lat), 0.0)) / n
        theta = n * (lon - lon0)
        return rho * sin(theta), rho0 - rho * cos(theta)

    def rings(geom):
        polys = ([geom["coordinates"]] if geom["type"] == "Polygon"
                 else geom["coordinates"])
        # outer ring of each polygon; these states have no holes
        return [[project(x, y) for x, y in poly[0]] for poly in polys]

    out = {}
    for f in _geometry()["features"]:
        rs = rings(f["geometry"])
        xs, ys = [], []
        for r in rs:                      # None breaks the line between pieces
            xs += [pt[0] for pt in r] + [None]
            ys += [pt[1] for pt in r] + [None]
        big = max(rs, key=len)            # label the largest piece, not an islet
        out[f["id"]] = {
            "name": f["properties"]["name"], "x": xs[:-1], "y": ys[:-1],
            "cx": sum(pt[0] for pt in big) / len(big),
            "cy": sum(pt[1] for pt in big) / len(big)}
    return out


A = _estimation()
PRE = _precomputed()
REPORT = PRE["report"]
REPO = "https://github.com/JostienUZH/divorce-laws-replication"

# The site is public, so it carries a team name rather than ours. Change this
# one line to whatever the group wants to be called.
TEAM_NAME = "Divorce Laws Replication Team"

# The two package folders, spelled exactly as the repository names them. Only
# the Links page uses these, to build its URLs; the data file is found by
# searching sibling folders, so it does not care what they are called.
#
# One caveat if the deploy ever fails while installing dependencies: Streamlit
# Community Cloud passes the entrypoint folder to the installer without quoting
# it, so a space in the Problem Set 4 folder name breaks the build unless
# requirements.txt sits at the root of the repository instead of in the folder.
PS3_DIR = "Replication Package Problem Set 3"
PS4_DIR = "Problem Set 4"

# Every control spelled out, so the dropdown says what each variable is. The
# lookup falls back to the name itself rather than to a guess, which also keeps
# it safe to apply twice.
CONTROL_LABELS = {
    "afdcmax": "maximum welfare benefit, family of four (afdcmax)",
    "lnpersinc": "log state personal income per capita (lnpersinc)",
    "stateur": "state unemployment rate (stateur)",
    "femep": "female-to-male employment ratio (femep)",
    "shwhite": "share of the population white (shwhite)",
    "shblack": "share of the population black (shblack)",
    "sa14t19": "share of the population aged 14–19 (sa14t19)",
    "sa20t29": "share aged 20–29 (sa20t29)",
    "sa30t39": "share aged 30–39 (sa30t39)",
    "sa40t49": "share aged 40–49 (sa40t49)",
    "sa50t59": "share aged 50–59 (sa50t59)",
    "sa60t69": "share aged 60–69 (sa60t69)",
    "sa70t79": "share aged 70–79 (sa70t79)",
    "sa80t89": "share aged 80–89 (sa80t89)",
    "sa90pl": "share aged 90 and over (sa90pl)",
}


# --- cached wrappers --------------------------------------------------------
@st.cache_data(show_spinner=False)
def static(sex="Female", controls=False, cluster=True, states=None, years=None):
    return A.static_effect(sex=sex, controls=list(controls) if isinstance(controls, tuple) else controls,
                           cluster=cluster,
                           states=list(states) if states else None,
                           years=years)


@st.cache_data(show_spinner=False)
def dynamic(sex, controls):
    return A.dynamic_table(sex=sex, controls=controls)


@st.cache_data(show_spinner=False)
def events(sex, controls):
    return A.event_study(sex=sex, controls=controls)


@st.cache_data(show_spinner=False)
def lead(sex):
    return A.lead_test(sex=sex)


@st.cache_data(show_spinner=False)
def ovb_one(variable):
    return A.ovb(variable)


@st.cache_data(show_spinner=False)
def ovb_all():
    return A.ovb_table()


@st.cache_data(show_spinner=False)
def ages():
    return A.age_profile()


@st.cache_data(show_spinner=False)
def placebo_table():
    return A.placebos()


@st.cache_data(show_spinner=False)
def homicide_table():
    return A.homicide()


@st.cache_data(show_spinner=False)
def adoption():
    p = A.load_panel()
    return p[["st", "divyear"]].drop_duplicates().reset_index(drop=True)


# --- small helpers ----------------------------------------------------------
def stat(col, label, value, note):
    """Metric plus a plain note. st.metric's `delta` would draw an arrow, which
    reads as 'this went up' and is wrong for everything we show."""
    col.metric(label, value)
    col.caption(note)


def numbers(label, frame, note=None, key=None):
    """The round button from the sketch: opens the table behind a chart."""
    with st.popover("▦  Show table", help=label):
        st.markdown(f"**{label}**")
        st.dataframe(frame, hide_index=True, width="stretch")
        if note:
            st.caption(note)


def fmt(v, s=None, dp=1):
    t = f"{v:.{dp}f}" if s is None else f"{v:.{dp}f} ({s:.{dp}f})"
    return neg(t)


def neg(x):
    """A real minus sign, so computed figures match the prose around them."""
    return str(x).replace("-", "\u2212")


# ============================================================================
# The menu lives in the left-hand column. Besides matching the sketch, it means
# only the page being looked at is built: with tabs, Streamlit runs all five
# bodies on every click, so every regression on every page re-ran each time.
MAIN, STORY, EXT, EXTRA, LINKS = (
    "Main Page", "The Story the Data Tells Us", "Our Extension",
    "Extra", "Links")

with st.sidebar:
    st.markdown("#### Divorce laws and female suicide")
    st.caption("Stevenson & Wolfers (2006), replicated")
    st.write("")
    page = st.radio("Pages", [MAIN, STORY, EXT, EXTRA, LINKS],
                    label_visibility="collapsed", key="page")
    st.divider()
    st.caption(
        f"Empirical Methods (03VL22MO0010), University of Zurich, HS 2026. "
        f"Replication report and website by the {TEAM_NAME}.")


# ============================================================================
# MAIN PAGE
# ============================================================================
if page == MAIN:
    st.title("Did making divorce easier make women safer?")

    st.markdown(
        """
Between 1969 and 1985, 36 US states and the District of Columbia replaced
mutual-consent divorce with **unilateral divorce**: either spouse could end a
marriage without the other agreeing. Stevenson and Wolfers asked whether that changed what happened
*inside* marriages, not just how many of them ended.

The idea is bargaining. If you can leave without permission, your threat to
leave becomes credible, and that shifts the balance of power even in marriages
that continue. If they were right, the effects should show up among couples who
never divorce at all.
        """
    )

    paper_avg, paper_avg_se = A.PAPER_2F_AVG
    _, (rep_avg, rep_avg_se) = dynamic("Female", True)

    with st.container(border=True):
        st.subheader("Paper summary")
        st.markdown(
            """
**Research question.** From the late 1960s, US states began letting one spouse
end a marriage without the other agreeing. Stevenson and Wolfers asked whether
that changed life *inside* marriages, not just how many of them ended. Their
test was whether female suicide fell.

**Main takeaway.** It did fall, and it kept falling for about twenty years. We
find the same pattern in the same data. What we are much less sure about is
**how big** the fall was. Depending on which states you compare against, and on
how carefully the statistics are handled, this one dataset gives anything from
almost nothing to a drop of nearly a fifth. So: reasonably confident about the
direction, not confident about the size.
            """
        )

        c1, c2, c3 = st.columns(3)
        stat(c1, "Original paper", neg(f"{paper_avg:.1f}%"),
             f"20-year average, preferred specification (SE {paper_avg_se:.1f})")
        stat(c2, "Our replication", neg(f"{rep_avg:.1f}%"),
             f"same specification (SE {rep_avg_se:.1f})")
        stat(c3, "A newer method",
             neg(f"{REPORT['cs_never_treated']['att']}%"),
             "Callaway–Sant'Anna, built for reforms that arrive in different "
             "years; 42 states")

    st.markdown(
        """
- **The main pattern holds up.** Female suicide falls gradually after reform,
  and men show no comparable long-run pattern. That weakens any explanation
  based on something happening to a whole state, which should have moved both.
  It does not rule out something that affected only women.
- **It is far less precise than it first looks.** A state's suicide rate is
  closely tied to its own past, so 33 years of data from one state carry much
  less independent information than 33 unrelated observations would. Once we
  allow for that, the estimate stays at −5.6% but its margin of error nearly
  doubles, from 2.2 to 4.3, and the result stops being statistically
  significant.
- **The size depends on who you compare against.** Drop the nine states that
  already had unilateral divorce before the data begins and the estimate moves
  to −0.6%. A method designed for reforms arriving in different years, run on
  those same 42 states, gives −19.4%.
- **That spread is a warning, not a winner.** These alternatives answer related
  but not identical questions, using different comparison states and different
  ways of averaging. None of them is "the" answer.
        """
    )

    st.divider()

    # ---- who changed the law, and when ------------------------------------
    h1, h2 = st.columns([0.8, 0.2])
    h1.header("Who changed the law, and when")
    ad = adoption()
    with h2:
        st.write("")
        tbl = (ad.assign(Status=lambda t: t["divyear"].map(
                   lambda d: "already unilateral in 1964" if d < 1964
                   else ("never adopted" if d > 1996 else str(int(d)))))
                 .rename(columns={"st": "State"})[["State", "Status"]]
                 .sort_values("State"))
        numbers("Adoption year by state", tbl,
                "Nine states were already unilateral before the data begins; "
                "five never adopted.")

    st.markdown(
        "States did not reform together. Drag the year and watch the country "
        "fill in. This staggered timing is what makes the study possible and, "
        "further down, what makes it fragile."
    )

    year = st.slider("Year", 1964, 1996, 1976, key="year")

    def _status(dy):
        if dy < 1964:
            return "Already unilateral before 1964"
        if dy > 1996:
            return "Never adopted"
        return f"Unilateral by {year}" if dy <= year else "Not yet"

    ad_y = ad.assign(status=[_status(d) for d in ad["divyear"]])
    order = ["Already unilateral before 1964", f"Unilateral by {year}",
             "Not yet", "Never adopted"]
    colors = {"Already unilateral before 1964": AMBER,
              f"Unilateral by {year}": BLUE,
              "Not yet": "#EAEDED", "Never adopted": GREY}

    if MAP_STYLE == "map":
        shapes = _projected()
        status_of = dict(zip(ad_y["st"], ad_y["status"]))
        fig_map = go.Figure()
        for status in order:
            members = [c for c in shapes if status_of.get(c) == status]
            if not members:
                continue
            xs, ys = [], []
            for c in members:             # one trace per legend entry
                xs += shapes[c]["x"] + [None]
                ys += shapes[c]["y"] + [None]
            fig_map.add_trace(go.Scatter(
                x=xs, y=ys, name=status, mode="lines", fill="toself",
                fillcolor=colors[status], line=dict(color="white", width=0.8),
                hoveron="fills", hoverinfo="name", opacity=1))
        # Invisible markers at the state centres. Plotly hovers filled shapes
        # only at the trace level, so these carry the per-state label.
        fig_map.add_trace(go.Scatter(
            x=[shapes[c]["cx"] for c in shapes],
            y=[shapes[c]["cy"] for c in shapes],
            mode="markers", marker=dict(size=16, opacity=0), showlegend=False,
            customdata=[[shapes[c]["name"], status_of.get(c, "")] for c in shapes],
            hovertemplate="<b>%{customdata[0]}</b><br>%{customdata[1]}<extra></extra>"))
        # DC is a few pixels across at true scale, so it also gets a
        # labelled dot out in the Atlantic. It is in the panel and it reformed,
        # so leaving it invisible would quietly drop a jurisdiction.
        xs_all = [v for c in shapes for v in shapes[c]["x"] if v is not None]
        span = max(xs_all) - min(xs_all)
        dc, dc_status = shapes["DC"], status_of.get("DC", "")
        fig_map.add_trace(go.Scatter(
            x=[dc["cx"] + 0.07 * span], y=[dc["cy"] - 0.03 * span],
            mode="markers+text", text=["DC"], textposition="middle right",
            textfont=dict(size=11, color="#5D6D7E"), showlegend=False,
            marker=dict(size=11, color=colors[dc_status],
                        line=dict(color="white", width=1.2)),
            hovertemplate="<b>District of Columbia</b><br>" + dc_status
                          + "<extra></extra>"))
        fig_map.update_layout(
            height=540, margin=dict(l=0, r=0, t=0, b=0), plot_bgcolor="white",
            xaxis=dict(visible=False),
            yaxis=dict(visible=False, scaleanchor="x", scaleratio=1),
            legend=dict(orientation="h", y=0.04, x=0.5, xanchor="center",
                        bgcolor="rgba(255,255,255,0.75)"),
            hoverlabel=dict(bgcolor="white"))
    else:
        # One square per jurisdiction, laid out roughly geographically.
        TILE = {
            "AK": (0, 0), "ME": (0, 11), "VT": (1, 10), "NH": (1, 11),
            "WA": (2, 1), "ID": (2, 2), "MT": (2, 3), "ND": (2, 4), "MN": (2, 5),
            "IL": (2, 6), "WI": (2, 7), "MI": (2, 8), "NY": (2, 9), "RI": (2, 10),
            "MA": (2, 11), "OR": (3, 1), "NV": (3, 2), "WY": (3, 3), "SD": (3, 4),
            "IA": (3, 5), "IN": (3, 6), "OH": (3, 7), "PA": (3, 8), "NJ": (3, 9),
            "CT": (3, 10), "CA": (4, 1), "UT": (4, 2), "CO": (4, 3), "NE": (4, 4),
            "MO": (4, 5), "KY": (4, 6), "WV": (4, 7), "VA": (4, 8), "MD": (4, 9),
            "DE": (4, 10), "AZ": (5, 2), "NM": (5, 3), "KS": (5, 4), "AR": (5, 5),
            "TN": (5, 6), "NC": (5, 7), "SC": (5, 8), "DC": (5, 9), "OK": (6, 4),
            "LA": (6, 5), "MS": (6, 6), "AL": (6, 7), "GA": (6, 8), "HI": (7, 0),
            "TX": (7, 3), "FL": (7, 9)}
        fig_map = go.Figure()
        for status in order:
            sel = ad_y[ad_y["status"] == status]
            if sel.empty:
                continue
            xy = [TILE[s] for s in sel["st"]]
            fig_map.add_trace(go.Scatter(
                x=[c for _, c in xy], y=[-r for r, _ in xy],
                mode="markers+text", name=status,
                marker=dict(symbol="square", size=34, color=colors[status],
                            line=dict(width=1, color="white")),
                text=list(sel["st"]), textposition="middle center",
                textfont=dict(size=11,
                              color="white" if status != "Not yet" else "#808B96"),
                hovertemplate="%{text}<br>" + status + "<extra></extra>"))
        fig_map.update_layout(
            height=460, margin=dict(l=0, r=0, t=10, b=0), plot_bgcolor="white",
            xaxis=dict(visible=False, range=[-0.7, 11.7]),
            yaxis=dict(visible=False, range=[-7.7, 0.7], scaleanchor="x"),
            legend=dict(orientation="h", y=-0.02, x=0.5, xanchor="center"))
    n_pre = int((ad["divyear"] < 1964).sum())
    n_by = int(((ad["divyear"] >= 1964) & (ad["divyear"] <= year)).sum())
    n_never = int((ad["divyear"] > 1996).sum())

    map_col, side_col = st.columns([0.72, 0.28])
    with map_col:
        st.plotly_chart(fig_map, width="stretch")
    with side_col:
        st.write("")
        st.metric("Already unilateral in 1964", n_pre)
        st.metric(f"Had adopted by {year}", n_pre + n_by)
        st.metric("Never adopted", n_never)
        st.caption(
            f"51 jurisdictions including DC. Eleven states switched in 1973 "
            f"alone. The {n_pre} shown in amber were already unilateral before "
            "the data begins, so they have no 'before' to observe. That turns "
            "out to matter a great deal, and Our Extension is where it bites."
        )

    st.divider()

    # ---- omitted variable bias --------------------------------------------
    o1, o2 = st.columns([0.8, 0.2])
    o1.header("What else could explain it?")
    with o2:
        st.write("")
        full = (ovb_all()
                .assign(variable=lambda t: t["variable"].map(
                    lambda v: CONTROL_LABELS.get(v, v)))
                .rename(columns={
                    "variable": "Variable", "gamma": "γ  (partial association with suicide)",
                    "delta": "δ  (association with reform)",
                    "bias_pp": "Implied coefficient change (pp)"}))
        numbers("Coefficient change from each observed control", full.round(4),
                "Sorted by the absolute size of the one-at-a-time coefficient change.")

    st.markdown(
        """
Maybe the law is not what caused the fall. Suppose women's job prospects
happened to improve in exactly the states that reformed first. Suicide would
have dropped in those states anyway, and we would be handing the credit to the
wrong thing.

For an omitted variable to change the coefficient, two partial relationships
must be present. It must be related to suicide conditional on the other terms in
the model, captured by **γ**, and it must also be systematically related to
reform status, captured by **δ**. If either relationship is zero, omitting that
variable does not change the treatment coefficient in this nested regression.

The product γ × δ is the exact coefficient change between the short and long
regressions shown here. It is not, by itself, proof of causal omitted-variable
bias unless the longer specification is correctly identified.

Pick a variable and see how it does on both counts.
        """
    )

    var = st.selectbox("Possible confounder", A.CONTROLS,
                       index=A.CONTROLS.index("femep"), key="ovbvar",
                       format_func=lambda v: CONTROL_LABELS.get(v, v))

    o = ovb_one(var)
    v1, v2, v3 = st.columns(3)
    stat(v1, "γ — partial relation with suicide", neg(f"{o['gamma']:+.3f}"),
         f"p = {o['gamma_p']:.2f}" + ("" if o["gamma_p"] < 0.1 else ", not significant"))
    stat(v2, "δ — association with reform", neg(f"{o['delta']:+.3f}"),
         f"p = {o['delta_p']:.2f}" + ("" if o["delta_p"] < 0.1 else ", not significant"))
    stat(v3, "Implied coefficient change", neg(f"{o['bias_pp']:+.2f} pp"),
         neg(f"on an estimate of {o['short_pp']:.1f}%"))

    # The whole argument of this section is one of scale: every possible bias
    # is tiny next to the estimate it would have to explain. Drawing them on
    # the same axis is the quickest way to see that.
    allb = ovb_all()
    fig_ovb = go.Figure(go.Bar(
        x=allb["bias_pp"], orientation="h",
        y=[CONTROL_LABELS.get(v, v).split(" (")[0] for v in allb["variable"]],
        marker_color=[BLUE if v == var else "#C6D4E1" for v in allb["variable"]],
        customdata=[CONTROL_LABELS.get(v, v) for v in allb["variable"]],
        hovertemplate="%{customdata}<br>implied bias %{x:+.2f} pp<extra></extra>"))
    fig_ovb.add_vline(
        x=o["short_pp"], line_dash="dash", line_color=RED, line_width=1.5,
        annotation_text=neg(f"  the estimate itself, {o['short_pp']:.1f} pp"),
        annotation_position="top right",
        annotation_font=dict(color=RED, size=13))
    fig_ovb.update_layout(
        height=520, margin=dict(l=0, r=0, t=30, b=0), plot_bgcolor="white",
        xaxis=dict(title="Coefficient change when this variable is omitted (pp)",
                   range=[o["short_pp"] - 0.7, 1.2], gridcolor="#EEE",
                   zerolinecolor="#999", zerolinewidth=1),
        yaxis=dict(autorange="reversed", title=None, tickfont=dict(size=12)))
    st.plotly_chart(fig_ovb, width="stretch")

    st.caption(
        neg(f"For the variable selected above, γ × δ = {o['bias_pp']:+.2f} pp.")
        + f" The identity β_short = β_long + γδ holds to "
        f"{abs(o['identity_gap']):.0e}, so every bar is the exact difference "
        "between two regressions we ran, not an approximation."
    )

    worst = allb.iloc[0]
    fem = allb[allb["variable"] == "femep"].iloc[0]
    st.info(
        "**Do the observed controls explain the estimate?** Not much in these "
        "one-at-a-time checks. The largest coefficient change among the fifteen "
        f"observed controls is {CONTROL_LABELS[worst['variable']].split(' (')[0]} "
        "at " + neg(f"{worst['bias_pp']:+.2f} pp") + ".\n\n"
        "For the female-to-male employment ratio, the implied change is "
        + neg(f"{fem['bias_pp']:+.2f} pp")
        + ", opposite to the negative-bias mechanism discussed in our report. "
        "Neither component is individually statistically significant.\n\n"
        "These checks do not rule out unobserved confounders, combinations of "
        "omitted variables, or post-treatment controls. They only show that the "
        "observed proxies considered here do not account for much of the "
        "headline coefficient."
    )

    st.divider()

    # ---- questions ---------------------------------------------------------
    st.header("Three exam-style questions")
    st.caption(
        "Written in the format of the course mock exam: points are marked, the "
        "questions get harder, and each one attacks an assumption or a "
        "specification choice that our replication actually relies on. "
        "40 points in total. Try them before opening the answers."
    )

    with st.expander(
            "**Question 1 [10 points] — Is the headline result significant?**  "
            "Our static two-way fixed effects regression of female suicide on "
            "unilateral divorce gives a coefficient of −5.6%. With "
            "heteroskedasticity-robust (HC1) standard errors the standard error "
            "is 2.2; clustering by state it is 4.3. The mean female suicide rate "
            "in the panel is 54.4 per million women per year."):
        st.markdown(
            """
**(a) [3 points]** Is the estimated effect statistically significant at the 5%
level under each of the two standard errors? Is it economically significant?

**(b) [3 points]** The coefficient is −5.6% either way. Explain why the choice
of standard error cannot change the point estimate.

**(c) [4 points]** True, False or Uncertain, with a brief explanation.
*"Because clustering leaves the point estimate at −5.6%, the clustered standard
errors tell us nothing new about whether unilateral divorce reduced female
suicide."*

---

#### Answers

**(a)** Robust: t = −5.6 / 2.2 = −2.52, p = 0.012, so significant at the 5%
level. Clustered: t = −5.6 / 4.3 = −1.31, p = 0.19, not significant at any
conventional level. A wild cluster bootstrap gives p = 0.22, which agrees with
the clustered result.

Economic significance is a separate question and concerns the size of the
effect, not its p-value. Against a mean of 54.4 per million women per year,
5.6% is roughly 3.0 fewer deaths per million women per year, or about 0.3 per
100,000. That is not a trivial quantity for a cause of death at this base rate.
The honest summary is that the point estimate is economically meaningful while
the clustered standard error leaves us unable to distinguish it from zero.

**(b)** The OLS coefficient is β̂ = (X′X)⁻¹X′y, a function of the data alone.
Nothing in it depends on what we assume about the variance or the correlation
structure of the errors. Clustering changes only the estimator of V̂(β̂).
Assumptions A3 (homoskedasticity) and A4 (no serial correlation) govern
efficiency and inference, not the point estimate, provided A1 and A2 hold.

**(c)** **False.** The statement confuses "the estimate did not move" with "we
learned nothing". What changed is the precision, and precision is what licenses
the inference. Under the robust standard error we would reject the null of no
effect at 5%; under the clustered one we cannot. Clustering is the credible
choice here: the treatment is an absorbing dummy, the outcome is highly
persistent within a state, and the panel runs 33 years. That is precisely the
Bertrand, Duflo and Mullainathan (2004) setting in which conventional standard
errors are badly understated because observations within a state carry far less
independent information than their count suggests. So we learned something
substantial, namely that the apparent statistical significance was an artefact
of assuming A4.
            """
        )

    with st.expander(
            "**Question 2 [14 points] — Could an omitted variable explain it?**  "
            "The tool above compares a short regression that omits one control "
            "with a long regression that includes it."):
        st.markdown(
            """
**(a) [4 points]** Write down the short and the long regression for a single
omitted control W. State the exact algebraic relationship between the two
treatment coefficients, and the two conditions under which omitting W leaves
the treatment coefficient unchanged.

**(b) [5 points]** Suppose women's labour-market opportunities improved faster
in the states that reformed earlier, and that better opportunities reduce
female suicide. Sign each component and sign the resulting change in the
short-regression coefficient. Does the short regression overstate or understate
the protective effect of unilateral divorce?

**(c) [5 points]** True, False or Uncertain, with a brief explanation.
*"No observed control moves the coefficient by more than 0.55 percentage
points, against an estimate of −5.6%. Omitted variable bias is therefore not a
problem here."*

---

#### Answers

**(a)** With state and year fixed effects throughout,

- short: y = β_s·D + Xθ + u
- long: y = β_L·D + Xθ + γ·W + ε
- auxiliary: W = δ·D + Xπ + v

By the Frisch–Waugh–Lovell theorem, **β_s = β_L + γδ**, exactly. The identity
holds in our output to about 1e-14, which is a check on the arithmetic rather
than a finding. Omitting W leaves the treatment coefficient unchanged if
**γ = 0** (W does not predict suicide conditional on the rest of the model)
**or** **δ = 0** (W is not systematically related to reform status). Both
channels must be open for the omission to matter.

**(b)** Better opportunities reduce suicide, so **γ < 0**. Early-reforming
states have better opportunities, so **δ > 0**. Hence **γδ < 0**, and
β_s = β_L + γδ < β_L. The short regression is *more* negative than the long
one, so it **overstates** the protective effect: we would be crediting the law
for a decline actually produced by improving opportunities.

**(c)** **False**, or at best Uncertain. Four reasons:

1. The exercise covers only the fifteen controls that happen to be in this
   dataset. It is silent about anything unmeasured, and that is where the
   serious confounding worry lives.
2. It is one variable at a time. Several individually small omissions could
   move the coefficient together in a way that no single one does.
3. The components are imprecisely estimated. For the female-to-male employment
   ratio the implied change is +0.17 pp, with γ (p = 0.28) and δ (p = 0.35)
   both insignificant, so even its sign is not pinned down. Note that this is
   the *opposite* sign to the story in part (b): the data do not support the
   predicted direction, but they do not refute it either.
4. That ratio may itself respond to the divorce law. Conditioning on a
   post-treatment variable can introduce bias rather than remove it, so a small
   γδ is not automatically reassuring.

What the exercise does establish is narrower and still worth stating: the
observed proxies available to us do not account for much of the coefficient.
            """
        )

    with st.expander(
            "**Question 3 [16 points] — Is the specification right?**  "
            "Goodman-Bacon (2021) shows that a static TWFE coefficient under "
            "staggered adoption is a weighted average of all the 2×2 "
            "difference-in-differences comparisons in the panel."):
        st.markdown(
            """
On our data the four blocks are:

| Comparison | Weight | Estimate |
|---|---|---|
| Later vs Always Treated | 41.1% | −12.7% |
| Later vs Earlier Treated | 25.4% | +6.2% |
| Treated vs Untreated | 22.8% | −9.6% |
| Earlier vs Later Treated | 10.6% | +2.3% |

**(a) [5 points]** Which of these are problematic comparisons, and why? Given
that the clean blocks average −5.8% and the contaminated blocks average −5.5%,
what can and cannot be concluded from the decomposition?

**(b) [6 points]** The same data give three answers: −5.6% (static TWFE, all 51
jurisdictions), −0.6% (static TWFE dropping the nine already unilateral in
1964) and −19.4% (Callaway–Sant'Anna on those same 42, never-treated controls).
Reconcile them. Which, if any, would you report as *the* causal effect?

**(c) [5 points]** A friend who knows some econometrics says: *"You have panel
data, so you should have estimated this by Random Effects. It is the efficient
estimator when its assumptions are satisfied."* Do you agree?

---

#### Answers

**(a)** A 2×2 comparison is problematic when the control group is itself already
treated and still responding, because then the "control" trend contains part of
the treatment effect. *Later vs Always Treated* (41.1%) uses the nine states
that were already unilateral before 1964, which are decades into their own
treatment. *Later vs Earlier Treated* (25.4%) uses states that reformed earlier.
Both are contaminated, so only 33.5% of the identifying weight comes from clean
comparisons.

The second part is the part most answers would get wrong. The clean blocks
average −5.8% and the contaminated blocks −5.5%, a difference of 0.3 pp. The two
contaminated blocks also have opposite signs (−12.7% and +6.2%), which is why
their average lands so close to the clean one. So on *this* data the
decomposition demonstrates a **weighting** problem: the headline leans two
thirds of its weight on comparisons that are not guaranteed to be valid. It does
**not** demonstrate a bias of a known direction or size. Claiming that
contamination is what makes TWFE too small would be reading more into the
decomposition than it supports.

**(b)** The three differ in three ways simultaneously, which is why no single
one of them is "the correction" to the others.

- **−5.6%** uses all 51 jurisdictions with one post-reform dummy. It averages
  over the entire post-period and, per (a), puts 41% of its weight on
  always-treated controls.
- **−0.6%** is the same specification on 42 states. The size of the change shows
  how much of the full-sample number depended on states with no observable
  pre-reform period. It still compresses the whole post-period into one number
  and still lets earlier reformers serve as controls for later ones.
- **−19.4%** uses those same 42 states but only the five never-treated as
  controls, estimates a separate effect for each cohort and horizon, and
  aggregates with non-negative weights. Because the estimated effects grow at
  longer horizons, respecting that path yields a much larger average than
  flattening it into a single coefficient.

Which to report: none of them alone. The defensible claim is that the sign is
negative across most specifications while the magnitude is not identified to
within anything useful, and that the honest presentation is the full set with
each specification's assumptions stated. Reporting −19.4% as the causal effect
would over-claim: it rests on five control states, several cohorts containing
one or two states, and a joint pre-trend test that cannot be computed on this
sample.

**(c)** No. This is the standard fixed-effects versus random-effects trade-off.
Random Effects is indeed more efficient, but only when the unobserved state
effect α_i is uncorrelated with the regressors. Here α_i absorbs everything
time-invariant about a state that bears on suicide: demographics, religiosity,
firearm prevalence, climate, reporting and certification practice. Unilateral
divorce was not randomly assigned across states, and the political and cultural
characteristics that led a state to reform early are plausibly related to its
baseline suicide rate. So E(α_i | D_it) ≠ 0, and the Random Effects estimator
would be inconsistent. Fixed effects sacrifices efficiency to buy consistency,
which is the right trade when the identifying variation is within-state over
time, as it is here. A Hausman test is the formal comparison, and in a setting
like this one would expect it to reject Random Effects. It is also worth saying
that an efficiency argument carries little weight when the credibility of the
point estimate, not its variance, is what is in doubt.
            """
        )


# ============================================================================
# THE STORY THE DATA TELLS US
# ============================================================================
if page == STORY:
    st.title("The story the data tells us")
    st.markdown(
        """
Three things in the data point the same way, and a fourth warns us not to get
carried away. Taken together they are why we believe the direction of the
result even though we do not believe the precision.
        """
    )

    # ---- 1. the shape of the effect ---------------------------------------
    s1, s2 = st.columns([0.8, 0.2])
    s1.header("1. The effect arrives slowly")
    t_sex = "Female"
    tbl, (avg, avg_se) = dynamic(t_sex, True)
    with s2:
        st.write("")
        show_all = pd.DataFrame({
            "Years since reform": tbl["horizon"],
            "Our estimate": [fmt(v, s) for v, s in zip(tbl["estimate"], tbl["se"])],
            "Paper, Table I (2f)": [fmt(v, s) for v, s in
                                    zip(A.PAPER_2F, A.PAPER_2F_SE)]})
        numbers("Female suicide by years since reform", show_all,
                "Percentage change relative to the mean rate. "
                "Heteroskedasticity-robust standard errors in parentheses.")

    st.markdown(
        """
The estimated decline is small around the reform date and becomes more
negative at longer horizons. This delayed pattern is **consistent with** the
paper's bargaining mechanism, because changes inside continuing marriages may
take time to emerge. It does not identify that mechanism by itself: other
time-varying factors could also generate a gradual pattern.
        """
    )

    e1, e2 = st.columns([1, 3])
    with e1:
        esex = st.multiselect("Show", ["Female", "Male"],
                              default=["Female", "Male"], key="esex")
        ectl = st.toggle("Include controls", value=True, key="ectl")
        st.caption(
            "The series is centred so the pre-reform points average zero, "
            "following the authors. Re-centering fixes only the average level "
            "of the pre-period; it does not flatten the pattern across the lead "
            "coefficients. Shading is ±1 standard error, not a 95% confidence interval."
        )
    fig_es = go.Figure()
    for s, col in [("Female", BLUE), ("Male", RED)]:
        if s not in esex:
            continue
        df = events(s, ectl)
        fig_es.add_trace(go.Scatter(
            x=list(df["k"]) + list(df["k"])[::-1],
            y=list(df["estimate"] + df["se"]) + list(df["estimate"] - df["se"])[::-1],
            fill="toself", fillcolor=col, opacity=0.15, line=dict(width=0),
            hoverinfo="skip", showlegend=False))
        fig_es.add_trace(go.Scatter(
            x=df["k"], y=df["estimate"], name=s, mode="lines+markers",
            line=dict(color=col, width=2),
            hovertemplate="%{x:+.0f} years: %{y:.1f}%<extra>" + s + "</extra>"))
    fig_es.add_hline(y=0, line_color="#999", line_width=1)
    fig_es.add_vline(x=0, line_dash="dot", line_color="#999", line_width=1)
    fig_es.update_layout(height=430, margin=dict(l=0, r=0, t=10, b=0),
                         xaxis_title="Years since (until) the law changed",
                         yaxis_title="% change in suicide rate",
                         yaxis_ticksuffix="%", hovermode="x unified",
                         legend=dict(orientation="h", y=1.1))
    with e2:
        st.plotly_chart(fig_es, width="stretch")

    lt = lead("Female")
    st.caption(
        f"Joint test that every pre-reform coefficient is zero: F = {lt['stat']:.2f}, "
        f"p = {lt['pvalue']:.2f}. In plain terms, the data give no sign that "
        "suicide was already moving before the law changed. The paper claims "
        "this in its text without reporting a number; this is the number."
    )

    st.divider()

    # ---- 2. who it happens to ---------------------------------------------
    a1, a2 = st.columns([0.8, 0.2])
    a1.header("2. It happens to the women who could actually divorce")
    age_df, agg = ages()
    with a2:
        st.write("")
        numbers("Contribution by age group",
                age_df.rename(columns={"age": "Age group",
                                       "contribution": "Contribution (pp)",
                                       "se": "SE"}).round(2),
                f"Scaled by population share, so the pieces sum to the "
                f"aggregate effect of {agg:.2f} pp. The shortfall is suicides "
                "with no age recorded.")

    st.markdown(
        """
Each age group's effect is scaled by its share of the population, so the bars
add up to the overall effect. Children and the very old contribute essentially
nothing, under-10s and the over-85s come out very slightly positive. Women
aged 35 to 74 account for 73% of the whole decline, and the single largest
group is 45 to 54, which alone is a quarter of it. These are the ages at which
marriage and divorce are live decisions. If the law were picking up some
general improvement in state conditions, there is no reason it should sort
itself by age this way.
        """
    )

    fig_age = go.Figure(go.Bar(
        x=age_df["contribution"], y=age_df["age"], orientation="h",
        marker_color=[BLUE if v < -0.6 else ("#5D8AA8" if v < -0.1 else GREY)
                      for v in age_df["contribution"]],
        hovertemplate="%{y}: %{x:.2f} pp<extra></extra>"))
    fig_age.update_layout(
        height=430, margin=dict(l=0, r=0, t=10, b=0),
        xaxis_title="Contribution to the overall % change",
        yaxis=dict(autorange="reversed"), plot_bgcolor="white",
        xaxis=dict(gridcolor="#EEE", zerolinecolor="#999"))
    st.plotly_chart(fig_age, width="stretch")
    st.caption(neg(
        f"Bars sum to {age_df['contribution'].sum():.2f} pp against an aggregate "
        f"of {agg:.2f} pp; the gap is suicides with no age recorded."))

    st.divider()

    # ---- 3. placebos -------------------------------------------------------
    p1, p2 = st.columns([0.8, 0.2])
    p1.header("3. It does not move things it should not move")
    pl = placebo_table()
    with p2:
        st.write("")
        numbers("Other crimes", pl.rename(columns={
            "outcome": "Crime", "estimate": "Effect (%)", "se": "SE",
            "pvalue": "p"}).round(3))

    st.markdown(
        "If the design were picking up something general about reforming states "
        "rather than the divorce law itself, it should show up in crimes that "
        "have nothing to do with marriage. Mostly it does not."
    )
    fig_pl = go.Figure(go.Bar(
        x=pl["outcome"], y=pl["estimate"],
        error_y=dict(type="data", array=pl["se"], color="#888", thickness=1),
        marker_color=[RED if p < 0.05 else GREY for p in pl["pvalue"]],
        hovertemplate="%{x}: %{y:.1f}%<extra></extra>"))
    fig_pl.add_hline(y=0, line_color="#999", line_width=1)
    fig_pl.update_layout(height=360, margin=dict(l=0, r=0, t=10, b=0),
                         yaxis_title="% change", yaxis_ticksuffix="%",
                         plot_bgcolor="white",
                         yaxis=dict(gridcolor="#EEE", zerolinecolor="#999"))
    st.plotly_chart(fig_pl, width="stretch")
    st.caption(
        "Five of six are small and indistinguishable from zero. Auto theft is "
        "not, and we have no story for why unilateral divorce would reduce car "
        "theft by 8%. We report it rather than quietly dropping it."
    )

    st.divider()

    # ---- 4. the warning ----------------------------------------------------
    st.header("4. But the precision was never there")
    st.markdown(
        """
Three supportive findings do not add up to a precise one. The treatment is a
switch that stays on, the outcome is persistent, and the panel runs 33 years,
exactly the setting in which conventional standard errors understate
uncertainty. Once that is corrected the estimate is unchanged and the
significance is gone.

The cautious summary is that many of our main specifications remain negative,
but both magnitude and statistical significance are sensitive to specification.
Some sample choices can even change the sign. Our Extension shows where that
sensitivity comes from.
        """
    )


# ============================================================================
# OUR EXTENSION
# ============================================================================
if page == EXT:
    st.title("Our extension")
    st.markdown(
        """
The paper estimates one number for "being in a unilateral-divorce regime". When
states adopt at different times, that single number is not what it looks like.
We took the same data and asked what it is actually made of.
        """
    )

    # ---- bacon -------------------------------------------------------------
    b1, b2 = st.columns([0.8, 0.2])
    b1.header("What the headline number is actually made of")
    bac = pd.DataFrame(PRE["bacon"]["rows"])
    with b2:
        st.write("")
        numbers("Goodman–Bacon decomposition", bac.rename(columns={
            "type": "Comparison", "clean": "Clean?", "weight": "Weight",
            "estimate": "Estimate"}).round(4),
            f"Weights sum to {PRE['bacon']['weight_sum']:.4f} and their weighted "
            f"average reproduces the headline coefficient "
            f"({PRE['bacon']['weighted_avg']:.5f}) exactly.")

    st.markdown(
        """
When states reform in different years, a single "average effect" is not one
comparison at all. It is a blend of many smaller before-and-after comparisons
between pairs of states, and some of those pairs are much better than others.

Goodman-Bacon showed this formally: a two-way fixed-effects coefficient (one
number for "being in a unilateral-divorce regime", with every state and every
year allowed its own baseline) on staggered data is a weighted average of the
2×2 difference-in-differences comparisons in the panel. Some are clean comparisons using untreated controls. Others use a state
that reformed *earlier* as the control, which can be problematic when treatment
effects change over time.
        """
    )

    bac_plot = bac.sort_values("weight", ascending=True)
    fig_b = go.Figure(go.Bar(
        x=bac_plot["weight"] * 100, y=bac_plot["type"], orientation="h",
        marker_color=[GREEN if c else AMBER for c in bac_plot["clean"]],
        customdata=bac_plot["estimate"],
        hovertemplate="%{y}<br>%{x:.1f}% of the weight<br>"
                      "estimate %{customdata:.3f}<extra></extra>"))
    fig_b.update_layout(height=320, margin=dict(l=0, r=0, t=10, b=0),
                        xaxis_title="Share of the identifying variation (%)",
                        plot_bgcolor="white", xaxis=dict(gridcolor="#EEE"))
    st.plotly_chart(fig_b, width="stretch")
    st.caption(
        f"Green is clean, amber is contaminated. Only "
        f"{100*PRE['bacon']['clean_share']:.1f}% of the headline number's weight comes "
        f"from clean comparisons. The single largest block, "
        f"{100*[r for r in PRE['bacon']['rows'] if r['type'].startswith('Later vs Always')][0]['weight']:.1f}%, "
        "compares later reformers against the nine states that were already "
        "unilateral in 1964."
    )

    st.divider()

    # ---- live panel --------------------------------------------------------
    st.header("Break it yourself")
    st.markdown(
        "Everything here re-runs the regression as you change it. The point is "
        "that the headline moves a long way on choices that sound technical."
    )

    panel = A.load_panel()
    always = sorted(panel.loc[panel["always"] == 1, "st"].unique())
    never = sorted(panel.loc[panel["never"] == 1, "st"].unique())
    all_states = sorted(panel["st"].unique())

    g1, g2 = st.columns([1, 2])
    with g1:
        preset = st.radio(
            "Which states",
            ["All 51", f"Drop the {len(always)} already unilateral in 1964",
             f"Drop the {len(never)} that never adopted", "Choose myself"],
            key="preset")
        if preset.startswith(f"Drop the {len(always)}"):
            chosen = [s for s in all_states if s not in always]
        elif preset.startswith(f"Drop the {len(never)}"):
            chosen = [s for s in all_states if s not in never]
        elif preset == "Choose myself":
            chosen = st.multiselect("States", all_states, default=all_states,
                                    key="states")
        else:
            chosen = list(all_states)

        block = st.radio("Controls", list(A.CONTROL_BLOCKS), key="block")
        clustered = st.toggle(
            "Allow for correlation within states", value=True, key="clu",
            help="Switching this off reproduces the paper's standard errors, "
                 "which assume a state's suicide rate is unrelated to its own "
                 "past.")
        window = st.slider("Sample period", 1964, 1996, (1964, 1996),
                           key="win",
                           help="The panel the paper uses runs 1964-1996.")

    ctl = A.CONTROL_BLOCKS[block]
    ctl_arg = True if ctl is None else tuple(ctl)
    with g2:
        if len(chosen) < 5 or window[1] - window[0] < 8:
            st.warning("Keep at least five states and about a decade of years, "
                       "below that there is not enough variation left to "
                       "estimate anything.")
        else:
            res = static(sex="Female", controls=ctl_arg, cluster=clustered,
                         states=tuple(chosen), years=window)
            sig = ("significant at 5%" if res["pvalue"] < 0.05
                   else "not significant at 5%")
            r1, r2, r3 = st.columns(3)
            stat(r1, "Effect on female suicide", neg(f"{res['coef']:.1f}%"),
                 f"standard error {res['se']:.1f}")
            stat(r2, "p-value", f"{res['pvalue']:.3f}", sig)
            stat(r3, "Sample", f"{res['n_states']} states",
                 f"{res['n']:,} observations, {window[0]}–{window[1]}")
            st.markdown(
                f"""
**Three things worth trying.**

1. **All 51, controls off, correlation on.** About −5.6%, our full-sample
   version of the paper's main regression, and already not significant once
   errors are clustered.
2. **Drop the {len(always)} states already unilateral in 1964.** The same static
   specification moves to about −0.6%, showing strong sensitivity to states with
   no observable pre-reform period.
3. **Move the start of the sample forward to 1975.** The estimate turns
   *positive*. Lose the early years and you lose the pre-reform period for the
   states that reformed first, and the comparison stops meaning anything.
                """
            )

    st.divider()

    # ---- callaway-sant'anna ------------------------------------------------
    cs = REPORT["cs_never_treated"]
    c1_, c2_ = st.columns([0.8, 0.2])
    c1_.header("A method that avoids the problem")
    dyn = pd.DataFrame(PRE["cs"]["dynamic"])
    dyn["att"] = pd.to_numeric(dyn["att"], errors="coerce")
    dyn["se"] = pd.to_numeric(dyn["se"], errors="coerce").fillna(0.0)
    dyn = dyn.dropna(subset=["att"]).sort_values("e")
    with c2_:
        st.write("")
        numbers("Callaway–Sant'Anna by horizon",
                dyn[(dyn["e"] >= -10) & (dyn["e"] <= 20)].rename(columns={
                    "e": "Years since reform", "att": "Effect (%)",
                    "se": "SE"}).round(2),
                f"{PRE['cs']['n_states']} states with an observed pre-period, "
                f"{PRE['cs']['n_never']} never-treated controls. Joint pre-trend "
                f"test: {PRE['cs']['pretest']}.")

    st.markdown(
        f"""
Callaway and Sant'Anna's estimator avoids using already-treated states as
controls. It estimates a separate effect for each group of states
that reformed in the same year, at each number of years since their reform, and
then averages those with weights that can never be negative.

On the same {PRE['cs']['n_states']} states where the static TWFE specification
gives −0.6%, the never-treated Callaway–Sant'Anna specification gives
**{cs['att']}%** (se {cs['se']}). This large difference shows that the result is
highly sensitive to the estimator and aggregation method. It does **not** by
itself establish the direction of TWFE bias or prove that {cs['att']}% is the
true causal effect.
        """
    )

    d = dyn[(dyn["e"] >= -10) & (dyn["e"] <= 20)]
    fig_cs = go.Figure()
    fig_cs.add_trace(go.Scatter(
        x=list(d["e"]) + list(d["e"])[::-1],
        y=list(d["att"] + d["se"]) + list(d["att"] - d["se"])[::-1],
        fill="toself", fillcolor=GREEN, opacity=0.15, line=dict(width=0),
        hoverinfo="skip", showlegend=False))
    fig_cs.add_trace(go.Scatter(
        x=d["e"], y=d["att"], mode="lines+markers",
        line=dict(color=GREEN, width=2),
        hovertemplate="%{x:+.0f} years: %{y:.1f}%<extra></extra>"))
    fig_cs.add_hline(y=0, line_color="#999", line_width=1)
    fig_cs.add_vline(x=0, line_dash="dot", line_color="#999", line_width=1)
    fig_cs.update_layout(height=420, margin=dict(l=0, r=0, t=10, b=0),
                         xaxis_title="Years since the law changed",
                         yaxis_title="% change in female suicide rate",
                         yaxis_ticksuffix="%", showlegend=False)
    st.plotly_chart(fig_cs, width="stretch")
    st.caption(
        "The estimated effects become substantially more negative at longer "
        "treatment horizons, although not monotonically. A single static "
        "coefficient therefore compresses meaningful treatment-effect dynamics. "
        "Shading is ±1 standard error."
    )

    st.subheader("What we would say about it")
    st.markdown(
        """
The extension uses the same underlying data source, which limits differences
coming from data construction. But it does **not** isolate only the estimator:
Callaway–Sant'Anna also changes the usable sample, comparison groups and
aggregation rule. The Bacon decomposition provides an internal check because
the weights sum to one and reproduce the static TWFE coefficient to five
decimals.

The limitations are real. The nine always-treated states have to be dropped, so
the comparison is not fully like-for-like. Only five never-treated states
remain as controls, the joint pre-trend test cannot be computed on this sample,
and several cohorts contain only one or two states. We therefore treat −19.4%
as evidence of strong estimator and aggregation sensitivity, not as a precise
or uniquely correct causal effect.
        """
    )


# ============================================================================
# EXTRA
# ============================================================================
if page == EXTRA:
    st.title("Extra")
    st.caption("Things from the report that did not fit on the main page.")

    x1, x2 = st.columns([0.8, 0.2])
    x1.header("The other outcome: intimate homicide")
    hom = homicide_table()
    with x2:
        st.write("")
        numbers("Female homicide, Table III", pd.DataFrame({
            "Definition": hom["definition"],
            "No controls": [fmt(v, s) for v, s in
                            zip(hom["no_controls"], hom["no_controls_se"])],
            "With controls": [fmt(v, s) for v, s in
                              zip(hom["with_controls"], hom["with_controls_se"])],
            "Non-intimate placebo": [fmt(v, s) for v, s in
                                     zip(hom["placebo"], hom["placebo_se"])]}),
            "1968–1994, excluding Illinois (Chicago stopped reporting) and DC.")

    st.markdown(
        """
The paper also looks at women murdered by their partners. We reproduce its
Table III: declines of about 10% for killings by a spouse and 7–9% for the
wider definitions, with standard errors large enough that only the narrowest
definition is close to conventional significance. The non-intimate placebo in
the third bar is smaller in every case, which is the right pattern.

We are still less convinced by these results than by the suicide ones. The
decline in the data appears to begin *before* the law changes, which is the
opposite of what a causal story needs. And police classification of a killing
as spousal may itself have shifted as family law changed, a measurement
problem no amount of controls will fix.
        """
    )
    hdf = pd.DataFrame({
        "Definition": hom["definition"],
        "No controls": hom["no_controls"],
        "With controls": hom["with_controls"],
        "Non-intimate placebo": hom["placebo"]}).set_index("Definition")
    fig_h = go.Figure()
    for col, c in zip(hdf.columns, [BLUE, "#2E86C1", GREY]):
        fig_h.add_trace(go.Bar(x=hdf.index, y=hdf[col], name=col, marker_color=c))
    fig_h.add_hline(y=0, line_color="#999", line_width=1)
    fig_h.update_layout(height=380, barmode="group", plot_bgcolor="white",
                        margin=dict(l=0, r=0, t=10, b=0),
                        yaxis_title="% change", yaxis_ticksuffix="%",
                        yaxis=dict(gridcolor="#EEE", zerolinecolor="#999"),
                        legend=dict(orientation="h", y=1.12))
    st.plotly_chart(fig_h, width="stretch")

    st.divider()

    st.header("Every specification in one place")
    spec = pd.DataFrame([
        ("Static TWFE, HC1 robust SE", REPORT["twfe_robust"], "1,683", "51"),
        ("Static TWFE, clustered by state", REPORT["twfe_clustered"], "1,683", "51"),
        ("Static TWFE, dropping always-treated", REPORT["twfe_drop_always"], "1,386", "42"),
        ("TWFE, alternative law coding", REPORT["twfe_lfdivlaw"], "1,683", "51"),
        ("Callaway–Sant'Anna, never-treated", REPORT["cs_never_treated"], "1,386", "42"),
        ("Callaway–Sant'Anna, not-yet-treated", REPORT["cs_not_yet_treated"], "1,386", "42"),
    ], columns=["Specification", "_v", "N", "States"])
    spec["Effect"] = [neg(f"{float(v['att']):.1f}% ({float(v['se']):.1f})")
                      for v in spec["_v"]]
    st.dataframe(spec[["Specification", "Effect", "N", "States"]],
                 hide_index=True, width="stretch")
    st.caption(
        f"A wild cluster bootstrap (a resampling check that does not lean on "
        f"having a large number of states) on the first row gives p = "
        f"{PRE['wild_bootstrap_p']:.3f}, agreeing with the clustered result. "
        "TWFE is the two-way fixed-effects regression explained on Our "
        "Extension: one average effect, with every state and every year given "
        "its own baseline. HC1 is the usual robust standard error, which "
        "assumes a state's rate is unrelated to its own past. The samples "
        "differ across rows, so these are not all like-for-like: compare "
        "Callaway–Sant'Anna with the 42-state TWFE row, not with the first."
    )

    st.divider()

    st.header("What we could not do")
    st.markdown(
        """
**Domestic violence (the paper's Table II).** The authors use the 1976 and 1985
National Family Violence Surveys, which are not part of the state panel we
have. Nothing in our replication speaks to their finding that domestic violence
fell by about a third.

**Two columns of Table I.** The published article reports only the first two
specifications for each sex. The weighted and state-trend versions we show
exist only in the 2003 working paper, which the article itself points readers
to for the additional specification tests.

**The effective abortion rate.** The homicide regressions in the paper use
Donohue and Levitt's constructed measure; our data file carries a plain
abortion rate. That is the one control we could not match exactly, and it is
the likely source of the small gaps in the controlled homicide column.
        """
    )

    st.divider()
    st.header("Where the numbers come from")
    st.markdown(
        f"""
The panel is the authors' own: 51 jurisdictions, 1964–1996, 1,683 observations
per sex. Suicide counts come from death certificates (NCHS) and homicide counts
from the FBI's Supplementary Homicide Reports, both converted to rates per
million of the relevant sex. Adoption dates follow Friedberg (1998), as in the
paper.

Everything on this site is recomputed from that file. The regressions run in
Python when you load the page; Callaway–Sant'Anna and Goodman–Bacon were
computed once in R with the `did` and `bacondecomp` packages, the same
implementations our report used, and stored, because the bootstrap takes about
twenty seconds.

Our dependent variable was checked against the authors' own pre-built series in
the data file: the two agree to about 1e-04, so any remaining gap against the
published table is not coming from how we built the outcome.
        """
    )


# ============================================================================
# LINKS
# ============================================================================
if page == LINKS:
    st.title("Links")

    st.header("The paper we replicated")
    st.markdown(
        """
- **Stevenson, B. & Wolfers, J. (2006).** Bargaining in the Shadow of the Law:
  Divorce Laws and Family Distress. *Quarterly Journal of Economics* 121(1),
  267–288. [doi.org/10.1093/qje/121.1.267](https://doi.org/10.1093/qje/121.1.267)
- **Stevenson, B. & Wolfers, J. (2003).** The same paper as NBER Working Paper
  No. 10175. [doi.org/10.3386/w10175](https://doi.org/10.3386/w10175) — the
  published article points readers here for the specification tests it does not
  tabulate, and two of the columns we show come from this version.
        """
    )

    st.header("Methods we used")
    st.markdown(
        """
- **Goodman-Bacon, A. (2021).** Difference-in-differences with variation in
  treatment timing. *Journal of Econometrics* 225(2), 254–277.
  [doi.org/10.1016/j.jeconom.2021.03.014](https://doi.org/10.1016/j.jeconom.2021.03.014)
- **Callaway, B. & Sant'Anna, P. H. C. (2021).** Difference-in-differences with
  multiple time periods. *Journal of Econometrics* 225(2), 200–230.
  [doi.org/10.1016/j.jeconom.2020.12.001](https://doi.org/10.1016/j.jeconom.2020.12.001)
- **Sun, L. & Abraham, S. (2021).** Estimating dynamic treatment effects in
  event studies with heterogeneous treatment effects. *Journal of Econometrics*
  225(2), 175–199.
  [doi.org/10.1016/j.jeconom.2020.09.006](https://doi.org/10.1016/j.jeconom.2020.09.006)
        """
    )

    st.header("Background")
    st.markdown(
        """
- **Bertrand, M., Duflo, E. & Mullainathan, S. (2004).** How much should we
  trust differences-in-differences estimates? *Quarterly Journal of Economics*
  119(1), 249–275.
  [doi.org/10.1162/003355304772839588](https://doi.org/10.1162/003355304772839588)
- **Friedberg, L. (1998).** Did unilateral divorce raise divorce rates?
  Evidence from panel data. *American Economic Review* 88(3), 608–627. — the
  source of the reform dates used throughout.
        """
    )

    st.header("Our code")
    st.markdown(
        f"""
- **Problem Set 3 — the replication package.** The R script, the data and the
  figures behind the report.
  [Problem Set 3 on GitHub]({REPO}/tree/main/{quote(PS3_DIR)})
- **Problem Set 4 — this website.** The Python port of the regressions, the
  Streamlit page, the bundled map and the precomputed estimates.
  [Problem Set 4 on GitHub]({REPO}/tree/main/{quote(PS4_DIR)})
- The whole repository: [github.com/JostienUZH/divorce-laws-replication]({REPO})
        """
    )


