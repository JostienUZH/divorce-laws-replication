"""
Estimation layer for the Stevenson & Wolfers (2006) replication website.

This is the Python translation of the regressions in our PS3 R script. It holds
no Streamlit code on purpose: the website imports it, but you can also run this
file on its own to check the numbers (see the bottom).

Everything here is fast enough to re-run while someone is clicking: a TWFE
regression on 1,683 rows takes a few milliseconds. The slow parts of the paper
(Callaway-Sant'Anna, Goodman-Bacon) are NOT in here. They get precomputed once
and read from JSON, because the CS bootstrap takes about twenty seconds.

Verified against the R output: static robust -5.60 (2.23), clustered -5.60
(4.26), dropping always-treated -0.63 (5.07), 20-year averages -9.22 and -7.55.
Run `python analysis.py` to re-check.
"""

from functools import lru_cache
from pathlib import Path
import sys
import warnings


def _missing_package_message(name, executable, vinfo):
    """Build the help text shown when a dependency is missing.

    Split out so it can be tested without actually breaking the imports.
    A pre-release Python needs different advice: the scientific packages do
    not ship installers for alpha/beta builds, so pip would try to compile
    them from source and fail.
    """
    pre = vinfo.releaselevel != "final"
    ver = f"{vinfo.major}.{vinfo.minor}.{vinfo.micro}"
    if pre:
        ver += f" ({vinfo.releaselevel}{vinfo.serial})"
    out = [f"\nMissing package: {name}\n",
           f"Running under Python {ver}:", f"    {executable}\n"]
    if pre:
        out += [
            "This is a PRE-RELEASE build of Python. numpy, pandas and pyfixest",
            "do not publish installers for pre-release versions, so installing",
            "into it would try to compile from source and fail. Do not use it.",
            "",
            "Switch to a stable Python (3.12 or 3.13):",
            "  1. In PowerShell run   py -0   to list what you have installed.",
            "  2. If nothing stable appears, install 3.13 from python.org.",
            "  3. In VS Code press Ctrl+Shift+P, pick 'Python: Select",
            "     Interpreter', and choose the stable version.",
            "  4. Then install the packages:",
            "       py -3.13 -m pip install numpy pandas pyfixest",
            "",
            "If VS Code keeps choosing this interpreter, it is inheriting the",
            "setting from another project you have open. Use File > Open Folder",
            "on this script's own folder so it becomes its own workspace.",
        ]
    else:
        out += [
            "Install the dependencies into THIS interpreter by pasting the",
            "following into a terminal (keep the quotes, the path has spaces):",
            "",
            f'    "{executable}" -m pip install numpy pandas pyfixest',
            "",
            "If VS Code still reports the package missing afterwards it is using",
            "a different Python than the one above: Ctrl+Shift+P, then",
            "'Python: Select Interpreter', and pick the matching path.",
        ]
    return "\n".join(out)


try:
    import numpy as np
    import pandas as pd
    import pyfixest as pf
except ModuleNotFoundError as err:                      # noqa: BLE001
    sys.exit(_missing_package_message(err.name, sys.executable, sys.version_info))

DATA_FILE = "Stevenson_Wolfers_2006_divorce.csv"

# Suicide control set, same as W in the R script. The homicide set (WH) adds
# deathpenalty, abortionrate and prison_lag; not needed for the website.
CONTROLS = ["afdcmax", "lnpersinc", "stateur", "femep",
            "sa14t19", "sa20t29", "sa30t39", "sa40t49", "sa50t59",
            "sa60t69", "sa70t79", "sa80t89", "sa90pl",
            "shwhite", "shblack"]

# Named subsets, so the website can offer a few meaningful blocks instead of
# fifteen checkboxes. Worth knowing before you build a UI around these: the
# nine age shares move the estimate by 0.00pp when dropped, and the whole set
# only shifts it from -5.60 to -4.52. The economic block does nearly all of it.
CONTROL_BLOCKS = {
    "None": [],
    "Economic only": ["afdcmax", "lnpersinc", "stateur", "femep"],
    "All controls": None,          # None means "every control in CONTROLS"
}

# Event-time bins. Lags are the post-reform effects, leads the pre-reform
# placebo checks. k in {-2, -1} is the omitted reference category.
LAG_BINS = [("lag0", 0, 0), ("lag1_2", 1, 2), ("lag3_4", 3, 4), ("lag5_6", 5, 6),
            ("lag7_8", 7, 8), ("lag9_10", 9, 10), ("lag11_12", 11, 12),
            ("lag13_14", 13, 14), ("lag15_16", 15, 16), ("lag17_18", 17, 18),
            ("lag19pl", 19, 999)]
LEAD_BINS = [("lead9pl", -999, -9), ("lead7_8", -8, -7),
             ("lead5_6", -6, -5), ("lead3_4", -4, -3)]

LAGS = [n for n, _, _ in LAG_BINS]
LEADS = [n for n, _, _ in LEAD_BINS]

# Row labels and x positions, matching Table 1 and Figure 1 of the report.
ROW_LABELS = ["Year of reform", "1-2 years", "3-4 years", "5-6 years",
              "7-8 years", "9-10 years", "11-12 years", "13-14 years",
              "15-16 years", "17-18 years", ">=19 years"]
X_POS = {"lead9pl": -10, "lead7_8": -7.5, "lead5_6": -5.5, "lead3_4": -3.5,
         "lag0": 0, "lag1_2": 1.5, "lag3_4": 3.5, "lag5_6": 5.5, "lag7_8": 7.5,
         "lag9_10": 9.5, "lag11_12": 11.5, "lag13_14": 13.5, "lag15_16": 15.5,
         "lag17_18": 17.5, "lag19pl": 20}

# The paper reports a 20-year average with half weight on the end bins, because
# those cover one year each while the middle bins cover two.
AVG_WEIGHTS = np.array([1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1]) / 20

# Published values, for the comparison table on the website.
PAPER_2F = [1.3, -1.4, -1.1, -2.0, -6.6, -8.5, -10.2, -11.1, -11.7, -13.9, -16.4]
PAPER_2F_SE = [3.4, 3.5, 3.1, 2.9, 3.0, 3.0, 3.2, 3.1, 3.6, 3.6, 3.3]
PAPER_2F_AVG = (-8.3, 2.3)


def _find_data(name: str = DATA_FILE) -> Path:
    """Same idea as csv_path() in the R script: look in the obvious places so
    nobody has to edit a path.

    Checked in order: next to this file, a data/ subfolder, one level up, and
    any single subfolder of the parent (which is what finds the csv when it is
    still sitting in the Problem Set 3 replication package next door).
    """
    here = Path(__file__).resolve().parent
    candidates = [here / name, here / "data" / name,
                  here.parent / name, here.parent / "data" / name,
                  Path.cwd() / name]
    candidates += sorted(here.parent.glob(f"*/{name}"))
    candidates += sorted(here.parent.glob(f"*/data/{name}"))
    for p in candidates:
        if p.exists():
            return p
    looked = "\n  ".join(str(p) for p in candidates)
    raise FileNotFoundError(
        f"Could not find {name}. Looked in:\n  {looked}\n"
        "Put a copy of the csv next to this script. Streamlit Cloud only sees "
        "files inside the repo folder, so it needs to live there anyway."
    )


@lru_cache(maxsize=1)
def load_panel() -> pd.DataFrame:
    """Build the state-year-sex panel. Cached, so the website pays this cost once.

    Variable construction follows the R script exactly: the suicide rate is
    scaled by its own unweighted mean within sex, which is what lets every
    coefficient be read as a percentage change.
    """
    d = pd.read_csv(_find_data(), low_memory=False)
    assert len(d) == 3366 and d["st"].nunique() == 51, "unexpected panel shape"

    divyear = pd.to_numeric(d["divyear"], errors="coerce")
    rate = 1e6 * d["suicide"] / d["stpopgender"]
    never = (divyear > 1996).astype(int)
    k = np.where(never == 1, np.nan, d["year"] - divyear)

    new = {
        "divyear": divyear,
        "sex_lab": d["sex"].map({1: "Male", 2: "Female"}),
        "rate": rate,
        "y": rate / rate.groupby(d["sex"]).transform("mean"),
        "always": (divyear < 1964).astype(int),   # 9 states, no pre-period
        "never": never,                           # 5 states, never adopt
        "k": k,
        "uni": ((~np.isnan(k)) & (k >= 0)).astype(int),
    }
    for name, lo, hi in LAG_BINS + LEAD_BINS:
        new[name] = ((~np.isnan(k)) & (k >= lo) & (k <= hi)).astype(int)

    # The file ships the authors' own coarser event-time dummies, one of which
    # is also called lag0. Drop any name we are about to define, so our binning
    # (two-year, as in Table I) is the one that gets used.
    d = d.drop(columns=[c for c in new if c in d.columns])
    return pd.concat([d, pd.DataFrame(new, index=d.index)], axis=1)


def subset(sex: str = "Female", drop_always: bool = False,
           drop_never: bool = False, states: list[str] | None = None,
           years: tuple[int, int] | None = None) -> pd.DataFrame:
    """Slice the panel. `states` overrides the two drop flags when given, so the
    website can hand us an arbitrary selection from a multiselect box, and
    `years` narrows the sample window for the period slider."""
    d = load_panel()
    d = d[d["sex_lab"] == sex]
    if years is not None:
        d = d[d["year"].between(years[0], years[1])]
    if states is not None:
        d = d[d["st"].isin(states)]
    else:
        if drop_always:
            d = d[d["always"] == 0]
        if drop_never:
            d = d[d["never"] == 0]
    return d.copy()


def _controls(controls) -> list[str]:
    """Accept True (all), False (none), or an explicit list of column names."""
    if controls is True:
        return list(CONTROLS)
    if not controls:
        return []
    unknown = [c for c in controls if c not in CONTROLS]
    if unknown:
        raise ValueError(f"not control variables: {unknown}")
    return list(controls)


def _fit(formula: str, data: pd.DataFrame, cluster: bool, weights: str | None):
    vcov = {"CRV1": "st"} if cluster else "hetero"
    with warnings.catch_warnings():
        # sa90pl is collinear once the other age shares are in; fixest drops it
        # too, so this matches the R results rather than diverging from them.
        warnings.simplefilter("ignore")
        return pf.feols(formula, data, vcov=vcov, weights=weights)


def static_effect(sex: str = "Female", controls: bool = False,
                  cluster: bool = False, weights: str | None = None,
                  **sub) -> dict:
    """One number: the average effect of currently being in a unilateral regime.

    This is the specification the extension table is built on, and the one the
    website re-runs when someone changes which states are included.
    """
    d = subset(sex=sex, **sub)
    use = _controls(controls)
    rhs = "uni" + ("+" + "+".join(use) if use else "")
    m = _fit(f"y ~ {rhs} | st + year", d, cluster, weights)
    return {"coef": 100 * m.coef()["uni"],
            "se": 100 * m.se()["uni"],
            "pvalue": float(m.pvalue()["uni"]),
            "n": int(len(d)),
            "n_states": int(d["st"].nunique())}


def _avg20(m) -> tuple[float, float]:
    """20-year weighted average of the lag coefficients, with its standard error
    from the full covariance matrix (not the sum of the individual ones)."""
    b = m.coef()[LAGS].to_numpy()
    names = list(m._coefnames)
    idx = [names.index(x) for x in LAGS]
    V = m._vcov[np.ix_(idx, idx)]
    return 100 * AVG_WEIGHTS @ b, 100 * float(np.sqrt(AVG_WEIGHTS @ V @ AVG_WEIGHTS))


def dynamic_table(sex: str = "Female", controls: bool = True,
                  cluster: bool = False, weights: str | None = None,
                  **sub) -> tuple[pd.DataFrame, tuple[float, float]]:
    """Table 1 of the report: the effect at each horizon, plus the 20-year average."""
    d = subset(sex=sex, **sub)
    rhs = "+".join(LAGS + _controls(controls))
    m = _fit(f"y ~ {rhs} | st + year", d, cluster, weights)
    out = pd.DataFrame({
        "horizon": ROW_LABELS,
        "estimate": [100 * m.coef()[n] for n in LAGS],
        "se": [100 * m.se()[n] for n in LAGS],
    })
    return out, _avg20(m)


def event_study(sex: str = "Female", controls: bool = True,
                cluster: bool = False, **sub) -> pd.DataFrame:
    """Figure 1: leads and lags together.

    The series is re-centred so the pre-reform coefficients average zero, which
    is what the 2003 working paper does. Note the consequence: the pre-period
    LEVEL is then flat by construction, so only the spread of the leads is
    informative. The joint lead test is the thing that speaks to pre-trends.
    """
    d = subset(sex=sex, **sub)
    terms = LEADS + LAGS
    rhs = "+".join(terms + _controls(controls))
    m = _fit(f"y ~ {rhs} | st + year", d, cluster, None)

    rows = [{"k": X_POS[n], "estimate": 100 * m.coef()[n], "se": 100 * m.se()[n]}
            for n in terms]
    rows.append({"k": -1.5, "estimate": 0.0, "se": 0.0})   # omitted category
    es = pd.DataFrame(rows).sort_values("k").reset_index(drop=True)
    es["estimate"] -= es.loc[es["k"] < 0, "estimate"].mean()
    return es


def lead_test(sex: str = "Female", cluster: bool = False, **sub) -> dict:
    """Joint test that all pre-reform coefficients are zero. The paper asserts
    this in the text without tabulating it; this is the number behind it."""
    d = subset(sex=sex, **sub)
    rhs = "+".join(LEADS + LAGS + CONTROLS)
    m = _fit(f"y ~ {rhs} | st + year", d, cluster, None)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        w = m.wald_test(R=np.array([[1.0 if c == L else 0.0 for c in m._coefnames]
                                    for L in LEADS]))
    # f_statistic and pvalue reproduce R's wald(m, keep = "^lead"): F = 0.22, p = 0.93
    return {"stat": float(w.f_statistic), "pvalue": float(w.pvalue)}


def ovb(variable: str, sex: str = "Female", **sub) -> dict:
    """Omitted-variable bias from leaving one control out, as in section 4.1.

    beta_short = beta_long + gamma * delta, where gamma is the variable's
    coefficient in the long regression and delta comes from regressing the
    variable on the treatment with the same fixed effects. Exact by FWL, so
    `identity_gap` below is a check on our own arithmetic, not a result.
    """
    d = subset(sex=sex, **sub)
    short = _fit("y ~ uni | st + year", d, True, None)
    long_ = _fit(f"y ~ uni + {variable} | st + year", d, True, None)
    aux = _fit(f"{variable} ~ uni | st + year", d, True, None)
    gamma, delta = long_.coef()[variable], aux.coef()["uni"]
    return {"variable": variable, "gamma": float(gamma), "delta": float(delta),
            "gamma_p": float(long_.pvalue()[variable]),
            "delta_p": float(aux.pvalue()["uni"]),
            "bias_pp": float(100 * gamma * delta),
            "short_pp": float(100 * short.coef()["uni"]),
            "long_pp": float(100 * long_.coef()["uni"]),
            "identity_gap": float(100 * (short.coef()["uni"]
                                         - long_.coef()["uni"] - gamma * delta))}


def ovb_table(sex: str = "Female") -> pd.DataFrame:
    """Every control at once, biggest implied bias first."""
    rows = [ovb(c, sex=sex) for c in CONTROLS]
    return (pd.DataFrame(rows)
            .reindex(columns=["variable", "gamma", "delta", "bias_pp"])
            .assign(abs_bias=lambda t: t["bias_pp"].abs())
            .sort_values("abs_bias", ascending=False)
            .drop(columns="abs_bias").reset_index(drop=True))


# Age groups. sXX counts suicides of women up to age XX-1; dividing by the
# TOTAL female population rather than the group's own is what makes the pieces
# add up to the aggregate effect (the paper does the same, its Figure I).
AGE_CODES = ["10", "15", "20", "25", "35", "45", "55", "65", "75", "85", "99"]
AGE_LABELS = ["Under 10", "10-14", "15-19", "20-24", "25-34", "35-44",
              "45-54", "55-64", "65-74", "75-84", "85 and over"]


def age_profile() -> tuple[pd.DataFrame, float]:
    """Contribution of each age group, and the aggregate they should sum to."""
    f = subset("Female")
    mbar = f["rate"].mean()
    rows = []
    for code, label in zip(AGE_CODES, AGE_LABELS):
        d = f.copy()
        d["y"] = (1e6 * d[f"s{code}"] / d["stpopgender"]) / mbar
        m = _fit("y ~ uni | st + year", d, False, None)
        rows.append({"age": label, "contribution": 100 * m.coef()["uni"],
                     "se": 100 * m.se()["uni"]})
    agg = 100 * _fit("y ~ uni | st + year", f, False, None).coef()["uni"]
    return pd.DataFrame(rows), float(agg)


PLACEBO_CRIMES = {"raperate": "Rape", "robberyrate": "Robbery",
                  "assaultrate": "Assault", "burglaryrate": "Burglary",
                  "larcenyrate": "Larceny", "autotheftrate": "Auto theft"}


def placebos() -> pd.DataFrame:
    """Other FBI index crimes. Unilateral divorce should not move these, so
    they are a check on whether the design is picking up something general."""
    d = load_panel()
    h = d[(d["year"].between(1968, 1994)) & (~d["st"].isin(["IL", "DC"]))
          & (d["sex"] == 2)].copy()
    rows = []
    for col, label in PLACEBO_CRIMES.items():
        h["y"] = h[col] / h[col].mean()
        m = _fit("y ~ uni | st + year", h, False, None)
        rows.append({"outcome": label, "estimate": 100 * m.coef()["uni"],
                     "se": 100 * m.se()["uni"],
                     "pvalue": float(m.pvalue()["uni"])})
    return pd.DataFrame(rows)


HOMICIDE_DEFS = {"spouse": "By a spouse", "family": "By a family member",
                 "known": "By someone known to her"}


def homicide() -> pd.DataFrame:
    """Table III: female intimate homicide, three victim-offender definitions.

    The placebo column uses fbimurd (the FBI total) minus the intimate count.
    It must not use `murder`, which is the NCHS series: spouse/family/known are
    FBI numbers and mixing the two sources breaks the comparison.
    """
    d = load_panel()
    h = d[(d["year"].between(1968, 1994)) & (~d["st"].isin(["IL", "DC"]))
          & (d["sex"] == 2)].copy()
    wh = CONTROLS + ["deathpenalty", "abortionrate", "prison_lag"]
    rows = []
    for col, label in HOMICIDE_DEFS.items():
        a = h.copy()
        a["y"] = (1e6 * a[col] / a["stpopgender"])
        a["y"] = a["y"] / a["y"].mean()
        b = h.copy()
        b["y"] = (1e6 * (b["fbimurd"] - b[col]) / b["stpopgender"])
        b["y"] = b["y"] / b["y"].mean()
        m1 = _fit("y ~ uni | st + year", a, False, None)
        m2 = _fit("y ~ uni+" + "+".join(wh) + " | st + year", a, False, None)
        m3 = _fit("y ~ uni+" + "+".join(wh) + " | st + year", b, False, None)
        rows.append({"definition": label,
                     "no_controls": 100 * m1.coef()["uni"],
                     "no_controls_se": 100 * m1.se()["uni"],
                     "with_controls": 100 * m2.coef()["uni"],
                     "with_controls_se": 100 * m2.se()["uni"],
                     "placebo": 100 * m3.coef()["uni"],
                     "placebo_se": 100 * m3.se()["uni"]})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    # Self-check against the R script's output. If any line here stops matching,
    # the port has drifted and the website would contradict the report.
    checks = [
        ("static, robust",        static_effect(),                      -5.60, 2.23),
        ("static, clustered",     static_effect(cluster=True),          -5.60, 4.26),
        ("drop always-treated",   static_effect(cluster=True,
                                                drop_always=True),      -0.63, 5.07),
    ]
    print(f"{'specification':24s} {'estimate':>18s}   {'expected':>14s}   ok")
    for name, got, exp_b, exp_s in checks:
        ok = abs(got["coef"] - exp_b) < 0.05 and abs(got["se"] - exp_s) < 0.05
        print(f"{name:24s} {got['coef']:8.2f} ({got['se']:5.2f})   "
              f"{exp_b:7.2f} ({exp_s:4.2f})   {'yes' if ok else 'NO'}")

    for label, kw, exp in [("20-yr avg, col (1f)", dict(controls=False), -9.22),
                           ("20-yr avg, col (2f)", dict(controls=True), -7.55)]:
        _, (est, se) = dynamic_table(**kw)
        print(f"{label:24s} {est:8.2f} ({se:5.2f})   {exp:7.2f}          "
              f"{'yes' if abs(est - exp) < 0.05 else 'NO'}")

    lt = lead_test()
    print(f"{'joint lead test':24s} F = {lt['stat']:.2f}, p = {lt['pvalue']:.3f}"
          f"{'':12s}{'yes' if lt['pvalue'] > 0.9 else 'check'}")
