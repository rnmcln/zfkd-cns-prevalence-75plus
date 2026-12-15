"""Five-year prevalence of malignant CNS tumours (ICD-10 C70-C72) at age 75+ in Germany, 2008-2023.

Reproduces every number, table and figure in the Short Report and its supplement.

Layout (relative to the folder containing this script's parent):
  inputs/zfkd_release_2026-10/raw_prev_1235_release_2026-10.txt      1-,2-,3-,5-year prevalence counts
  inputs/zfkd_release_2026-10/raw_incidence_counts_release_2026-10.txt
  inputs/zfkd_release_2026-10/raw_survival_absolute_release_2026-10.txt
  inputs/zfkd_release_2025-11/exportCSV/Krebsdaten.csv               previous release, 5-, 10-, 15-year prevalence
  inputs/eurostat/eurostat_demo_pjangroup_DE_2004_2025.csv           Eurostat demo_pjangroup, 1 January
Outputs: outputs/tables/*.csv, outputs/figures/*.png, outputs/key_numbers.json
Deterministic: no random numbers are used.
Run: python prevalence75_analysis.py
"""
import json, re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
IN = ROOT / "inputs"; Z = IN / "zfkd_release_2026-10"
OUT = ROOT / "outputs"; TAB = OUT / "tables"; FIG = OUT / "figures"
for d in (TAB, FIG): d.mkdir(parents=True, exist_ok=True)
SX = {"weiblich": "F", "männlich": "M"}
def num(x): return float(x.replace(".", "").replace(",", "."))
OLD = ["75-79", "80-84", "85+"]

# ------------------------------------------------------------------ inputs
def read_prevalence():
    rows = []
    for line in (Z / "raw_prev_1235_release_2026-10.txt").read_text(encoding="utf-8").splitlines()[2:]:
        m = re.match(r"^(.+?) (weiblich|männlich) (\d) (.+)$", line)
        vals = m[4].split(); assert len(vals) == 21
        for y, v in zip(range(2004, 2025), vals):
            rows.append(dict(age=m[1].replace(" und älter", "+").replace(" ", ""), sex=SX[m[2]],
                             window=int(m[3]), year=y, count=num(v)))
    return pd.DataFrame(rows)

def read_incidence():
    rows = []
    for line in (Z / "raw_incidence_counts_release_2026-10.txt").read_text(encoding="utf-8").splitlines()[2:]:
        m = re.match(r"^(.+?) (weiblich|männlich) (.+)$", line)
        vals = m[3].split(); assert len(vals) == 26
        for y, v in zip(range(1999, 2025), vals):
            rows.append(dict(age=m[1].replace(" ", ""), sex=SX[m[2]], year=y, cases=num(v)))
    return pd.DataFrame(rows)

def read_survival():
    rows = []
    for line in (Z / "raw_survival_absolute_release_2026-10.txt").read_text(encoding="utf-8").splitlines()[2:]:
        m = re.match(r"^(.+?) (weiblich|männlich) (\d{4}-\d{4}) (.+)$", line)
        age = (m[1].replace(" und älter", "+").replace("Rohe Rate - 15 und Älter", "crude15+")
               .replace("Altersstandardisiert - 15 und Älter", "std15+").replace(" ", ""))
        for h, v in enumerate(m[4].split(), 1):
            rows.append(dict(age=age, sex=SX[m[2]], period=m[3], h=h, S=num(v) / 100))
    return pd.DataFrame(rows)

def read_previous_release():
    old = pd.read_csv(IN / "zfkd_release_2025-11" / "exportCSV" / "Krebsdaten.csv", sep=";",
                      encoding="utf-8-sig", header=None, skiprows=1, dtype=str)
    old = old[(old[0] == "5") & (old[2] == "75 und älter")]
    return pd.DataFrame([dict(sex=SX[r[1]], year=y, count=num(r[3 + j]))
                         for _, r in old.iterrows() for j, y in enumerate(range(2004, 2024))])

def read_population():
    E = pd.read_csv(IN / "eurostat" / "eurostat_demo_pjangroup_DE_2004_2025.csv")
    E = E[E.sex.isin(["F", "M"]) & E.age.str.match(r"^Y(\d+-\d+|_LT5|_GE85)$")].copy()
    E["age"] = E.age.str.replace("Y_LT5", "Y0-4").str.replace("Y_GE85", "Y85+").str[1:]
    popJ = E.rename(columns={"time": "jan", "value": "pop"})[["sex", "age", "jan", "pop"]].astype({"jan": int})
    return popJ.assign(year=popJ.jan - 1)[["sex", "age", "year", "pop"]]   # population on 31 December

PV, INC, SA, PREV_OLD, POP = read_prevalence(), read_incidence(), read_survival(), read_previous_release(), read_population()
POP75 = POP[POP.age.isin(OLD)].groupby(["sex", "year"])["pop"].sum().rename("pop75").reset_index()

# ------------------------------------------------------------------ 1. consistency of cumulative windows
w_all = PV.pivot_table(index=["age", "sex", "year"], columns="window", values="count")
mono = ((w_all[1] <= w_all[2]) & (w_all[2] <= w_all[3]) & (w_all[3] <= w_all[5]))
checks = dict(cells_checked=int(len(w_all)), cells_monotone=int(mono.sum()),
              adjacent_pairs_equal=int(((w_all[1] == w_all[2]) | (w_all[2] == w_all[3]) | (w_all[3] == w_all[5])).sum()),
              cells_with_negative_difference=int((~mono).sum()))

# ------------------------------------------------------------------ 2. time since diagnosis at 75+
w = PV[PV.age == "75+"].pivot_table(index=["sex", "year"], columns="window", values="count")
comp = pd.DataFrame({"lt1": w[1], "1to2": w[2] - w[1], "2to3": w[3] - w[2], "3to5": w[5] - w[3],
                     "2to5": w[5] - w[2], "total5": w[5]}).reset_index()
both = comp.groupby("year", as_index=False)[["lt1", "1to2", "2to3", "3to5", "2to5", "total5"]].sum().assign(sex="Both")
comp_all = pd.concat([comp, both], ignore_index=True)[["sex", "year", "lt1", "1to2", "2to3", "3to5", "2to5", "total5"]]
comp_all.astype({c: int for c in ["lt1", "1to2", "2to3", "3to5", "2to5", "total5"]}).to_csv(TAB / "tableS1_prevalence75_by_time_since_diagnosis.csv", index=False)

# ------------------------------------------------------------------ 3. constant-rate (population-only) expectation
tot = comp[["sex", "year", "total5"]].merge(POP75, on=["sex", "year"])
def expected(base, end=2023):
    out = {}
    for s in "FM":
        b = tot[(tot.sex == s) & (tot.year == base)].iloc[0]; e = tot[(tot.sex == s) & (tot.year == end)].iloc[0]
        out[s] = dict(obs_base=b.total5, obs_end=e.total5, exp_end=b.total5 / b.pop75 * e.pop75,
                      pop_base=b.pop75, pop_end=e.pop75)
    out["Both"] = {k: out["F"][k] + out["M"][k] for k in out["F"]}
    for v in out.values():
        v["share_reproduced_pct"] = (v["exp_end"] - v["obs_base"]) / (v["obs_end"] - v["obs_base"]) * 100
        v["observed_change_pct"] = (v["obs_end"] / v["obs_base"] - 1) * 100
    return out

# Table 1: 2008 vs 2023 by interval, women, men, both, with population-only expectation
t1 = []
for s in ["F", "M", "Both"]:
    a = comp_all[(comp_all.sex == s) & (comp_all.year == 2008)].iloc[0]; b = comp_all[(comp_all.sex == s) & (comp_all.year == 2023)].iloc[0]
    for c in ["lt1", "1to2", "2to5", "total5"]:
        t1.append(dict(sex=s, interval=c, y2008=int(a[c]), y2023=int(b[c]), change=int(b[c] - a[c]),
                       share_of_increase_pct=round((b[c] - a[c]) / (b.total5 - a.total5) * 100, 1)))
    e = expected(2008)[s]
    t1.append(dict(sex=s, interval="expected_total_constant_2008_rate", y2008=int(a.total5), y2023=round(e["exp_end"]),
                   change=round(e["exp_end"] - a.total5), share_of_increase_pct=round(e["share_reproduced_pct"], 1)))
T1 = pd.DataFrame(t1); T1.to_csv(TAB / "table1_prevalence75_2008_2023_by_interval.csv", index=False)

# Table S2: start-year sensitivity (current release, end year 2023)
TS2 = pd.DataFrame([dict(start_year=y0, sex=s, **{k: round(v, 1) for k, v in expected(y0)[s].items()})
                    for y0 in range(2004, 2013) for s in ["F", "M", "Both"]])
TS2.to_csv(TAB / "tableS2_start_year_sensitivity.csv", index=False)

# ------------------------------------------------------------------ 4. release comparison
rel = PREV_OLD.rename(columns={"count": "release_2025_11"}).merge(
    comp[["sex", "year", "total5"]].rename(columns={"total5": "release_2026_10"}), on=["sex", "year"], how="right")
relb = rel.groupby("year", as_index=False)[["release_2025_11", "release_2026_10"]].sum(min_count=1).assign(sex="Both")
REL = pd.concat([rel, relb], ignore_index=True)[["sex", "year", "release_2025_11", "release_2026_10"]]
REL.to_csv(TAB / "tableS3_release_comparison_75plus.csv", index=False)

# Table S6: the same release comparison in every published age group (five-year counts, C70-C72)
old_all = pd.read_csv(IN / "zfkd_release_2025-11" / "exportCSV" / "Krebsdaten.csv", sep=";", encoding="utf-8-sig",
                      header=None, skiprows=1, dtype=str)
old_all = old_all[old_all[0] == "5"]
OLDALL = pd.DataFrame([dict(age=r[2].replace(" und älter", "+").replace(" ", ""), sex=SX[r[1]], year=y, old=num(r[3 + j]))
                       for _, r in old_all.iterrows() for j, y in enumerate(range(2004, 2024))])
NEWALL = PV[PV.window == 5][["age", "sex", "year", "count"]].rename(columns={"count": "new"})
RA = OLDALL.merge(NEWALL, on=["age", "sex", "year"])
RA = pd.concat([RA, RA.groupby(["age", "year"], as_index=False)[["old", "new"]].sum().assign(sex="Both")], ignore_index=True)
s6 = []
for (age, sx), g in RA.groupby(["age", "sex"], sort=False):
    g = g.set_index("year")
    o08, o23, n08, n23 = g.loc[2008, "old"], g.loc[2023, "old"], g.loc[2008, "new"], g.loc[2023, "new"]
    s6.append(dict(age=age, sex=sx, nov2025_2008=int(o08), nov2025_2023=int(o23), oct2026_2008=int(n08), oct2026_2023=int(n23),
                   revision_2008_pct=round((n08 / o08 - 1) * 100, 1), revision_2023_pct=round((n23 / o23 - 1) * 100, 1),
                   abs_change_nov2025=int(o23 - o08), abs_change_oct2026=int(n23 - n08),
                   rel_change_nov2025_pct=round((o23 / o08 - 1) * 100, 1), rel_change_oct2026_pct=round((n23 / n08 - 1) * 100, 1),
                   rel_change_difference_pp=round((n23 / n08 - o23 / o08) * 100, 1)))
TS6 = pd.DataFrame(s6)
order = {a: i for i, a in enumerate(["0-44", "45-54", "55-64", "65-74", "75+"])}
TS6 = TS6.sort_values(["sex", "age"], key=lambda c: c.map({"Both": 0, "F": 1, "M": 2}) if c.name == "sex" else c.map(order))
TS6.to_csv(TAB / "tableS6_release_comparison_all_ages.csv", index=False)
# Table 2: release comparison by age group (women and men combined), plus women aged 65-74
T2 = pd.concat([TS6[TS6.sex == "Both"], TS6[(TS6.sex == "F") & (TS6.age == "65-74")]], ignore_index=True)
T2.to_csv(TAB / "table2_release_comparison_2008_2023.csv", index=False)

# Table S7: the same two releases compared for the published inputs (incidence rates, period survival)
def read_release_rates(path, layout):
    d = pd.read_csv(path, sep=";", header=None, skiprows=1, dtype=str, encoding="utf-8-sig")
    out = []
    for _, r in d.iterrows():
        f, m = (r[2], r[3]) if layout == "old" else (r[3], r[4])
        for sx, v in (("F", f), ("M", m)):
            out.append(dict(year=int(r[0]), band=r[1].replace(" ", ""), sex=sx, rate=num(v)))
    return pd.DataFrame(out)
OLD_INC = pd.concat([read_release_rates(IN / "zfkd_release_2025-11" / f"exportCSV-ExportF{b}" / "Krebsdaten.csv", "old")
                     for b in ["55-64", "65-74", "75plus"]], ignore_index=True)
NEW_INC = read_release_rates(Z / "incidence_crude_rate_5y_bands_export" / "Krebsdaten.csv", "new")
INC_REL = OLD_INC.merge(NEW_INC, on=["year", "band", "sex"], suffixes=("_nov2025", "_oct2026"))
INC_REL["revision_pct"] = (INC_REL.rate_oct2026 / INC_REL.rate_nov2025 - 1) * 100
s7a = []
for (band, sx), g in INC_REL.groupby(["band", "sex"], sort=False):
    for lab, (y0, y1) in {"2004-2008": (2004, 2008), "2019-2023": (2019, 2023)}.items():
        h = g[g.year.between(y0, y1)]
        s7a.append(dict(band=band, sex=sx, diagnosis_years=lab, rate_nov2025_mean=round(h.rate_nov2025.mean(), 2),
                        rate_oct2026_mean=round(h.rate_oct2026.mean(), 2),
                        revision_of_mean_rate_pct=round((h.rate_oct2026.mean() / h.rate_nov2025.mean() - 1) * 100, 1),
                        revision_min_pct=round(h.revision_pct.min(), 1), revision_max_pct=round(h.revision_pct.max(), 1)))
pd.DataFrame(s7a).to_csv(TAB / "tableS7a_release_comparison_incidence_rates.csv", index=False)
OLD_SURV = []
for sx, f in (("F", "exportCSV-ExportC-weiblich-absoluterate"), ("M", "exportCSV-ExportC-maennlich-absoluterate")):
    d = pd.read_csv(IN / "zfkd_release_2025-11" / f / "Krebsdaten.csv", sep=";", header=None, skiprows=1, dtype=str, encoding="utf-8-sig")
    for _, r in d.iterrows():
        for h in range(1, 6):
            OLD_SURV.append(dict(sex=sx, period=r[0], age=r[1].replace(" und älter", "+").replace(" ", ""), h=h, S_nov2025=num(r[1 + h])))
SURV = pd.DataFrame(OLD_SURV).merge(SA.rename(columns={"S": "S_oct2026"}).assign(S_oct2026=lambda x: x.S_oct2026 * 100),
                                    on=["sex", "period", "age", "h"])
SURV["diff_pp"] = SURV.S_oct2026 - SURV.S_nov2025
s7b = []
for (age, sx), g in SURV[SURV.age.isin(["55-64", "65-74", "75+"])].groupby(["age", "sex"], sort=False):
    s7b.append(dict(age=age, sex=sx, periods=f"{g.period.min()} to {g.period.max()}", n_values=len(g),
                    n_unchanged=int((g.diff_pp.abs() < 0.5).sum()), max_abs_diff_pp=round(g.diff_pp.abs().max(), 1),
                    max_abs_diff_pp_2007_2016=round(g[g.period <= "2015-2016"].diff_pp.abs().max(), 1)))
pd.DataFrame(s7b).to_csv(TAB / "tableS7b_release_comparison_period_survival.csv", index=False)

# ------------------------------------------------------------------ 5. reconstruction from published incidence and survival (supplement)
PER = ["2007-2008", "2009-2010", "2011-2012", "2013-2014", "2015-2016", "2017-2018", "2019-2020", "2021-2022", "2023-2024"]
def period_of(t):
    for p in PER:
        a, b = map(int, p.split("-"))
        if a <= t <= b: return p
    return PER[0]
def S_mid(sex, grp, p, first):
    s = SA[(SA.sex == sex) & (SA.age == grp) & (SA.period == p)].set_index("h").S.reindex(range(1, 6)).values
    s = np.concatenate([[1.0], s]); mid = [(s[k] + s[k + 1]) / 2 for k in range(5)]
    if first == "constant_hazard": mid[0] = np.sqrt(s[1])          # S(0.5) under a constant hazard in year 1
    return np.array(mid)
BANDS = ["70-74", "75-79", "80-84", "85+"]
def reconstruct(t, sex, first="constant_hazard", hr=None):
    """Prevalent counts at 31 Dec t, age 75+, keyed by (years since diagnosis k, band at t, band at diagnosis)."""
    p = period_of(t); out = {}
    for k in range(5):
        f = (k + 0.5) / 5; I = INC[(INC.year == t - k) & (INC.sex == sex)].set_index("age").cases
        for i, a in enumerate(BANDS):
            S = S_mid(sex, "65-74" if a == "70-74" else "75+", p, first)[k] ** (hr or {}).get(a, 1.0)
            c = I.get(a, 0.0) * S
            if a == "85+": out[(k, a, a)] = out.get((k, a, a), 0) + c
            else:
                out[(k, a, a)] = out.get((k, a, a), 0) + c * (1 - f)
                out[(k, BANDS[i + 1], a)] = out.get((k, BANDS[i + 1], a), 0) + c * f
    return {key: v for key, v in out.items() if key[1] in OLD}
rec = []
for s in "FM":
    for t in range(2004, 2024):
        r = reconstruct(t, s); rl = reconstruct(t, s, "linear")
        g = lambda d, ks: sum(v for (k, a, b), v in d.items() if k in ks)
        rec.append(dict(sex=s, year=t, rec_lt1=g(r, [0]), rec_lt1_linear=g(rl, [0]), rec_1to2=g(r, [1]), rec_2to5=g(r, [2, 3, 4]),
                        rec_2to5_from_70_74=sum(v for (k, a, b), v in r.items() if k >= 2 and b == "70-74")))
REC = comp.merge(pd.DataFrame(rec), on=["sex", "year"])
REC["share_2to5_rec_from_70_74_pct"] = REC.rec_2to5_from_70_74 / REC.rec_2to5 * 100
REC["published_vs_rec_2to5_pct"] = (REC["2to5"] / REC.rec_2to5 - 1) * 100
REC.round(2).to_csv(TAB / "tableS4_reconstruction.csv", index=False)

# Table S5: within-75+ band scenarios (modelled band split; depends on reconstruction)
HRS = {"equal": {}, "moderate": {"75-79": 0.85, "80-84": 1.0, "85+": 1.25}, "steep": {"75-79": 0.7, "80-84": 1.0, "85+": 1.5}}
def band_rates(t, s, hr, pp):
    m = reconstruct(t, s, "linear", hr); bands = {a: sum(v for (k, b, d), v in m.items() if b == a) for a in OLD}
    cnt = tot[(tot.sex == s) & (tot.year == t)].total5.iloc[0]; tt = sum(bands.values())
    return pd.Series({a: bands[a] / tt * cnt / pp[a] * 1e5 for a in OLD})
s5 = []
for s in "FM":
    p0 = POP[(POP.year == 2008) & (POP.sex == s) & POP.age.isin(OLD)].set_index("age")["pop"]
    p1 = POP[(POP.year == 2023) & (POP.sex == s) & POP.age.isin(OLD)].set_index("age")["pop"]
    e = expected(2008)[s]
    for sc, hr in HRS.items():
        r0 = band_rates(2008, s, hr, p0); exp_b = float((r0 * p1).sum() / 1e5)
        s5.append(dict(sex=s, scenario=sc, expected_2023=round(exp_b, 1),
                       share_reproduced_pct=round((exp_b - e["obs_base"]) / (e["obs_end"] - e["obs_base"]) * 100, 1)))
pd.DataFrame(s5).to_csv(TAB / "tableS5_band_scenarios.csv", index=False)

# ------------------------------------------------------------------ key numbers
def row(s, y): return comp_all[(comp_all.sex == s) & (comp_all.year == y)].iloc[0]
key = dict(checks=checks,
           totals={str(y): int(row("Both", y).total5) for y in [2004, 2008, 2018, 2021, 2022, 2023, 2024]},
           expected_2023_constant_2008=round(expected(2008)["Both"]["exp_end"]),
           share_reproduced_2008=round(expected(2008)["Both"]["share_reproduced_pct"], 1),
           share_reproduced_by_sex={s: round(expected(2008)[s]["share_reproduced_pct"], 1) for s in "FM"},
           pop75_growth_pct={s: round((expected(2008)[s]["pop_end"] / expected(2008)[s]["pop_base"] - 1) * 100, 1) for s in "FM"},
           start_year_share_range=[float(TS2[TS2.sex == "Both"].share_reproduced_pct.min()), float(TS2[TS2.sex == "Both"].share_reproduced_pct.max())],
           intervals_2018_2023={str(y): {c: int(row("Both", y)[c]) for c in ["lt1", "1to2", "2to5", "total5"]} for y in [2018, 2023]},
           release_abs_change={c: int(REL[(REL.sex == "Both") & (REL.year == 2023)][c].iloc[0] - REL[(REL.sex == "Both") & (REL.year == 2008)][c].iloc[0]) for c in ["release_2025_11", "release_2026_10"]},
           releases={c: dict(y2008=int(REL[(REL.sex == "Both") & (REL.year == 2008)][c].iloc[0]),
                             y2023=int(REL[(REL.sex == "Both") & (REL.year == 2023)][c].iloc[0])) for c in ["release_2025_11", "release_2026_10"]})
(OUT / "key_numbers.json").write_text(json.dumps(key, indent=1))

# ------------------------------------------------------------------ figures (Tufte/monospace/Nord; direct labels, no legends)
STYLE = {"font.family": "monospace", "font.monospace": ["DejaVu Sans Mono"], "font.size": 9, "axes.titlesize": 9,
         "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
         "axes.spines.right": False, "axes.titlelocation": "left", "axes.titleweight": "normal",
         "xtick.direction": "out", "ytick.direction": "out", "savefig.dpi": 600, "savefig.bbox": "tight", "pdf.fonttype": 42}
NORD = {"dark": "#2E3440", "blue": "#5E81AC", "red": "#BF616A", "grey": "#6B6B6B", "frost": "#88C0D0"}

def figure1():
    plt.rcParams.update(STYLE)
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.85, 3.1), gridspec_kw={"width_ratios": [1.15, 1]})
    yrs = list(range(2008, 2024)); r = REL[REL.sex == "Both"].set_index("year")
    for c, col, lab, ytxt in [("release_2025_11", NORD["grey"], "Nov 2025", 1760), ("release_2026_10", NORD["dark"], "Oct 2026", 1590)]:
        a.plot(yrs, r.loc[yrs, c], color=col, lw=1.5, marker="o", ms=2.6)
        ch = (r.loc[2023, c] / r.loc[2008, c] - 1) * 100
        a.text(2024.7, ytxt, f"{lab}: +{ch:.0f}%", color=col, fontsize=7, va="center")
    a.plot([2024], [r.loc[2024, "release_2026_10"]], marker="o", ms=4, mfc="white", mec=NORD["dark"], ls="none")
    a.text(2024.7, r.loc[2024, "release_2026_10"] - 20, "2024, provisional", color=NORD["grey"], fontsize=7, va="center")
    a.set_xlim(2007.3, 2031.5); a.set_ylim(500, 1900); a.set_xticks([2008, 2013, 2018, 2023])
    a.set_ylabel("People aged 75+ alive within\n5 years of diagnosis (n)"); a.set_xlabel("Year (31 December)")
    a.set_title("Five-year prevalence estimates\nin two ZfKD releases")
    labs = {"lt1": "<1 year", "1to2": "1 to <2 years", "2to5": "2 to <5 years"}
    y0 = np.arange(3)[::-1]; hgt = 0.36
    for j, (s, col, name) in enumerate([("F", NORD["blue"], "Women"), ("M", NORD["red"], "Men")]):
        ch = [row(s, 2023)[c] - row(s, 2008)[c] for c in labs]
        yy = y0 + (hgt / 2 if s == "F" else -hgt / 2)
        b.barh(yy, ch, height=hgt, color=col)
        for v, y in zip(ch, yy): b.text(v + 4, y, f"+{v:.0f}", va="center", fontsize=7, color=col)
    b.set_yticks(y0); b.set_yticklabels(list(labs.values())); b.set_xlim(0, 270); b.set_ylim(-0.6, 2.9)
    b.set_xlabel("Additional people, 2008 to 2023 (n)"); b.set_title("Increase by time since\ndiagnosis and sex")
    b.text(200, 2.68, "women", color=NORD["blue"], fontsize=7, ha="right", va="center")
    b.text(212, 2.68, "men", color=NORD["red"], fontsize=7, ha="left", va="center")
    fig.tight_layout(w_pad=2.0)
    for ax, l in zip((a, b), "ab"): ax.text(-0.16 if l == "a" else -0.30, 1.13, l, transform=ax.transAxes, fontsize=10, fontweight="bold")
    return fig

def figure_s1():
    plt.rcParams.update(STYLE)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True)
    cc = {"lt1": NORD["dark"], "1to2": NORD["blue"], "2to5": NORD["red"]}; mk = {"lt1": "o", "1to2": "s", "2to5": "^"}
    lab = {"lt1": "<1 y", "1to2": "1 to <2 y", "2to5": "2 to <5 y"}
    for ax, s, name in zip(axs, "FM", ["Women", "Men"]):
        t = comp[comp.sex == s]; ends = []
        for c in lab:
            ax.plot(t.year, t[c], color=cc[c], marker=mk[c], ms=2.4, lw=1.2); ends.append([t[c].iloc[-1], c])
        ends.sort()
        for k in range(1, 3):
            if ends[k][0] - ends[k - 1][0] < 28: ends[k][0] = ends[k - 1][0] + 28
        for y, c in ends: ax.text(2024.6, y, lab[c], color=cc[c], va="center", fontsize=7)
        ax.axvspan(2023.5, 2024.5, color="#ECEFF4", lw=0)
        ax.set_xlim(2003.3, 2028.5); ax.set_ylim(0, 500); ax.set_xticks([2004, 2008, 2013, 2018, 2023]); ax.set_xlabel("Year")
        ax.set_title(f"{name} aged 75+")
    axs[0].set_ylabel("People alive (n)")
    fig.tight_layout(w_pad=1.0)
    for ax, l in zip(axs, "ab"): ax.text(-0.12 if l == "a" else -0.04, 1.04, l, transform=ax.transAxes, fontsize=10, fontweight="bold")
    return fig

def figure_s2():
    plt.rcParams.update(STYLE)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True)
    for ax, s, name in zip(axs, "FM", ["Women", "Men"]):
        t = REC[(REC.sex == s) & (REC.year >= 2008)]
        ax.plot(t.year, t["2to5"], color=NORD["red"], lw=1.5, marker="^", ms=2.8)
        ax.plot(t.year, t.rec_2to5, color=NORD["red"], lw=1.1, ls="--")
        ax.plot(t.year, t.lt1, color=NORD["dark"], lw=1.5, marker="o", ms=2.4)
        ax.plot(t.year, t.rec_lt1, color=NORD["dark"], lw=1.1, ls="--")
        ax.set_xlim(2007.4, 2023.6); ax.set_ylim(0, 720); ax.set_xticks([2008, 2013, 2018, 2023]); ax.set_xlabel("Year")
        ax.set_title(f"{name} aged 75+")
    axs[0].text(2008.3, 690, "solid: published (ZfKD)\ndashed: rebuilt from public tables", color=NORD["grey"], fontsize=7, va="top")
    axs[1].text(2008.5, 460, "<1 year", color=NORD["dark"], fontsize=7); axs[0].text(2009.5, 120, "2 to <5 years", color=NORD["red"], fontsize=7)
    axs[0].set_ylabel("People alive (n)")
    fig.tight_layout(w_pad=1.0)
    for ax, l in zip(axs, "ab"): ax.text(-0.12 if l == "a" else -0.04, 1.04, l, transform=ax.transAxes, fontsize=10, fontweight="bold")
    return fig

if __name__ == "__main__":
    for name, f in [("Figure_1.png", figure1), ("Figure_S1.png", figure_s1), ("Figure_S2.png", figure_s2)]:
        fig = f(); fig.savefig(FIG / name, metadata={"Software": None}); plt.close(fig)
    print(json.dumps(key, indent=1))
