# v3: legends moved above the plots (no overlap), 1-decimal bar labels, colour key on the NPV tornado.
# Draws paper figures F3-F8 from the result CSVs you already have. Needs matplotlib, numpy, pandas.
# One-time install (terminal):  C:\Python314\python.exe -m pip install matplotlib
# Save as make_figures.py in D:\Papers\ToU Paper\02_Code (same folder as the CSV files) and run:
#   C:\Python314\python.exe make_figures.py        (under a minute; do NOT press Ctrl+C)
# Reads: precon_results.csv, mpc_precon_results.csv, precon_lorenz_results.csv, precon_econ_all.csv, precon_pvsize_results.csv
# Writes PNG (300 dpi) and PDF files into a new folder "figures" next to this script. Prints a short text check for every figure.
import sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
warnings.filterwarnings("ignore")

HERE = Path(__file__).parent
OUT = HERE / "figures"; OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.5, "figure.dpi": 100, "savefig.bbox": "tight"})
C = {"base": "#6b6b6b", "pers": "#e69f00", "lstm": "#0072b2", "perf": "#009e73", "peak": "#cc79a7", "mpc": "#d55e00", "pmpc": "#56b4e9"}
rng = np.random.default_rng(1)

def need(name):
    p = HERE / name
    if not p.exists():
        sys.exit(f"Missing {name} in {HERE}. Put this script in the folder that holds your result CSV files.")
    return pd.read_csv(p)

def pct(d, col):
    return 100 * (d.no_battery - d[col]) / (d.no_battery - d.optimum)

def boot(g, n=5000):
    g = np.asarray(g, float)
    m = [rng.choice(g, len(g)).mean() for _ in range(n)]
    return g.mean(), np.percentile(m, 2.5), np.percentile(m, 97.5)

def save(fig, name, note):
    fig.savefig(OUT / f"{name}.png", dpi=300); fig.savefig(OUT / f"{name}.pdf"); plt.close(fig)
    print(f"{name}: saved. {note}", flush=True)

def tercile(d):
    return pd.qcut(d.kWh_per_day, 3, labels=["low use", "mid use", "high use"]) if len(d) >= 6 else pd.Series("all", index=d.index)

# ---------- F3: percent of optimum per home, four controllers ----------
R = need("precon_results.csv"); B = R[R.scenario == "base"].copy()
cols = [("baseline", "Baseline", C["base"]), ("v2_persistence", "Rule v2\n+ persistence", C["pers"]),
        ("v2_lstm", "Rule v2\n+ LSTM", C["lstm"]), ("v2_ghi_era5", "Rule v2\n+ perfect", C["perf"])]
fig, ax = plt.subplots(figsize=(6.2, 3.4))
for i, (c, lab, col) in enumerate(cols):
    y = pct(B, c).to_numpy()
    ax.scatter(i + rng.uniform(-0.18, 0.18, len(y)), y, s=16, color=col, alpha=0.7, linewidths=0)
    ax.hlines(np.median(y), i - 0.3, i + 0.3, color="black", lw=1.6)
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c[1] for c in cols])
ax.set_ylabel("Share of the optimum's saving (%)"); ax.set_ylim(min(70, pct(B, "baseline").min() - 2), 101)
ax.set_title(f"Each dot is one home (n = {len(B)}); black bar = median", fontsize=8.5, loc="left")
save(fig, "F3_percent_of_optimum", "medians " + ", ".join(f"{c[1].replace(chr(10), ' ')} {pct(B, c[0]).median():.1f}%" for c in cols))

# ---------- F4: gain vs daily use, fixed array and array sized to 50% of use ----------
P = need("precon_pvsize_results.csv")
fig, ax = plt.subplots(figsize=(6.2, 3.6))
lines = []
for case, lab, col, mk in [("fixed 4.96 kWp", "Fixed 4.96 kWp array", C["lstm"], "o"), ("PV = 50% of use", "Array sized to 50% of annual use", C["mpc"], "s")]:
    d = P[P.case == case]
    if d.empty: continue
    g = d.baseline - d.v2_lstm
    ax.scatter(d.kWh_per_day, g, s=22, color=col, marker=mk, alpha=0.8, linewidths=0, label=lab)
    if len(d) > 2:
        lines.append(f"{lab}: Spearman {pd.Series(d.kWh_per_day.to_numpy()).corr(pd.Series(g.to_numpy()), method='spearman'):.2f}")
ax.axhline(0, color="black", lw=0.8)
ax.set_xlabel("Daily consumption (kWh/day)"); ax.set_ylabel("Gain of rule v2 + LSTM over baseline (Rs/yr)")
ax.legend(frameon=False, fontsize=9, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.01), columnspacing=1.2, handletextpad=0.3)
save(fig, "F4_gain_vs_use", "; ".join(lines))

# ---------- F5: MPC and probabilistic MPC against rule v2 (paired, per home) ----------
M = need("mpc_precon_results.csv"); M = M[M.scenario == "base"]
pairs = [("mpc_lstm", "MPC + LSTM\nvs rule v2", C["mpc"]), ("pmpc_lstm", "Probabilistic MPC\n+ LSTM vs rule v2", C["pmpc"])]
fig, ax = plt.subplots(figsize=(5.2, 3.4)); txt = []
for i, (c, lab, col) in enumerate(pairs):
    g = (M.rule_v2_lstm - M[c]).to_numpy()          # positive = MPC better
    ax.scatter(i + rng.uniform(-0.12, 0.12, len(g)), g, s=20, color=col, alpha=0.7, linewidths=0)
    m, lo, hi = boot(g)
    ax.errorbar(i + 0.28, m, yerr=[[m - lo], [hi - m]], fmt="o", color="black", capsize=3, ms=5)
    txt.append(f"{lab.replace(chr(10), ' ')}: mean {m:,.0f} [{lo:,.0f}, {hi:,.0f}], better in {(g > 0).sum()}/{len(g)}")
ax.axhline(0, color="black", lw=0.8)
ax.set_xticks(range(2)); ax.set_xticklabels([p[1] for p in pairs]); ax.set_xlim(-0.5, 1.6)
ax.set_ylabel("Saving relative to rule v2 (Rs/yr)\n(positive = MPC better)")
ax.set_title(f"Each dot is one home (n = {len(M)}); black = mean and 95% interval across homes", fontsize=8, loc="left")
save(fig, "F5_mpc_vs_rule_v2", " | ".join(txt))

# ---------- F6: peak-only rule vs rule v2 by use group ----------
L = need("precon_lorenz_results.csv"); L = L[L.case.str.startswith("default")].copy(); L["grp"] = tercile(L)
fig, ax = plt.subplots(figsize=(5.6, 3.4)); txt = []
groups = [g for g in ["low use", "mid use", "high use"] if (L.grp == g).any()] or ["all"]
w = 0.26
for j, (c, lab, col) in enumerate([("baseline", "Baseline", C["base"]), ("peak_only", "Peak-only rule", C["peak"]), ("v2_lstm", "Rule v2 + LSTM", C["lstm"])]):
    meds = [pct(L[L.grp == g], c).median() for g in groups]
    ax.bar(np.arange(len(groups)) + (j - 1) * w, meds, w, color=col, label=lab)
    for x, v in zip(np.arange(len(groups)) + (j - 1) * w, meds): ax.text(x, v + 1, f"{v:.1f}", ha="center", fontsize=8.5)
    txt.append(f"{lab} overall median {pct(L, c).median():.1f}%")
ax.set_xticks(range(len(groups))); ax.set_xticklabels(groups)
ax.set_ylabel("Median share of the optimum's saving (%)"); ax.set_ylim(0, 112)
ax.legend(frameon=False, fontsize=9, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.01), columnspacing=1.2, handletextpad=0.4)
save(fig, "F6_peak_only_comparison", "; ".join(txt))

# ---------- F7: NPV tornado (rule v2 + LSTM, median 10-year NPV by case) ----------
E = need("precon_econ_all.csv"); E = E[E.controller == "rule v2 + LSTM"]
med = E.groupby("case").npv10.median(); base = med["base case"]
pairs = [("Tariff growth", "tariff growth 0%", "tariff growth 10%"), ("Discount rate", "discount 16%", "discount 8%"),
         ("Battery price", "battery price +20%", "battery price -20%"), ("Export price", "export Rs 11", "export Rs 5")]
rows = [(n, med[a], med[b]) for n, a, b in pairs if a in med and b in med]
rows.sort(key=lambda r: abs(r[2] - r[1]))
fig, ax = plt.subplots(figsize=(6.2, 3.2))
for i, (n, lo, hi) in enumerate(rows):
    ax.barh(i, lo - base, left=base, color=C["mpc"], height=0.55); ax.barh(i, hi - base, left=base, color=C["lstm"], height=0.55)
    ax.text(min(lo, hi) - 3000, i, f"{min(lo, hi)/1000:,.0f}k", ha="right", va="center", fontsize=7.5)
    ax.text(max(lo, hi) + 3000, i, f"{max(lo, hi)/1000:+,.0f}k", ha="left", va="center", fontsize=7.5)
ax.axvline(base, color="black", lw=1); ax.axvline(0, color="grey", lw=0.8, ls="--")
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows])
lo_all = min(min(r[1], r[2]) for r in rows); hi_all = max(max(r[1], r[2]) for r in rows); pad = 0.18 * (hi_all - lo_all)
ax.set_xlim(min(lo_all, 0) - pad, hi_all + pad)
ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v/1000:,.0f}k"))
ax.set_xlabel("Median 10-year NPV of the battery (Rs)\nBlack line = base case; dashed line = break-even")
ax.grid(axis="y", alpha=0)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=C["mpc"], label="Less favourable setting"), Patch(color=C["lstm"], label="More favourable setting")], frameon=False, fontsize=9, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.01))
save(fig, "F7_npv_tornado", f"base median NPV {base:,.0f}; " + "; ".join(f"{n}: {lo:,.0f} to {hi:,.0f}" for n, lo, hi in rows))

# ---------- F8: peak-window sensitivity ----------
fig, ax = plt.subplots(figsize=(5.2, 3.3)); txt = []
names = [("peak_minus1h", "Peak window\n1 h earlier"), ("base", "Base window"), ("peak_plus1h", "Peak window\n1 h later")]
for i, (s, lab) in enumerate(names):
    d = R[R.scenario == s]
    if d.empty: continue
    g = (d.baseline - d.v2_lstm).to_numpy(); m, lo, hi = boot(g)
    ax.bar(i, m, 0.55, color=C["lstm"]); ax.errorbar(i, m, yerr=[[m - lo], [hi - m]], color="black", capsize=3)
    ax.text(i, hi + 60, f"{m:,.0f}", ha="center", fontsize=8); txt.append(f"{lab.replace(chr(10), ' ')}: {m:,.0f} [{lo:,.0f}, {hi:,.0f}]")
ax.set_xticks(range(3)); ax.set_xticklabels([n[1] for n in names]); ax.set_ylabel("Mean gain of rule v2 + LSTM over baseline (Rs/yr)")
ax.set_title("Bars: mean over homes; whiskers: 95% interval across homes", fontsize=8, loc="left")
save(fig, "F8_peak_window_sensitivity", " | ".join(txt))
print(f"\nDONE. Figures are in {OUT}. Paste the lines above here so I can check the numbers against the paper.")