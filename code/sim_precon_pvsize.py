# Does "big homes gain most" survive when PV is sized to each home? PV = 50% or 100% of the home's annual use (instead of 4.96 kWp for all).
# Run:  C:\Python314\python.exe sim_precon_pvsize.py     (about 10-20 minutes; do NOT press Ctrl+C). Needs sim_precon.py in the same folder.
# PEAK HOURS (change here when you have the schedule for this year): winter window, other = summer window.
PEAK_WINTER = (17, 21)       # winter 17:00-21:00 (months set in sim_precon.py: WINTER_MONTHS)
PEAK_OTHER = (18, 23)        # summer 18:00-23:00
# ---------------------------------------------------------------------------------------------------------------
import os, time, warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import sim_precon as P
warnings.filterwarnings("ignore")
if os.environ.get("PEAK_WINTER"):
    PEAK_WINTER = tuple(int(x) for x in os.environ["PEAK_WINTER"].split("-"))
if os.environ.get("PEAK_OTHER"):
    PEAK_OTHER = tuple(int(x) for x in os.environ["PEAK_OTHER"].split("-"))
P.SCEN["custom"] = (PEAK_WINTER, PEAK_OTHER)
HOMES = P.HOMES
RATIOS = [("fixed 4.96 kWp", None), ("PV = 50% of use", 0.5), ("PV = 100% of use", 1.0)]
YIELD = P.pv.sum() * P.ann / P.PDC          # kWh per kWp per year in the test weather (PR 0.80)

def run_home(h):
    t0 = time.time()
    LD, kwh = P.load_hourly(h)
    load = np.concatenate([P.load_for(pd.Timestamp(x).date(), LD) for x in P.days])
    price = P.prices(*P.SCEN["custom"]); nps, npe = P.peak_runs(price == P.P_PEAK)
    annual_use = load.sum() * P.ann
    rows = []
    for lab, r in RATIOS:
        kwp = P.PDC if r is None else float(np.clip(r * annual_use / YIELD, 1.0, 20.0))
        cap = max(6.0, kwp)                                   # inverter limit grows with the array (no clipping beyond 1:1)
        pvx = lambda col: np.minimum(cap, kwp * P.F[col].to_numpy() / 1000 * P.PR)
        net = load - pvx("ghi_era5")
        c0 = np.where(net > 0, price * np.clip(net, 0, None), -P.PEXP * np.clip(-net, 0, None)).sum()
        row = {"house": h, "case": lab, "kWh_per_day": round(kwh, 1), "kWp": round(kwp, 2), "no_battery": c0 * P.ann,
               "baseline": P.simulate(net, price).sum() * P.ann}
        for col in ("persistence", "lstm"):
            row["v2_" + col] = P.simulate(net, price, P.v2_floors(load - pvx(col), nps, npe)).sum() * P.ann
        row["optimum"] = P.optimum(net, price) * P.ann
        rows.append(row)
    return rows, time.time() - t0

if __name__ == "__main__":
    print(f"Peak hours used: winter {PEAK_WINTER}, other {PEAK_OTHER}. Homes {len(HOMES)}. Do NOT press Ctrl+C.", flush=True)
    allr = []
    with ProcessPoolExecutor(max_workers=3) as ex:
        for rows, sec in ex.map(run_home, HOMES):
            allr += rows
            print(f"House{rows[0]['house']:>2} done ({sec:3.0f}s): kWp {[r['kWp'] for r in rows]}", flush=True)
    df = pd.DataFrame(allr)
    df.to_csv(P.HERE / ("precon_pvsize_results" + P.TAG + ".csv"), index=False)
    L = [f"PV SIZING SENSITIVITY, {df.house.nunique()} PRECON homes, {P.n_days} test days, peak hours winter {PEAK_WINTER} / other {PEAK_OTHER}. "
         f"Yield {YIELD:,.0f} kWh/kWp/yr (PR {P.PR}, placeholder). Rs per year per home."]
    from scipy import stats
    for lab, _ in RATIOS:
        d = df[df.case == lab].copy()
        sav = d.no_battery - d.optimum
        d["gain"] = d.baseline - d.v2_lstm
        d["pct_base"] = 100 * (d.no_battery - d.baseline) / sav
        d["pct_v2"] = 100 * (d.no_battery - d.v2_lstm) / sav
        rho, p = stats.spearmanr(d.kWh_per_day, d.gain)
        L += ["", f"--- {lab}: array {d.kWp.min():.1f}-{d.kWp.max():.1f} kWp (median {d.kWp.median():.1f}) ---",
              f"battery saving at the optimum: median {sav.median():,.0f} [{sav.min():,.0f} to {sav.max():,.0f}]",
              f"baseline rule {d.pct_base.median():.1f}% of optimum (quartiles {d.pct_base.quantile(.25):.1f} to {d.pct_base.quantile(.75):.1f}); "
              f"rule v2 + LSTM {d.pct_v2.median():.1f}%; gain mean {d.gain.mean():,.0f}, median {d.gain.median():,.0f}, better in {int((d.gain > 0).sum())}/{len(d)} homes",
              f"gain vs daily use: Spearman {rho:.2f} (p={p:.4f})"]
        d["tert"] = pd.qcut(d.kWh_per_day, 3, labels=["low use", "mid use", "high use"])
        for t, g in d.groupby("tert", observed=True):
            L.append(f"  {t:8s} ({g.kWh_per_day.min():.0f}-{g.kWh_per_day.max():.0f} kWh/day, median array {g.kWp.median():.1f} kWp): "
                     f"baseline {g.pct_base.median():.1f}% of opt; gain mean {g.gain.mean():,.0f}; battery saving {(g.no_battery - g.optimum).median():,.0f}")
    (P.HERE / ("precon_pvsize_summary" + P.TAG + ".txt")).write_text("\n".join(L), encoding="utf-8")
    print("\n" + "\n".join(L))
    print("\nDONE. Paste the text above here (also saved as precon_pvsize_summary.txt).")