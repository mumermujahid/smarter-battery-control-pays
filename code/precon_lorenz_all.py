# ONE SELF-CONTAINED FILE (no other script needed): Lorenz-style rule + sensitivities + battery charge at peak start, 31 PRECON homes.
# Save as precon_lorenz_all.py in the same folder as the PRECON folder and islamabad_forecasts_test.csv.
# Run in the terminal:  C:\Python314\python.exe precon_lorenz_all.py     (about 10-15 minutes; do NOT press Ctrl+C)
# Peak hours: winter 17-21, summer 18-23 (WINTER_MONTHS Nov-Mar), edit below if needed. Writes precon_lorenz_summary.txt and precon_lorenz_results.csv.
import os, re, sys, glob, time, warnings
from datetime import date, timedelta
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.optimize import linprog
warnings.filterwarnings("ignore")

HERE = Path(__file__).parent
PRECON_DIR = HERE / "PRECON" if (HERE / "PRECON").exists() else Path(r"D:\Papers\02_Code\PRECON")   # PRECON folder next to this script
FC_FILE = Path(os.environ["FC_FILE"]) if os.environ.get("FC_FILE") else HERE / "islamabad_forecasts_test.csv"
TAG = os.environ.get("OUT_TAG", "")
HOMES = [4, 5, 7, 8, 9, 11, 13, 15, 16, 17, 18, 19, 20, 21, 22, 23, 25, 26, 27, 28, 29, 31, 32, 33, 34, 36, 37, 39, 40, 41, 42]
if os.environ.get("PRECON_HOMES"):
    HOMES = [int(x) for x in os.environ["PRECON_HOMES"].split(",")]
if os.environ.get("PRECON_DIR"):
    PRECON_DIR = Path(os.environ["PRECON_DIR"])

PDC, PR = 4.96, 0.80                      # PR is a PLACEHOLDER (Cyprus measured 0.733)
CAP, PMAX, RT, DEG, PEXP = 10.24, 6.0, 0.84, 9.5, 8.13
P_PEAK, P_OFF = 46.85, 34.53
ETA = RT ** 0.5
smin = 0.10 * CAP
# PEAK HOURS (given by the author, 2026): winter 17:00-21:00, summer 18:00-23:00. (winter window, summer window)
WINTER_MONTHS = (11, 12, 1, 2, 3)       # months that use the winter window (ASSUMPTION: Nov-Mar; edit if the schedule differs)
SCEN = {"base": ((17, 21), (18, 23)), "peak_minus1h": ((16, 20), (17, 22)), "peak_plus1h": ((18, 22), (19, 24))}
WIN0, WIN1 = date(2018, 6, 1), date(2019, 5, 31)

F = pd.read_csv(FC_FILE)
if os.environ.get("TEST_FROM"):
    F = F[F["date"] >= os.environ["TEST_FROM"]].reset_index(drop=True)
if os.environ.get("PRECON_DAYS"):
    keep = sorted(F["date"].unique())[:int(os.environ["PRECON_DAYS"])]
    F = F[F["date"].isin(keep)].reset_index(drop=True)
days = sorted(F["date"].unique())
n_days = len(days)
N = n_days * 24
ann = 365 / n_days
dts = pd.to_datetime(F["date"]) + pd.to_timedelta(F["hour"], unit="h")
pvf = lambda col: np.minimum(6.0, PDC * F[col].to_numpy() / 1000 * PR)
pv = pvf("ghi_era5")

def load_hourly(h):
    d = pd.read_csv(PRECON_DIR / f"House{h}.csv", usecols=["Date_Time", "Usage_kW"], parse_dates=["Date_Time"])
    s = d.dropna().drop_duplicates("Date_Time").set_index("Date_Time")["Usage_kW"].resample("1h").mean()
    full = pd.date_range("2018-06-01", "2019-05-31 23:00", freq="1h")
    s = s.reindex(full).interpolate(limit=6)
    s = s.fillna(s.groupby(s.index.hour).transform("mean")).fillna(0.0)
    return {t.date(): g.to_numpy() for t, g in s.groupby(s.index.normalize())}, float(s.mean() * 24)

def load_for(day, LD):
    yr = 2019 if day.month <= 5 else 2018
    try:
        anchor = date(yr, day.month, day.day)
    except ValueError:
        anchor = date(yr, day.month, 28)
    anchor = min(max(anchor, WIN0), WIN1)
    for k in (0, 1, -1, 2, -2, 3, -3):
        c = anchor + timedelta(days=k)
        if WIN0 <= c <= WIN1 and c.weekday() == day.weekday() and len(LD.get(c, [])) == 24:
            return LD[c]
    return LD[anchor]

def prices(win, summ):
    out = np.empty(N)
    for i, t in enumerate(dts):
        a, b = win if t.month in WINTER_MONTHS else summ
        out[i] = P_PEAK if a <= t.hour < b else P_OFF
    return out

def peak_runs(peak):
    nps, npe = np.full(N, N), np.full(N, N)
    cs, ce = N, N
    for t in range(N - 1, -1, -1):
        if peak[t]:
            if t == N - 1 or not peak[t + 1]:
                ce = t + 1
            cs = t
        nps[t], npe[t] = cs, ce
    return nps, npe

def v2_floors(net_f, nps, npe):
    s = np.clip(-net_f, 0, PMAX); dd = np.clip(net_f, 0, PMAX)
    cs_s = np.concatenate([[0.0], np.cumsum(s)]); cs_d = np.concatenate([[0.0], np.cumsum(dd)])
    idx = np.arange(N)
    room = (cs_s[nps] - cs_s[idx]) * ETA
    need = (cs_d[npe] - cs_d[nps]) / ETA
    return np.minimum(np.clip(CAP - room, smin, CAP), np.minimum(CAP, smin + need))

def simulate(net, price, floors=None):
    peak = price == P_PEAK
    soc = smin; cost = np.zeros(N)
    for t in range(N):
        if net[t] < 0:
            c = min(-net[t], PMAX, (CAP - soc) / ETA)
            soc += c * ETA
            cost[t] = -PEXP * (-net[t] - c)
        else:
            fl = smin if (floors is None or peak[t]) else floors[t]
            x = min(net[t], PMAX, max(0.0, (soc - fl) * ETA))
            soc -= x / ETA
            cost[t] = price[t] * (net[t] - x) + DEG * x
    return cost

def optimum(net, price):
    I, Z = sp.identity(N, format="csr"), sp.csr_matrix((N, N))
    S = sp.diags([-np.ones(N), np.ones(N)], [0, 1], shape=(N, N + 1), format="csr")
    A = sp.vstack([sp.hstack([-I, I, I, -I, sp.csr_matrix((N, N + 1))]),
                   sp.hstack([-ETA * I, I / ETA, Z, Z, S])]).tocsr()
    b = np.concatenate([net, np.zeros(N)])
    cvec = np.concatenate([np.zeros(N), np.full(N, DEG), price, np.full(N, -PEXP), np.zeros(N + 1)])
    cmax = np.minimum(PMAX, np.clip(-net, 0, None))
    bounds = ([(0, m) for m in cmax] + [(0, PMAX)] * N + [(0, None)] * (2 * N)
              + [(smin, smin)] + [(smin, CAP)] * (N - 1) + [(smin, CAP)])
    r = linprog(cvec, A_eq=A, b_eq=b, bounds=bounds, method="highs")
    return r.fun if r.status == 0 else np.nan


# ----------------------------- Lorenz-style runs -----------------------------
import os, time, warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
P = sys.modules[__name__]      # the shared functions above live in this same file
warnings.filterwarnings("ignore")
CASES = {"default (min 10%, 6 kW)": (0.10, 6.0), "min charge 20%": (0.20, 6.0), "power cap 5.12 kW": (0.10, 5.12),
         "min 20% and 5.12 kW": (0.20, 5.12)}

def soc_at_peak_start(net, price, floors, peak):
    """same logic as P.simulate; returns the mean state of charge (kWh) at the first hour of each peak window"""
    soc = P.smin; starts = []
    for t in range(P.N):
        if peak[t] and (t == 0 or not peak[t - 1]):
            starts.append(soc)
        if net[t] < 0:
            c = min(-net[t], P.PMAX, (P.CAP - soc) / P.ETA); soc += c * P.ETA
        else:
            fl = P.smin if (floors is None or peak[t]) else floors[t]
            x = min(net[t], P.PMAX, max(0.0, (soc - fl) * P.ETA)); soc -= x / P.ETA
    return float(np.mean(starts))

def run_home(h):
    t0 = time.time()
    LD, kwh = P.load_hourly(h)
    load = np.concatenate([P.load_for(pd.Timestamp(x).date(), LD) for x in P.days])
    price = P.prices(*P.SCEN["base"]); peak = price == P.P_PEAK; nps, npe = P.peak_runs(peak)
    net = load - P.pv
    rows = []
    for name, (smin_frac, pmax) in CASES.items():
        P.smin, P.PMAX = smin_frac * P.CAP, pmax
        c0 = np.where(net > 0, price * np.clip(net, 0, None), -P.PEXP * np.clip(-net, 0, None)).sum()
        r = {"house": h, "case": name, "kWh_per_day": round(kwh, 1), "no_battery": c0 * P.ann,
             "baseline": P.simulate(net, price).sum() * P.ann,
             "peak_only": P.simulate(net, price, np.full(P.N, P.CAP)).sum() * P.ann}
        for col in ("persistence", "lstm", "ghi_era5"):
            r["v2_" + col] = P.simulate(net, price, P.v2_floors(load - P.pvf(col), nps, npe)).sum() * P.ann
        r["optimum"] = P.optimum(net, price) * P.ann
        if name.startswith("default"):
            r["soc_peak_baseline"] = soc_at_peak_start(net, price, None, peak)
            r["soc_peak_v2"] = soc_at_peak_start(net, price, P.v2_floors(load - P.pvf("lstm"), nps, npe), peak)
        rows.append(r)
    P.smin, P.PMAX = 0.10 * P.CAP, 6.0
    return rows, time.time() - t0

if __name__ == "__main__":
    print(f"Homes {len(HOMES)}, {len(CASES)} cases each. Progress line per home. Do NOT press Ctrl+C.", flush=True)
    allr = []
    with ProcessPoolExecutor(max_workers=3) as ex:
        for rows, sec in ex.map(run_home, HOMES):
            allr += rows
            print(f"House{rows[0]['house']:>2} done ({sec:3.0f}s)", flush=True)
    df = pd.DataFrame(allr); df.to_csv(P.HERE / ("precon_lorenz_results" + P.TAG + ".csv"), index=False)
    L = [f"PEAK-ONLY HEURISTIC COMPARATOR AND SENSITIVITIES, {df.house.nunique()} PRECON homes, {P.n_days} test days, base peak hours, PV {P.PDC} kWp x {P.PR}. Rs per year per home.",
         "peak-only = discharge only inside the peak window, no forecast (what Lorenz scenarios B/C reduce to on a two-price tariff, without overflow prevention)."]
    ctrl = [("baseline", "baseline rule"), ("peak_only", "peak-only rule"), ("v2_persistence", "rule v2 + persistence"),
            ("v2_lstm", "rule v2 + LSTM"), ("v2_ghi_era5", "rule v2 + perfect")]
    for name in CASES:
        d = df[df.case == name]; sav = d.no_battery - d.optimum
        L += ["", f"--- {name} ---", f"battery saving at the optimum: median {sav.median():,.0f}"]
        for c, lab in ctrl:
            pct = 100 * (d.no_battery - d[c]) / sav; g = d.baseline - d[c]
            L.append(f"  {lab:24s} median {pct.median():5.1f}% of opt (quartiles {pct.quantile(.25):.1f}-{pct.quantile(.75):.1f}); gain vs baseline mean {g.mean():7,.0f}, median {g.median():6,.0f}, better in {int((g > 0).sum())}/{len(g)}")
        g = d.peak_only - d.v2_lstm
        L.append(f"  rule v2 + LSTM vs peak-only: mean {g.mean():,.0f} Rs/yr (positive = v2 better), better in {int((g > 0).sum())}/{len(g)} homes")
    d = df[df.case.str.startswith("default")].copy(); d["tert"] = pd.qcut(d.kWh_per_day, 3, labels=["low use", "mid use", "high use"])
    L += ["", "--- default case by daily use ---"]
    for t, g in d.groupby("tert", observed=True):
        sav = g.no_battery - g.optimum
        L.append(f"  {t:8s} ({g.kWh_per_day.min():.0f}-{g.kWh_per_day.max():.0f} kWh/day): baseline {100*((g.no_battery-g.baseline)/sav).median():.1f}%, peak-only {100*((g.no_battery-g.peak_only)/sav).median():.1f}%, "
                 f"v2+LSTM {100*((g.no_battery-g.v2_lstm)/sav).median():.1f}% of opt; gain peak-only {(g.baseline-g.peak_only).mean():,.0f}, v2+LSTM {(g.baseline-g.v2_lstm).mean():,.0f}; "
                 f"charge at peak start (kWh of 10.24): baseline {g.soc_peak_baseline.mean():.2f}, rule v2 {g.soc_peak_v2.mean():.2f}")
    (P.HERE / ("precon_lorenz_summary" + P.TAG + ".txt")).write_text("\n".join(L), encoding="utf-8")
    print("\n" + "\n".join(L)); print("\nDONE. Paste the text above here (also saved as precon_lorenz_summary.txt).")