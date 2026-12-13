# PRECON multi-home test: baseline rule vs rule v2 (+ forecasts) vs perfect-foresight optimum, 31 Pakistani homes.
# Run in the terminal:  C:\Python314\python.exe sim_precon.py        (takes roughly 15-30 minutes; prints one line per home)
# Do NOT press Ctrl+C. Writes precon_results.csv and precon_summary.txt next to this script.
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
if os.environ.get("PRECON_DAYS"):
    keep = sorted(F["date"].unique())[:int(os.environ["PRECON_DAYS"])]
    F = F[F["date"].isin(keep)].reset_index(drop=True)
if os.environ.get("TEST_FROM"):                    # keep only the final test slice (e.g. 2025-11-01), annualised by 365/n_days
    F = F[F["date"] >= os.environ["TEST_FROM"]].reset_index(drop=True)
TAG = os.environ.get("OUT_TAG", "")                 # suffix for every output file, so earlier results are not overwritten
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

def run_home(h):
    t0 = time.time()
    LD, kwh_day = load_hourly(h)
    load = np.concatenate([load_for(pd.Timestamp(x).date(), LD) for x in days])
    rows = []
    for s, (win, summ) in SCEN.items():
        price = prices(win, summ); peak = price == P_PEAK; nps, npe = peak_runs(peak)
        net = load - pv
        c0 = np.where(net > 0, price * np.clip(net, 0, None), -PEXP * np.clip(-net, 0, None)).sum()
        cb = simulate(net, price).sum()
        out = {"house": h, "scenario": s, "kWh_per_day": round(kwh_day, 1), "no_battery": c0 * ann, "baseline": cb * ann}
        for col in ("persistence", "lstm", "ghi_era5"):
            out["v2_" + col] = simulate(net, price, v2_floors(load - pvf(col), nps, npe)).sum() * ann
        out["optimum"] = optimum(net, price) * ann
        rows.append(out)
    return h, rows, time.time() - t0

def summarise(df):
    L = [f"PRECON multi-home test: {df.house.nunique()} Pakistani homes (load 2018-19 mapped onto the {n_days}-day test calendar), "
         f"PV {PDC} kWp x PR {PR} (placeholder), real Islamabad forecasts, Rs per year per home."]
    for s in SCEN:
        d = df[df.scenario == s].copy()
        sav = d.no_battery - d.optimum
        pct = lambda col: 100 * (d.no_battery - d[col]) / sav
        L += ["", f"--- {s} ---",
              f"battery saving vs no battery (optimum): median {sav.median():,.0f}  [min {sav.min():,.0f}, max {sav.max():,.0f}] Rs/yr",
              f"baseline rule: median {pct('baseline').median():.1f}% of optimum (quartiles {pct('baseline').quantile(.25):.1f} to {pct('baseline').quantile(.75):.1f})"]
        for col, lab in [("v2_persistence", "rule v2 + persistence"), ("v2_lstm", "rule v2 + LSTM"), ("v2_ghi_era5", "rule v2 + perfect")]:
            g = d.baseline - d[col]
            L.append(f"{lab:24s}: median {pct(col).median():.1f}% of opt; gain vs baseline mean {g.mean():,.0f}, median {g.median():,.0f}, "
                     f"homes better {int((g > 0).sum())}/{len(g)}")
        g = d.baseline - d.v2_lstm
        rng = np.random.default_rng(1)
        bm = [rng.choice(g.to_numpy(), len(g)).mean() for _ in range(5000)]
        L.append(f"rule v2 + LSTM gain vs baseline, mean {g.mean():,.0f}, 95% interval across homes [{np.percentile(bm, 2.5):,.0f}, {np.percentile(bm, 97.5):,.0f}]")
        gap = d.baseline - d.optimum
        L.append(f"gap baseline to optimum: median {gap.median():,.0f}, max {gap.max():,.0f} Rs/yr")
        d["tert"] = pd.qcut(d.kWh_per_day, 3, labels=["low use", "mid use", "high use"])
        for tname, gg in d.groupby("tert", observed=True):
            L.append(f"  {tname:8s} ({gg.kWh_per_day.min():.0f}-{gg.kWh_per_day.max():.0f} kWh/day): battery saving {(gg.no_battery - gg.optimum).median():,.0f}, "
                     f"baseline {100 * ((gg.no_battery - gg.baseline) / (gg.no_battery - gg.optimum)).median():.1f}% of opt, v2+LSTM gain {(gg.baseline - gg.v2_lstm).median():,.0f}")
    return "\n".join(L)

if __name__ == "__main__":
    print(f"Homes: {len(HOMES)}  test days: {n_days}. Progress lines appear as each home finishes. Do NOT press Ctrl+C.", flush=True)
    allrows = []
    with ProcessPoolExecutor(max_workers=3) as ex:
        for h, rows, sec in ex.map(run_home, HOMES):
            allrows += rows
            b = [r for r in rows if r["scenario"] == "base"][0]
            sv = b["no_battery"] - b["optimum"]
            print(f"House{h:>2} done in {sec:4.0f}s  battery saving {sv:7,.0f}  baseline {100*(b['no_battery']-b['baseline'])/sv:5.1f}% of opt  v2+LSTM gain {b['baseline']-b['v2_lstm']:7,.0f}", flush=True)
    df = pd.DataFrame(allrows)
    df.to_csv(HERE / ("precon_results" + TAG + ".csv"), index=False)
    txt = summarise(df)
    (HERE / ("precon_summary" + TAG + ".txt")).write_text(txt, encoding="utf-8")
    print("\n" + txt)
    print("\nDONE. Paste the text above (or precon_summary.txt) here.")