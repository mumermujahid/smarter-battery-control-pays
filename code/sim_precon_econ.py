# Per-home battery economics on the 31 PRECON homes (10-year NPV, payback, break-even price), baseline rule vs rule v2 + LSTM.
# Run:  C:\Python314\python.exe sim_precon_econ.py     (a few minutes; do NOT press Ctrl+C). Needs sim_precon.py in the same folder.
# PEAK HOURS (change here when you have the schedule for this year): winter window, other = summer window.
PEAK_WINTER = (17, 21)       # winter 17:00-21:00 (months set in sim_precon.py: WINTER_MONTHS)
PEAK_OTHER = (18, 23)        # summer 18:00-23:00
# ---------------------------------------------------------------------------------------------------------------
import os, time, itertools, warnings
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
PRICE_BATT = 525_000
CAP0, PMAX, ETA = P.CAP, P.PMAX, P.ETA
P_PEAK, P_OFF = P.P_PEAK, P.P_OFF
PV_DEGR, YB = 0.005, 10
BASE = dict(g=0.05, d=0.12, ex=8.13, bf=1.0, fade=0.02)
GRID = {"base case": {}, "tariff growth 0%": dict(g=0.0), "tariff growth 10%": dict(g=0.10),
        "export Rs 5": dict(ex=5.0), "export Rs 11": dict(ex=11.0), "battery price -20%": dict(bf=0.8),
        "battery price +20%": dict(bf=1.2), "discount 8%": dict(d=0.08), "discount 16%": dict(d=0.16)}
FADES = [0.02]                               # battery capacity loss per year (base)

def pvt(col, f):
    return np.minimum(6.0, P.PDC * P.F[col].to_numpy() / 1000 * P.PR * f)

def flows(net, cap, floors, peak):
    smin = 0.10 * cap
    soc = smin
    imp, exp = np.zeros(P.N), np.zeros(P.N)
    for t in range(P.N):
        if net[t] < 0:
            c = min(-net[t], PMAX, (cap - soc) / ETA)
            soc += c * ETA
            exp[t] = -net[t] - c
        else:
            fl = smin if (floors is None or peak[t]) else floors[t]
            x = min(net[t], PMAX, max(0.0, (soc - fl) * ETA))
            soc -= x / ETA
            imp[t] = net[t] - x
    return imp, exp

def split(imp, exp, peak):
    return float(imp[peak].sum()), float(imp[~peak].sum()), float(exp.sum())

def one_home(h):
    t0 = time.time()
    LD, kwh = P.load_hourly(h)
    load = np.concatenate([P.load_for(pd.Timestamp(x).date(), LD) for x in P.days])
    price = P.prices(*P.SCEN["custom"])
    peak = price == P_PEAK
    nps, npe = P.peak_runs(peak)
    ann = P.ann
    out = {"nob": [], "base": {f: [] for f in FADES}, "v2": {f: [] for f in FADES}}
    for t in range(YB):
        f = 1 - PV_DEGR * t
        pv = pvt("ghi_era5", f)
        net = load - pv
        out["nob"].append(split(np.clip(net, 0, None), np.clip(-net, 0, None), peak))
        for fade in FADES:
            cap = CAP0 * (1 - fade * t)
            P.CAP, P.smin = cap, 0.10 * cap
            out["base"][fade].append(split(*flows(net, cap, None, peak), peak))
            floors = P.v2_floors(load - pvt("lstm", f), nps, npe)
            out["v2"][fade].append(split(*flows(net, cap, floors, peak), peak))
    P.CAP, P.smin = CAP0, 0.10 * CAP0
    return h, kwh, out, time.time() - t0, ann

def bill(sp, t, g, ex, ann):
    ip, io, e = sp
    return ((P_PEAK * ip + P_OFF * io) * (1 + g) ** t - ex * e) * ann

def evaluate(out, ctrl, fade, g, d, ex, bf, ann):
    sav = np.array([bill(out["nob"][t], t, g, ex, ann) - bill(out[ctrl][fade][t], t, g, ex, ann) for t in range(YB)])
    cost = PRICE_BATT * bf
    cum = np.cumsum(sav)
    pb = np.nan
    if cum[-1] >= cost:
        k = int(np.argmax(cum >= cost)); prev = cum[k - 1] if k > 0 else 0.0
        pb = k + (cost - prev) / sav[k]
    disc = sum(s / (1 + d) ** (i + 1) for i, s in enumerate(sav))
    return sav[0], pb, disc - cost, disc

if __name__ == "__main__":
    print(f"Peak hours used: winter {PEAK_WINTER} (Nov-Mar), summer {PEAK_OTHER} (Apr-Oct). Homes {len(HOMES)}. Do NOT press Ctrl+C.", flush=True)
    res = {}
    with ProcessPoolExecutor(max_workers=3) as ex:
        for h, kwh, out, sec, ann in ex.map(one_home, HOMES):
            res[h] = (kwh, out, ann)
            s1 = evaluate(out, "v2", 0.02, **{"g": .05, "d": .12, "ex": 8.13, "bf": 1.0}, ann=ann)[0]
            print(f"House{h:>2} done ({sec:3.0f}s)  kWh/day {kwh:4.1f}  year-1 battery saving (rule v2 + LSTM) Rs {s1:,.0f}", flush=True)
    meta = pd.read_csv(P.HERE / "Metadata.csv") if (P.HERE / "Metadata.csv").exists() else None
    rows = []
    for h, (kwh, out, ann) in res.items():
        for gname, over in GRID.items():
            q = {**BASE, **over}
            for ctrl, lab in [("base", "baseline rule"), ("v2", "rule v2 + LSTM")]:
                s1, pb, npv, disc = evaluate(out, ctrl, q["fade"], q["g"], q["d"], q["ex"], q["bf"], ann)
                rows.append(dict(house=h, kWh_per_day=kwh, case=gname, controller=lab, saving_y1=s1, payback=pb, npv10=npv,
                                 breakeven_price=disc))
    R = pd.DataFrame(rows)
    R.to_csv(P.HERE / ("precon_econ_all" + P.TAG + ".csv"), index=False)
    L = [f"PER-HOME BATTERY ECONOMICS, {len(HOMES)} PRECON homes (load 2018-19 mapped onto 2025-26), PV {P.PDC} kWp x {P.PR} (placeholder), "
         f"Dyness 10.24 kWh at Rs {PRICE_BATT:,} (battery only), A-1 ToU 46.85/34.53, peak hours winter {PEAK_WINTER}, other {PEAK_OTHER}.",
         f"Base: tariff growth {BASE['g']:.0%}/yr, discount {BASE['d']:.0%}, export Rs {BASE['ex']}/kWh, battery capacity loss {BASE['fade']:.0%}/yr, "
         f"PV loss {PV_DEGR:.1%}/yr, 10-year horizon. Not included: installation, fixed charges, backup value in load shedding, replacement. "
         "Saving = bill with PV only minus bill with PV and battery (degradation cost not counted as cash; it is the battery price).", ""]
    for gname in GRID:
        L.append(f"--- {gname} ---")
        for lab in ["baseline rule", "rule v2 + LSTM"]:
            d = R[(R.case == gname) & (R.controller == lab)]
            L.append(f"  {lab:15s}: 10-yr NPV median Rs {d.npv10.median():>9,.0f} [min {d.npv10.min():,.0f}, max {d.npv10.max():,.0f}]; "
                     f"NPV>0 in {int((d.npv10 > 0).sum())}/{len(d)} homes; payback within 10 yrs in {int(d.payback.notna().sum())}/{len(d)}; "
                     f"year-1 saving median Rs {d.saving_y1.median():,.0f}; break-even price median Rs {d.breakeven_price.median():,.0f}")
    L += ["", "--- base case by daily use (rule v2 + LSTM) ---"]
    b = R[(R.case == "base case") & (R.controller == "rule v2 + LSTM")].copy()
    b["group"] = pd.qcut(b.kWh_per_day, 3, labels=["low use", "mid use", "high use"])
    for gname, gg in b.groupby("group", observed=True):
        L.append(f"  {gname:8s} ({gg.kWh_per_day.min():.0f}-{gg.kWh_per_day.max():.0f} kWh/day, n={len(gg)}): year-1 saving median Rs {gg.saving_y1.median():,.0f}; "
                 f"NPV10 median Rs {gg.npv10.median():,.0f}; payback within 10 yrs in {int(gg.payback.notna().sum())}/{len(gg)}; break-even price median Rs {gg.breakeven_price.median():,.0f}")
    L += ["", "per home, base case (rule v2 + LSTM): house, kWh/day, year-1 saving, payback (yrs), NPV10, break-even price"]
    for _, r in b.sort_values("kWh_per_day").iterrows():
        pbs = "none" if np.isnan(r.payback) else f"{r.payback:.1f}"
        L.append(f"  House{int(r.house):>2}  {r.kWh_per_day:5.1f}  {r.saving_y1:8,.0f}  {pbs:>5}  {r.npv10:10,.0f}  {r.breakeven_price:9,.0f}")
    (P.HERE / ("precon_econ_summary" + P.TAG + ".txt")).write_text("\n".join(L), encoding="utf-8")
    print("\n" + "\n".join(L))
    print("\nDONE. Paste the text above here (also saved as precon_econ_summary.txt).")