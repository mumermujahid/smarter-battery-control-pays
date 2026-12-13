# MPC test on the high-use PRECON homes: rule v2 + LSTM vs receding-horizon MPC vs probabilistic MPC vs perfect-foresight optimum.
# Run:  C:\Python314\python.exe sim_mpc_precon.py      (about 20-40 minutes; one progress line per finished home; do NOT press Ctrl+C)
# Needs sim_precon.py in the same folder. Writes mpc_precon_results.csv and mpc_precon_summary.txt.
import os, time, warnings
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.optimize import linprog
import sim_precon as P
from sim_precon import (N, n_days, days, ann, pv, pvf, prices, peak_runs, v2_floors, simulate, optimum,
                        load_hourly, load_for, CAP, PMAX, ETA, DEG, PEXP, P_OFF, P_PEAK, PDC, PR, smin, SCEN, F, HERE)
warnings.filterwarnings("ignore")

HOMES = [4, 7, 15, 16, 19, 26, 28, 31, 34, 40]
if os.environ.get("MPC_HOMES"):
    HOMES = [int(x) for x in os.environ["MPC_HOMES"].split(",")]
SCENARIOS = os.environ.get("MPC_SCEN", "base").split(",")
H, K, POOL = 30, 5, 60
VT = ETA * P_OFF - DEG
ghi_true = F["ghi_era5"].to_numpy()
ghi_lstm = F["lstm"].to_numpy()
ERR = (ghi_true - ghi_lstm).reshape(n_days, 24)

def solve_plan(net, price, soc0):
    """net: (K, h) net load in each scenario (first hour identical); returns (charge, discharge) for hour 0.
    Variables per scenario: charge, discharge, import, export, soc(h+1). Hour-0 actions shared by all scenarios."""
    Kk, h = net.shape
    nv = 4 * h + h + 1
    I, Z = sp.identity(h, format="csr"), sp.csr_matrix((h, h))
    S = sp.diags([-np.ones(h), np.ones(h)], [0, 1], shape=(h, h + 1), format="csr")
    A1 = sp.vstack([sp.hstack([-I, I, I, -I, sp.csr_matrix((h, h + 1))]),
                    sp.hstack([-ETA * I, I / ETA, Z, Z, S])]).tocsr()
    A = sp.block_diag([A1] * Kk, format="csr")
    b = np.concatenate([np.concatenate([net[k], np.zeros(h)]) for k in range(Kk)])
    if Kk > 1:
        rows = []
        for k in range(1, Kk):
            for off in (0, h):                              # charge[0] and discharge[0]
                r = sp.lil_matrix((1, nv * Kk))
                r[0, off] = 1
                r[0, k * nv + off] = -1
                rows.append(r)
        A = sp.vstack([A] + rows).tocsr()
        b = np.concatenate([b, np.zeros(len(rows))])
    cvec1 = np.concatenate([np.zeros(h), np.full(h, DEG), price, np.full(h, -PEXP), np.zeros(h), [-VT]])
    cvec = np.concatenate([cvec1] * Kk) / Kk
    bounds = []
    for k in range(Kk):
        cmax = np.minimum(PMAX, np.clip(-net[k], 0, None))
        bounds += ([(0, m) for m in cmax] + [(0, PMAX)] * h + [(0, None)] * (2 * h)
                   + [(soc0, soc0)] + [(smin, CAP)] * h)
    r = linprog(cvec, A_eq=A, b_eq=b, bounds=bounds, method="highs")
    if r.status != 0:
        return 0.0, 0.0
    return float(r.x[0]), float(r.x[h])

def mpc(load, price, pv_fc, mode):
    """mode 'det': one forecast; mode 'scen': K scenarios from the forecast plus past errors.
    Hour 0 uses the measured net load (actual PV known at the start of the hour); later hours use the forecast."""
    rng = np.random.default_rng(7)
    soc, cost = smin, np.zeros(N)
    for t in range(N):
        h = min(H, N - t)
        d = t // 24
        net_now = load[t] - pv[t]
        if mode == "scen" and d >= 7:
            pool = np.arange(max(0, d - POOL), d)
            picks = rng.choice(pool, K)
            ghis = []
            for j in picks:
                g = ghi_lstm[t:t + h] + ERR[j][(np.arange(t, t + h)) % 24]
                ghis.append(np.clip(g, 0, None))
            pvs = [np.minimum(6.0, PDC * g / 1000 * PR) for g in ghis]
        else:
            pvs = [pv_fc[t:t + h]]
        net = np.array([load[t:t + h] - p for p in pvs])
        net[:, 0] = net_now
        c0, x0 = solve_plan(net, price[t:t + h], soc)
        if net_now < 0:
            c = min(c0, -net_now, PMAX, (CAP - soc) / ETA)
            soc += c * ETA
            cost[t] = -PEXP * (-net_now - c)
        else:
            x = min(x0, net_now, PMAX, max(0.0, (soc - smin) * ETA))
            soc -= x / ETA
            cost[t] = price[t] * (net_now - x) + DEG * x
    return cost


def run_home(args):
    h, s = args
    t0 = time.time()
    LD, kwh_day = load_hourly(h)
    load = np.concatenate([load_for(pd.Timestamp(x).date(), LD) for x in days])
    win, summ = SCEN[s]
    price = prices(win, summ)
    nps, npe = peak_runs(price == P_PEAK)
    net = load - pv
    c0 = np.where(net > 0, price * np.clip(net, 0, None), -PEXP * np.clip(-net, 0, None)).sum()
    out = {"house": h, "scenario": s, "kWh_per_day": round(kwh_day, 1), "no_battery": c0 * ann,
           "baseline": simulate(net, price).sum() * ann,
           "rule_v2_lstm": simulate(net, price, v2_floors(load - pvf("lstm"), nps, npe)).sum() * ann}
    out["mpc_lstm"] = mpc(load, price, pvf("lstm"), "det").sum() * ann
    out["mpc_perfect"] = mpc(load, price, pv, "det").sum() * ann
    out["pmpc_lstm"] = mpc(load, price, pvf("lstm"), "scen").sum() * ann
    out["optimum"] = optimum(net, price) * ann
    return out, time.time() - t0

def summarise(df):
    L = [f"MPC test on {df.house.nunique()} high-use PRECON homes ({n_days} test days), PV {PDC} kWp x PR {PR} (placeholder), real Islamabad forecasts. "
         f"MPC horizon {H} h, end value Rs {VT:.1f}/kWh, grid charging off. Rs per year per home."]
    for s in df.scenario.unique():
        d = df[df.scenario == s]
        sav = d.no_battery - d.optimum
        pct = lambda c: 100 * (d.no_battery - d[c]) / sav
        L += ["", f"--- {s} ---", f"battery saving at the optimum: median {sav.median():,.0f} Rs/yr",
              f"{'controller':28s} {'median % of opt':>16s} {'mean gain vs baseline':>22s}"]
        for c, lab in [("baseline", "baseline rule"), ("rule_v2_lstm", "rule v2 + LSTM"), ("mpc_lstm", "MPC + LSTM"),
                       ("pmpc_lstm", "probabilistic MPC + LSTM"), ("mpc_perfect", "MPC + perfect")]:
            L.append(f"{lab:28s} {pct(c).median():15.1f}% {(d.baseline - d[c]).mean():22,.0f}")
        rng = np.random.default_rng(1)
        for a, b, lab in [("mpc_lstm", "rule_v2_lstm", "MPC + LSTM vs rule v2 + LSTM"),
                          ("pmpc_lstm", "mpc_lstm", "probabilistic MPC vs MPC (both LSTM)"),
                          ("pmpc_lstm", "rule_v2_lstm", "probabilistic MPC vs rule v2 + LSTM")]:
            g = (d[b] - d[a]).to_numpy()
            bm = [rng.choice(g, len(g)).mean() for _ in range(5000)]
            L.append(f"{lab}: mean {g.mean():,.0f} (positive = first is better), interval across homes "
                     f"[{np.percentile(bm, 2.5):,.0f}, {np.percentile(bm, 97.5):,.0f}], first better in {int((g > 0).sum())}/{len(g)} homes")
    return "\n".join(L)

if __name__ == "__main__":
    jobs = [(h, s) for s in SCENARIOS for h in HOMES]
    print(f"{len(jobs)} jobs (homes x scenarios), {n_days} test days. Progress line per finished job. Do NOT press Ctrl+C.", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=3) as ex:
        for r, sec in ex.map(run_home, jobs):
            rows.append(r)
            sv = r["no_battery"] - r["optimum"]
            print(f"House{r['house']:>2} [{r['scenario']}] {sec:4.0f}s  baseline {100*(r['no_battery']-r['baseline'])/sv:5.1f}%  "
                  f"v2+LSTM {100*(r['no_battery']-r['rule_v2_lstm'])/sv:5.1f}%  MPC+LSTM {100*(r['no_battery']-r['mpc_lstm'])/sv:5.1f}%  "
                  f"probMPC {100*(r['no_battery']-r['pmpc_lstm'])/sv:5.1f}%", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(HERE / ("mpc_precon_results" + P.TAG + ".csv"), index=False)
    txt = summarise(df)
    (HERE / ("mpc_precon_summary" + P.TAG + ".txt")).write_text(txt, encoding="utf-8")
    print("\n" + txt)
    print("\nDONE. Paste the text above here.")