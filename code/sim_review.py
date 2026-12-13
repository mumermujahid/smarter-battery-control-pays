# Reviewer-response experiments for the PV-battery paper (all 31 PRECON homes). Needs sim_precon.py in the same folder.
# Usage:  C:\Python314\python.exe sim_review.py main info ageing gcmap decmap loss outage subhourly mpc
#   (any subset, in any order; each experiment writes review_<name>.csv and review_<name>.txt next to this script)
# Settings through environment variables (all optional):
#   FC_FILE     forecast CSV (date,hour,ghi_era5,persistence,nwp_raw,lgbm,lstm), read by sim_precon.py. Use the LAHORE file for the primary case.
#   VAL_END     last validation date, default 2025-10-31 (days up to this date tune; later days are the final test)
#   DELTA       equivalence margin in Rs/yr (default max(250, 1% of median battery saving))
#   IMPUTE_ZEROS=1  treat runs of exact-zero 1-min readings (>= 15 min) as missing (outage artefact), not as zero demand
#   LOSS_MAP    optional CSV with columns stage,p_frac,eta (stage = pv or batt) exported from the Simulink loss map
#   PV5_FILE    optional CSV (column pv_kw, 5-min, measured PV from a real site) used for the sub-hourly variability test
#   PRECON_HOMES, PRECON_DIR  as in sim_precon.py
import os, sys, time, calendar, warnings
from concurrent.futures import ProcessPoolExecutor
from datetime import date
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.optimize import linprog
import sim_precon as S
from sim_precon import (F, days, n_days, N, dts, pv, pvf, prices, peak_runs, v2_floors, HOMES, SCEN, PRECON_DIR, HERE,
                        CAP, PMAX, ETA, DEG, PEXP, P_PEAK, P_OFF, PDC, PR, smin, WINTER_MONTHS)
warnings.filterwarnings("ignore")

VAL_END = pd.Timestamp(os.environ.get("VAL_END", "2025-10-31"))
DAY_DATES = pd.to_datetime(pd.Series(days))
VAL_DAYS = int((DAY_DATES <= VAL_END).sum())
if VAL_DAYS in (0, n_days):
    VAL_DAYS = n_days // 4
VA, TA = 0, VAL_DAYS * 24                          # validation slice [VA,TA), test slice [TA,N)
MON = dts.dt.month.to_numpy()
BASE = SCEN["base"]
DIM = [calendar.monthrange(2023, m)[1] for m in range(1, 13)]   # non-leap year, 365 days

# ------------------------------------------------------------------ generic helpers
def month_vec(cost, mon, spd=24):
    """Annualise a cost series by calendar-month weighting: mean daily cost of each month x days in that month.
    Returns 12 monthly totals (sum = annual cost). Months absent from the slice get the mean daily cost of the slice."""
    cost, mon = np.asarray(cost), np.asarray(mon)
    tot_days = len(cost) / spd
    mean_day = cost.sum() / tot_days
    out = np.empty(12)
    for m in range(1, 13):
        k = mon == m
        out[m - 1] = (cost[k].sum() / (k.sum() / spd) if k.any() else mean_day) * DIM[m - 1]
    return out

def boot2(D, n=4000, seed=1):
    """Two-way cluster bootstrap of the mean paired annual difference. D: homes x 12 months (monthly totals of A-B)."""
    rng = np.random.default_rng(seed)
    H, M = D.shape
    out = np.empty(n)
    for i in range(n):
        hi, mi = rng.integers(0, H, H), rng.integers(0, M, M)
        out[i] = D[np.ix_(hi, mi)].sum(axis=1).mean() * 12 / M
    return out

def compare(name, DA, DB, delta, positive="first better"):
    """DA, DB: homes x 12 monthly cost totals of controllers A, B. Difference g = cost_B - cost_A (positive: A cheaper)."""
    D = DB - DA
    g = D.sum(axis=1)
    b = boot2(D)
    lo95, hi95, lo90, hi90 = np.percentile(b, [2.5, 97.5, 5, 95])
    if lo90 > delta: verdict = "A better by more than the margin"
    elif hi90 < -delta: verdict = "A worse by more than the margin"
    elif lo90 > -delta and hi90 < delta: verdict = f"equivalent within +/-Rs {delta:,.0f}"
    elif lo95 > 0: verdict = "A better, but not shown to exceed the margin"
    elif hi95 < 0: verdict = "A worse, but not shown to exceed the margin"
    else: verdict = "inconclusive"
    return (f"{name}: mean {g.mean():,.0f} Rs/yr [95% {lo95:,.0f}, {hi95:,.0f}] (homes x months bootstrap), median across homes "
            f"{np.median(g):,.0f}, A cheaper in {int((g > 0).sum())}/{len(g)} homes; 90% [{lo90:,.0f}, {hi90:,.0f}] vs margin +/-{delta:,.0f}: {verdict}")

def load_fine(h, minutes):
    """Load for home h as dict day -> array of 1440/minutes values (kW). IMPUTE_ZEROS=1 removes exact-zero runs >= 15 min."""
    d = pd.read_csv(PRECON_DIR / f"House{h}.csv", usecols=["Date_Time", "Usage_kW"], parse_dates=["Date_Time"])
    d = d.dropna().drop_duplicates("Date_Time").set_index("Date_Time")["Usage_kW"]
    if os.environ.get("IMPUTE_ZEROS") == "1":
        z = (d == 0)
        run = z.ne(z.shift()).cumsum()
        long = z & (z.groupby(run).transform("size") >= 15)
        d = d.mask(long)
    s = d.resample(f"{minutes}min").mean()
    full = pd.date_range("2018-06-01", "2019-05-31 23:59", freq=f"{minutes}min")
    s = s.reindex(full).interpolate(limit=6 * 60 // minutes)
    key = [s.index.hour, s.index.minute]
    s = s.fillna(s.groupby(key).transform("mean")).fillna(0.0)
    spd = 1440 // minutes
    return {t.date(): g.to_numpy() for t, g in s.groupby(s.index.normalize()) if len(g) == spd}, float(s.mean() * 24)

def load_for_gen(day, LD, spd):
    from datetime import timedelta
    yr = 2019 if day.month <= 5 else 2018
    try: anchor = date(yr, day.month, day.day)
    except ValueError: anchor = date(yr, day.month, 28)
    anchor = min(max(anchor, S.WIN0), S.WIN1)
    for k in (0, 1, -1, 2, -2, 3, -3):
        c = anchor + timedelta(days=k)
        if S.WIN0 <= c <= S.WIN1 and c.weekday() == day.weekday() and len(LD.get(c, [])) == spd:
            return LD[c]
    return LD[anchor]

def get_load(h, minutes=60):
    LD, kwh = load_fine(h, minutes)
    spd = 1440 // minutes
    return np.concatenate([load_for_gen(pd.Timestamp(x).date(), LD, spd) for x in days]), kwh

def hist_forecast(load, spd=24, weeks=4):
    """Simple historical load forecast: mean of the same slot on the previous `weeks` same-weekday days; first weeks use the
    slot mean of all earlier days (hour-of-day mean at the very start)."""
    n = len(load); D = n // spd
    L = load.reshape(D, spd)
    out = np.empty_like(L)
    for d in range(D):
        prev = [d - 7 * k for k in range(1, weeks + 1) if d - 7 * k >= 0]
        out[d] = L[prev].mean(axis=0) if prev else (L[:d].mean(axis=0) if d > 0 else L[0])
    return out.reshape(-1)

def noisy_load(load, sd=0.3, seed=5):
    rng = np.random.default_rng(seed)
    return np.clip(load * (1 + sd * rng.standard_normal(len(load))), 0, None)

# ------------------------------------------------------------------ generalised simulators
def prm(**kw):
    p = dict(cap=CAP, pmax=PMAX, eta=ETA, smin_frac=0.10, deg=DEG, pexp=PEXP, soc0=None, eta_fn=None)
    p.update(kw); return p

def sim(net, price, floors, p, dt=1.0, peak=None):
    """Baseline (floors=None) or rule v2 dispatch. Returns (cost per step, discharged kWh per step). dt in hours."""
    n = len(net); cap, pmax, eta, dg, pe = p["cap"], p["pmax"], p["eta"], p["deg"], p["pexp"]
    sm = p["smin_frac"] * cap; soc = sm if p["soc0"] is None else p["soc0"]; ef = p["eta_fn"]
    if peak is None: peak = price >= price.max() - 1e-9
    cost, dis = np.zeros(n), np.zeros(n)
    for t in range(n):
        x_net = net[t]
        if x_net < 0:
            e = ef(min(-x_net, pmax)) if ef else eta
            c = min(-x_net, pmax, (cap - soc) / (e * dt)); soc += c * e * dt
            cost[t] = -pe * (-x_net - c) * dt
        else:
            e = ef(min(x_net, pmax)) if ef else eta
            fl = sm if (floors is None or peak[t]) else max(sm, floors[t])
            x = min(x_net, pmax, max(0.0, (soc - fl) * e / dt)); soc -= x * dt / e
            cost[t] = (price[t] * (x_net - x) + dg * x) * dt; dis[t] = x * dt
    return cost, dis

def floors_gen(net_f, nps, npe, p, spd=24):
    """Rule v2 reserve floor (kWh) at every step. net_f = forecast net demand (kW), nps/npe = start/end index of next peak run."""
    cap, pmax, eta = p["cap"], p["pmax"], p["eta"]; sm = p["smin_frac"] * cap; dt = 24 / spd; n = len(net_f)
    s = np.clip(-net_f, 0, pmax) * dt; d = np.clip(net_f, 0, pmax) * dt
    cs, cd = np.concatenate([[0.0], np.cumsum(s)]), np.concatenate([[0.0], np.cumsum(d)])
    idx = np.arange(n)
    room = (cs[nps] - cs[idx]) * eta
    need = (cd[npe] - cd[nps]) / eta
    return np.minimum(np.clip(cap - room, sm, cap), np.minimum(cap, sm + need))

def opt_gen(net, price, p, dt=1.0, replay=False):
    """Perfect-foresight LP. Variables: charge, discharge, import, export (kW), soc (kWh, n+1 values).
    min sum dt*(deg*dis + price*imp - pexp*exp)  s.t.  net = imp - exp + chg - dis (each step),
    soc[t+1] = soc[t] + dt*(eta*chg - dis/eta), soc[0] = smin, smin <= soc <= cap (terminal soc >= smin), 0<=chg<=min(pmax, surplus),
    0<=dis<=pmax, imp,exp>=0. Grid charging is excluded (charge limited to PV surplus) unless p['gridcharge'] is set."""
    n = len(net); cap, pmax, eta, dg, pe = p["cap"], p["pmax"], p["eta"], p["deg"], p["pexp"]; sm = p["smin_frac"] * cap
    gc = p.get("gridcharge", False)
    I, Z = sp.identity(n, format="csr"), sp.csr_matrix((n, n))
    Sm = sp.diags([-np.ones(n), np.ones(n)], [0, 1], shape=(n, n + 1), format="csr")
    A = sp.vstack([sp.hstack([-I, I, I, -I, sp.csr_matrix((n, n + 1))]),
                   sp.hstack([-eta * dt * I, dt / eta * I, Z, Z, Sm])]).tocsr()
    b = np.concatenate([net, np.zeros(n)])
    cvec = np.concatenate([np.zeros(n), np.full(n, dg * dt), price * dt, np.full(n, -pe * dt), np.zeros(n + 1)])
    cmax = np.full(n, pmax) if gc else np.minimum(pmax, np.clip(-net, 0, None))
    bounds = ([(0, m) for m in cmax] + [(0, pmax)] * n + [(0, None)] * (2 * n) + [(sm, sm)] + [(sm, cap)] * n)
    r = linprog(cvec, A_eq=A, b_eq=b, bounds=bounds, method="highs")
    if r.status != 0: return (np.nan, None) if replay else np.nan
    return (r.fun, (r.x[:n], r.x[n:2 * n])) if replay else r.fun

def slice_ctx(scen="base", a=TA, b=N):
    win, summ = SCEN[scen]
    price = prices(win, summ)[a:b]
    peak_full = prices(win, summ) == P_PEAK
    return price, peak_full

def home_setup(h):
    load, kwh = get_load(h)
    return load, kwh

def table_row(h, kwh, **kw):
    r = {"house": h, "kWh_per_day": round(kwh, 1)}; r.update(kw); return r

# ------------------------------------------------------------------ experiment: main (all 31, test slice, month weighted)
def main_home(h):
    load, kwh = home_setup(h); out = {}; p = prm()
    rows = []
    for scen in SCEN:
        win, summ = SCEN[scen]; price_full = prices(win, summ); peak = price_full == P_PEAK; nps, npe = peak_runs(peak)
        a, b = TA, N
        net = load - pv; pr_ = price_full
        res = {"house": h, "scenario": scen, "kWh_per_day": round(kwh, 1)}
        nb = np.where(net > 0, pr_ * np.clip(net, 0, None), -PEXP * np.clip(-net, 0, None))
        res["no_battery"] = month_vec(nb[a:b], MON[a:b])
        res["baseline"] = month_vec(sim(net[a:b], pr_[a:b], None, p, peak=peak[a:b])[0], MON[a:b])
        for col in ("persistence", "lstm", "ghi_era5"):
            fl = v2_floors(load - pvf(col), nps, npe)
            res["v2_" + col] = month_vec(sim(net[a:b], pr_[a:b], fl[a:b], p, peak=peak[a:b])[0], MON[a:b])
        res["optimum"] = month_vec(np.array(_opt_cost(net[a:b], pr_[a:b], p)), MON[a:b])
        rows.append(res)
    return rows

def _opt_cost(net, price, p):
    """per-step optimum cost via LP replay (needed for monthly weighting)."""
    f, sol = opt_gen(net, price, p, replay=True)
    if sol is None: return np.full(len(net), np.nan)
    chg, dis = sol
    imp = np.clip(net - dis + chg, 0, None); exp = np.clip(-(net - dis + chg), 0, None)
    return price * imp - p["pexp"] * exp + p["deg"] * dis

def exp_main():
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=3) as ex: allr = [r for rows in ex.map(main_home, HOMES) for r in rows]
    L = [f"MAIN RESULT, test slice = day {VAL_DAYS + 1}..{n_days} ({n_days - VAL_DAYS} days), calendar-month weighted to 365 days. Rs/yr/home. Homes {len(HOMES)}."]
    flat = []
    for scen in SCEN:
        R = [r for r in allr if r["scenario"] == scen]
        M = {k: np.array([r[k] for r in R]) for k in ("no_battery", "baseline", "v2_persistence", "v2_lstm", "v2_ghi_era5", "optimum")}
        T = {k: v.sum(axis=1) for k, v in M.items()}
        sav = T["no_battery"] - T["optimum"]; delta = float(os.environ.get("DELTA", max(250.0, 0.01 * np.median(sav))))
        L += ["", f"--- {scen} ---  battery saving at optimum: median {np.median(sav):,.0f}; equivalence margin delta = Rs {delta:,.0f}/yr"]
        for k, lab in [("baseline", "baseline rule"), ("v2_persistence", "rule v2+persistence"), ("v2_lstm", "rule v2+LSTM"), ("v2_ghi_era5", "rule v2+perfect")]:
            L.append(f"{lab:22s} median {100 * np.median((T['no_battery'] - T[k]) / sav):5.1f}% of optimum, mean saving vs no battery {np.mean(T['no_battery'] - T[k]):,.0f}")
        L.append(compare("rule v2+LSTM vs baseline", M["v2_lstm"], M["baseline"], delta))
        L.append(compare("rule v2+persistence vs baseline", M["v2_persistence"], M["baseline"], delta))
        L.append(compare("rule v2+LSTM vs rule v2+persistence", M["v2_lstm"], M["v2_persistence"], delta))
        L.append(compare("rule v2+perfect vs rule v2+LSTM", M["v2_ghi_era5"], M["v2_lstm"], delta))
        for r in R: flat.append({"house": r["house"], "scenario": scen, **{k: float(r[k].sum()) for k in M}})
    pd.DataFrame(flat).to_csv(HERE / "review_main.csv", index=False)
    (HERE / "review_main.txt").write_text("\n".join(L), encoding="utf-8"); print("\n".join(L)); print(f"[{time.time() - t0:.0f}s]")
    return allr

# ------------------------------------------------------------------ experiment: information sets (comment 4)
def info_home(h):
    load, kwh = home_setup(h); p = prm()
    win, summ = BASE; price = prices(win, summ); peak = price == P_PEAK; nps, npe = peak_runs(peak)
    a, b = TA, N; net = load - pv; res = {"house": h}
    base_c, _ = sim(net[a:b], price[a:b], None, p, peak=peak[a:b]); res["baseline"] = month_vec(base_c, MON[a:b])
    Lsets = {"perfect_load": load, "hist_load": hist_forecast(load), "noisy_load": noisy_load(load)}
    for ln, Lf in Lsets.items():
        for fc in ("persistence", "lstm", "ghi_era5"):
            fl = v2_floors(Lf - pvf(fc), nps, npe)
            res[f"v2_{fc}_{ln}"] = month_vec(sim(net[a:b], price[a:b], fl[a:b], p, peak=peak[a:b])[0], MON[a:b])
    return res

def exp_info():
    with ProcessPoolExecutor(max_workers=3) as ex: R = list(ex.map(info_home, HOMES))
    M = {k: np.array([r[k] for r in R]) for k in R[0] if k != "house"}
    delta = float(os.environ.get("DELTA", 468.0))      # = max(250, 1% of the median battery saving) from the main run
    L = ["INFORMATION SETS for rule v2 (reserve floor built from forecast net load = load forecast - PV forecast); test slice, month weighted.",
         "perfect_load = true hourly load; hist_load = mean of the same hour on the previous 4 same-weekday days; noisy_load = true load x (1 + 0.3 N(0,1)).",
         "Realised dispatch always uses the true load. Rs/yr/home; positive = A cheaper."]
    for ln in ("perfect_load", "hist_load", "noisy_load"):
        L += ["", f"[{ln}]"]
        L.append(compare("v2+LSTM vs baseline", M[f"v2_lstm_{ln}"], M["baseline"], delta))
        L.append(compare("v2+persistence vs baseline", M[f"v2_persistence_{ln}"], M["baseline"], delta))
        L.append(compare("v2+LSTM vs v2+persistence", M[f"v2_lstm_{ln}"], M[f"v2_persistence_{ln}"], delta))
        L.append(compare("v2+perfect PV vs v2+LSTM", M[f"v2_ghi_era5_{ln}"], M[f"v2_lstm_{ln}"], delta))
    pd.DataFrame([{"house": r["house"], **{k: float(r[k].sum()) for k in r if k != "house"}} for r in R]).to_csv(HERE / "review_info.csv", index=False)
    (HERE / "review_info.txt").write_text("\n".join(L), encoding="utf-8"); print("\n".join(L))

# ------------------------------------------------------------------ MPC (comment 5): tuning on validation, test on test slice
def solve_plan(net, price, soc0, p, vt):
    Kk, h = net.shape; cap, pmax, eta, dg, pe = p["cap"], p["pmax"], p["eta"], p["deg"], p["pexp"]; sm = p["smin_frac"] * cap
    nv = 5 * h + 1
    I, Z = sp.identity(h, format="csr"), sp.csr_matrix((h, h))
    Sm = sp.diags([-np.ones(h), np.ones(h)], [0, 1], shape=(h, h + 1), format="csr")
    A1 = sp.vstack([sp.hstack([-I, I, I, -I, sp.csr_matrix((h, h + 1))]), sp.hstack([-eta * I, I / eta, Z, Z, Sm])]).tocsr()
    A = sp.block_diag([A1] * Kk, format="csr")
    b = np.concatenate([np.concatenate([net[k], np.zeros(h)]) for k in range(Kk)])
    if Kk > 1:
        rows = []
        for k in range(1, Kk):
            for off in (0, h):
                r = sp.lil_matrix((1, nv * Kk)); r[0, off] = 1; r[0, k * nv + off] = -1; rows.append(r)
        A = sp.vstack([A] + rows).tocsr(); b = np.concatenate([b, np.zeros(len(rows))])
    c1 = np.concatenate([np.zeros(h), np.full(h, dg), price, np.full(h, -pe), np.zeros(h), [-vt]])
    cvec = np.concatenate([c1] * Kk) / Kk
    bounds = []
    for k in range(Kk):
        cmax = np.minimum(pmax, np.clip(-net[k], 0, None))
        bounds += ([(0, m) for m in cmax] + [(0, pmax)] * h + [(0, None)] * (2 * h) + [(soc0, soc0)] + [(sm, cap)] * h)
    r = linprog(cvec, A_eq=A, b_eq=b, bounds=bounds, method="highs")
    return (float(r.x[0]), float(r.x[h])) if r.status == 0 else (0.0, 0.0)

def mpc_run(load, load_f, price, pv_true, pv_fc, err, a, b, H, K, vt_mult, mode, p, pool=60):
    """Receding-horizon MPC over steps [a,b). Hour 0 uses the measured net load; later hours use load_f (forecast) and pv_fc.
    mode 'scen' draws K PV scenarios = forecast + past forecast errors (the last `pool` days), 'det' uses the forecast only."""
    rng = np.random.default_rng(7); cap, pmax, eta, dg, pe = p["cap"], p["pmax"], p["eta"], p["deg"], p["pexp"]; sm = p["smin_frac"] * cap
    vt = vt_mult * (eta * P_OFF - dg); soc = sm; cost = np.zeros(b - a)
    for t in range(a, b):
        h = min(H, N - t); d = t // 24; net_now = load[t] - pv_true[t]
        if mode == "scen" and d >= 7:
            picks = rng.choice(np.arange(max(0, d - pool), d), K); pvs = []
            for j in picks:
                g = np.clip(pv_fc[t:t + h] + err[j][np.arange(t, t + h) % 24], 0, None); pvs.append(np.minimum(pmax, g))
        else: pvs = [pv_fc[t:t + h]]
        net = np.array([load_f[t:t + h] - q for q in pvs]); net[:, 0] = net_now
        c0, x0 = solve_plan(net, price[t:t + h], soc, p, vt)
        if net_now < 0:
            c = min(c0, -net_now, pmax, (cap - soc) / eta); soc += c * eta; cost[t - a] = -pe * (-net_now - c)
        else:
            x = min(x0, net_now, pmax, max(0.0, (soc - sm) * eta)); soc -= x / eta; cost[t - a] = price[t] * (net_now - x) + dg * x
    return cost

GRID_H, GRID_VT, GRID_K = [24, 36, 48], [0.0, 0.5, 1.0], [3, 5, 10]

def mpc_tune_home(h):
    """Validation tuning on one home: returns total validation cost (annualised weights not needed: same days for all settings)."""
    load, kwh = home_setup(h); p = prm(); win, summ = BASE; price = prices(win, summ)
    pf = pvf("lstm"); err = (pv - pvf("lstm")).reshape(n_days, 24)      # PV forecast error in kW (true minus forecast)
    lf = hist_forecast(load) if os.environ.get("MPC_LOADINFO", "perfect") == "hist" else load
    out = {}
    for H in GRID_H:
        for v in GRID_VT:
            out[("det", H, v, 0)] = mpc_run(load, lf, price, pv, pf, err, VA, TA, H, 1, v, "det", p).sum()
    for K in GRID_K:
        out[("scen", GRID_H[0], 1.0, K)] = mpc_run(load, lf, price, pv, pf, err, VA, TA, GRID_H[0], K, 1.0, "scen", p).sum()
    return h, out

def mpc_test_home(args):
    h, cfg = args; load, kwh = home_setup(h); p = prm(); win, summ = BASE; price = prices(win, summ)
    peak = price == P_PEAK; nps, npe = peak_runs(peak); pf = pvf("lstm"); net = load - pv
    err = (pv - pvf("lstm")).reshape(n_days, 24)      # PV forecast error in kW (true minus forecast)
    lf = hist_forecast(load) if os.environ.get("MPC_LOADINFO", "perfect") == "hist" else load
    a, b = TA, N; mv = lambda c: month_vec(c, MON[a:b])
    res = {"house": h, "kWh_per_day": round(kwh, 1)}
    nb = np.where(net > 0, price * np.clip(net, 0, None), -PEXP * np.clip(-net, 0, None)); res["no_battery"] = mv(nb[a:b])
    res["baseline"] = mv(sim(net[a:b], price[a:b], None, p, peak=peak[a:b])[0])
    res["rule_v2_lstm"] = mv(sim(net[a:b], price[a:b], v2_floors(lf - pf, nps, npe)[a:b], p, peak=peak[a:b])[0])
    res["optimum"] = mv(_opt_cost(net[a:b], price[a:b], p))
    res["mpc_lstm"] = mv(mpc_run(load, lf, price, pv, pf, err, a, b, cfg["H"], 1, cfg["vt"], "det", p))
    res["pmpc_lstm"] = mv(mpc_run(load, lf, price, pv, pf, err, a, b, cfg["H"], cfg["K"], cfg["vt"], "scen", p))
    return res

def exp_mpc():
    tune_homes = HOMES[::4]
    print(f"Tuning on validation days 1..{VAL_DAYS} with homes {tune_homes}; settings never see the test slice.", flush=True)
    with ProcessPoolExecutor(max_workers=3) as ex: T = list(ex.map(mpc_tune_home, tune_homes))
    tot = {}
    for h, o in T:
        for k, v in o.items(): tot[k] = tot.get(k, 0.0) + v
    det = {k: v for k, v in tot.items() if k[0] == "det"}; sc = {k: v for k, v in tot.items() if k[0] == "scen"}
    kd = min(det, key=det.get); ks = min(sc, key=sc.get)
    cfg = {"H": kd[1], "vt": kd[2], "K": ks[3]}
    L = ["MPC TUNING on validation slice (sum of cost over tuning homes, lower is better):"] + [f"  {k}: {v:,.0f}" for k, v in sorted(tot.items(), key=lambda kv: kv[1])]
    L.append(f"Selected: horizon {cfg['H']} h, terminal-value multiplier {cfg['vt']}, scenarios K={cfg['K']}")
    print("\n".join(L), flush=True)
    with ProcessPoolExecutor(max_workers=3) as ex: R = list(ex.map(mpc_test_home, [(h, cfg) for h in HOMES]))
    M = {k: np.array([r[k] for r in R]) for k in ("no_battery", "baseline", "rule_v2_lstm", "optimum", "mpc_lstm", "pmpc_lstm")}
    T_ = {k: v.sum(axis=1) for k, v in M.items()}; sav = T_["no_battery"] - T_["optimum"]
    delta = float(os.environ.get("DELTA", max(250.0, 0.01 * np.median(sav))))
    L += ["", f"TEST slice, {len(R)} homes, month weighted. battery saving at optimum median {np.median(sav):,.0f}; margin delta = Rs {delta:,.0f}/yr."]
    for k, lab in [("baseline", "baseline"), ("rule_v2_lstm", "rule v2+LSTM"), ("mpc_lstm", "MPC+LSTM"), ("pmpc_lstm", "prob. MPC+LSTM")]:
        L.append(f"{lab:16s} median {100 * np.median((T_['no_battery'] - T_[k]) / sav):5.1f}% of optimum")
    L.append(compare("MPC+LSTM vs rule v2+LSTM", M["mpc_lstm"], M["rule_v2_lstm"], delta))
    L.append(compare("prob. MPC vs rule v2+LSTM", M["pmpc_lstm"], M["rule_v2_lstm"], delta))
    L.append(compare("prob. MPC vs MPC", M["pmpc_lstm"], M["mpc_lstm"], delta))
    L.append('Wording rule: if the interval is not inside +/-delta and does not exclude 0, write "no clear additional economic benefit was demonstrated under the tested conditions".')
    pd.DataFrame([{"house": r["house"], **{k: float(r[k].sum()) for k in M}} for r in R]).to_csv(HERE / "review_mpc.csv", index=False)
    (HERE / "review_mpc.txt").write_text("\n".join(L), encoding="utf-8"); print("\n".join(L))

# ------------------------------------------------------------------ ageing (comment 9)
AGE = {"low": dict(cal=0.010, cyc=0.00003), "mid": dict(cal=0.015, cyc=0.00005), "high": dict(cal=0.025, cyc=0.00008)}  # fade per year; per equivalent full cycle
# cal = fractional capacity loss per year (calendar), cyc = fraction lost per equivalent full cycle (EFC). ASSUMPTIONS: calibrate to the cell datasheet
# (e.g. LFP: 70 % capacity after 6,000 EFC -> 0.00005 per EFC).  END_OF_LIFE = 0.70.
def age_home(h):
    load, kwh = home_setup(h); win, summ = BASE; price = prices(win, summ); peak = price == P_PEAK; nps, npe = peak_runs(peak)
    a, b = TA, N; net = load - pv; out = {"house": h}
    ctrl = {"baseline": None, "v2_persistence": v2_floors(load - pvf("persistence"), nps, npe), "v2_lstm": v2_floors(load - pvf("lstm"), nps, npe)}
    for aname, ag in AGE.items():
        for cn, fl in ctrl.items():
            q = 1.0; costs, caps = [], []
            for y in range(15):
                p = prm(cap=CAP * q)
                if fl is not None:                       # rebuild floors for the faded capacity
                    fl_y = floors_gen(load - (pvf("persistence") if cn == "v2_persistence" else pvf("lstm")), nps, npe, p)
                else: fl_y = None
                c, d = sim(net[a:b], price[a:b], None if fl_y is None else fl_y[a:b], p, peak=peak[a:b])
                annual = month_vec(c, MON[a:b]).sum(); thru = month_vec(d, MON[a:b]).sum()   # kWh discharged per year
                costs.append(annual); caps.append(q)
                efc = thru / (CAP * q + 1e-9) if thru > 0 else 0.0
                q = max(0.0, q - ag["cal"] - ag["cyc"] * efc * 1.0 * 1.0 * 100 / 100)
            out[(aname, cn)] = (costs, caps)
    return out

def exp_ageing():
    with ProcessPoolExecutor(max_workers=3) as ex: R = list(ex.map(age_home, HOMES))
    disc = float(os.environ.get("DISCOUNT", 0.10)); impl = [0, 5000, 15000]; repl_yr = [8, 10, 15]
    L = ["AGEING SENSITIVITY: dispatch rerun every year with usable capacity Q_y; Q_{y+1} = Q_y - cal - cyc x EFC_y (EFC = discharged kWh / current capacity).",
         f"Discount rate {disc:.0%}; fixed tariff (no escalation); controller gains are DIFFERENCES in discounted annual bill over the horizon. Rs per home, 15 y max."]
    rows = []
    for aname in AGE:
        for cn_a, cn_b in [("v2_lstm", "baseline"), ("v2_persistence", "baseline"), ("v2_lstm", "v2_persistence")]:
            g = []
            for r in R:
                ca, cb = np.array(r[(aname, cn_a)][0]), np.array(r[(aname, cn_b)][0])
                g.append(cb - ca)
            g = np.array(g)                                   # homes x years annual gain
            df = 1 / (1 + disc) ** np.arange(1, 16)
            for ry in repl_yr:
                pv_gain = (g[:, :ry] * df[:ry]).sum(axis=1)
                for ic in impl:
                    net_g = pv_gain - ic
                    rows.append(dict(ageing=aname, A=cn_a, B=cn_b, horizon_years=ry, impl_cost=ic, mean_net=net_g.mean(), median_net=np.median(net_g),
                                     share_homes_positive=(net_g > 0).mean()))
    pd.DataFrame(rows).to_csv(HERE / "review_ageing.csv", index=False)
    for aname in AGE:
        qs = np.mean([r[(aname, "v2_lstm")][1] for r in R], axis=0)
        L.append(f"[{aname}] mean usable capacity at years 1,5,10,15 (rule v2+LSTM): " + ", ".join(f"{qs[i]:.2f}" for i in (0, 4, 9, 14)) + f"  (years to 70%: {int(np.argmax(qs < 0.70)) + 1 if (qs < 0.70).any() else '>15'})")
    dd = pd.DataFrame(rows)
    L += ["", "Net discounted gain of A over B (mean Rs/home, share of homes with positive net gain), replacement/horizon in years x implementation cost:"]
    for (aname, A, B), g in dd.groupby(["ageing", "A", "B"]):
        L.append(f"  {aname:4s} {A} vs {B}: " + "; ".join(f"{int(r.horizon_years)}y/Rs{int(r.impl_cost)}: {r.mean_net:,.0f} ({100 * r.share_homes_positive:.0f}%)" for r in g.itertuples()))
    (HERE / "review_ageing.txt").write_text("\n".join(L), encoding="utf-8"); print("\n".join(L))

# ------------------------------------------------------------------ grid-charging profitability map (comment 10)
def exp_gcmap():
    P0 = P_OFF; spreads = np.arange(0, 41, 2.5); rts = np.arange(0.70, 0.971, 0.03); wears = [0.0, 2.0, 5.7, 9.5, 15.0]
    rows = []
    for w in wears:
        for rt in rts:
            for sp_ in spreads:
                prof = (P0 + sp_) - P0 / rt - w                  # Rs per kWh DELIVERED from a kWh bought off-peak
                rows.append(dict(wear=w, rt=round(rt, 2), spread=sp_, profit_per_kWh_delivered=prof, profitable=prof > 0))
    df = pd.DataFrame(rows); df.to_csv(HERE / "review_gcmap.csv", index=False)
    L = ["GRID-CHARGING MAP: profit per kWh delivered = P_peak - P_off/RT - w   (P_off Rs 34.53, spread = P_peak - P_off, RT round-trip, w marginal wear Rs/kWh delivered).",
         f"Current tariff: spread {P_PEAK - P_OFF:.2f}, RT {RT_DEF:.2f}: break-even wear w* = {P_PEAK - P_OFF / RT_DEF:.2f} Rs/kWh delivered."]
    for w in wears:
        be = [(rt, (P0 / rt - P0 + w)) for rt in (0.80, 0.84, 0.90, 0.95)]
        L.append(f"  w = {w:4.1f}: spread needed for break-even at RT 0.80/0.84/0.90/0.95: " + ", ".join(f"{s:.1f}" for _, s in be))
    L += ["", "Allocated-capital wear = battery price / (EFC lifetime x usable capacity x DoD); incremental wear = marginal fade per extra cycle x replacement cost.",
          "Use incremental wear in w when asking whether to charge from the grid; the capital allocation overstates it when the battery is bought anyway."]
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, len(wears), figsize=(3.2 * len(wears), 3.4), sharey=True)
        for a_, w in zip(ax, wears):
            d = df[df.wear == w].pivot(index="rt", columns="spread", values="profit_per_kWh_delivered")
            im = a_.imshow(d.values, origin="lower", aspect="auto", extent=[spreads[0], spreads[-1], rts[0], rts[-1]], cmap="RdBu", vmin=-40, vmax=40)
            a_.contour(spreads, rts, d.values, levels=[0], colors="k"); a_.set_title(f"wear Rs {w}/kWh"); a_.set_xlabel("peak - off-peak spread (Rs/kWh)")
            a_.plot([P_PEAK - P_OFF], [RT_DEF], "k*")
        ax[0].set_ylabel("round-trip efficiency"); fig.colorbar(im, ax=ax, label="profit per kWh delivered (Rs)")
        fig.savefig(HERE / "review_gcmap.png", dpi=200, bbox_inches="tight")
    except Exception as e: L.append(f"(figure skipped: {e})")
    (HERE / "review_gcmap.txt").write_text("\n".join(L), encoding="utf-8"); print("\n".join(L))
RT_DEF = S.RT

# ------------------------------------------------------------------ decision map (comment 1)
def dm_home(h):
    load, kwh = home_setup(h); win, summ = BASE; rows = []
    nps_pk = {}
    def run(spread, exp_ratio, pvscale, cap, eps):
        pr_full = prices(win, summ)
        price = np.where(pr_full == P_PEAK, P_OFF + spread, P_OFF); peak = pr_full == P_PEAK; nps, npe = peak_runs(peak)
        p = prm(cap=cap, pexp=exp_ratio * P_OFF)
        pvt = pv * pvscale; pper = pvf("persistence") * pvscale
        pfc = np.clip(pvt + eps * (pper - pvt), 0, PMAX)          # eps=0 perfect, 1 persistence-level error
        net = load - pvt; a, b = TA, N
        c0 = sim(net[a:b], price[a:b], None, p, peak=peak[a:b])[0].sum()
        fl = floors_gen(load - pfc, nps, npe, p); c1 = sim(net[a:b], price[a:b], fl[a:b], p, peak=peak[a:b])[0].sum()
        flp = floors_gen(load - pper, nps, npe, p); cp = sim(net[a:b], price[a:b], flp[a:b], p, peak=peak[a:b])[0].sum()
        flo = floors_gen(load - pvt, nps, npe, p); co = sim(net[a:b], price[a:b], flo[a:b], p, peak=peak[a:b])[0].sum()
        k = 365 / ((b - a) / 24)
        return dict(house=h, spread=spread, exp_ratio=exp_ratio, pvscale=pvscale, cap=cap, eps=eps, ctrl_gain=(c0 - c1) * k,
                    fc_gain_vs_pers=(cp - c1) * k, perfect_gain_vs_pers=(cp - co) * k)
    S0 = dict(spread=P_PEAK - P_OFF, exp_ratio=PEXP / P_OFF, pvscale=1.0, cap=CAP, eps=0.6)
    for sp_ in (2, 6, P_PEAK - P_OFF, 20, 30):
        for er in (0.0, 0.1, 0.25, PEXP / P_OFF, 0.6, 1.0):
            rows.append(run(**{**S0, "spread": sp_, "exp_ratio": er}))
    for ps in (0.5, 1.0, 1.5, 2.0, 3.0):
        for cp in (5, 10.24, 15, 20):
            rows.append(run(**{**S0, "pvscale": ps, "cap": cp}))
    for eps in (0.0, 0.3, 0.6, 1.0, 1.5):
        for sp_ in (2, 6, P_PEAK - P_OFF, 20, 30):
            rows.append(run(**{**S0, "eps": eps, "spread": sp_}))
    return rows

def exp_decmap():
    with ProcessPoolExecutor(max_workers=3) as ex: R = [r for rows in ex.map(dm_home, HOMES[::2]) for r in rows]
    df = pd.DataFrame(R).groupby(["spread", "exp_ratio", "pvscale", "cap", "eps"], as_index=False).mean(numeric_only=True)
    df.to_csv(HERE / "review_decmap.csv", index=False)
    L = ["DECISION MAP data (mean over every 2nd home): ctrl_gain = rule v2+forecast vs baseline; fc_gain_vs_pers = forecast of error level eps vs persistence; "
         "eps 0 perfect, 1 persistence-level error (daily-energy RMSE 111.7 W/m2), 0.6 ~ LSTM (67 W/m2). Rs/yr/home. Base: spread 12.3, export ratio 0.24, PV x1, 10.24 kWh, eps 0.6."]
    for name, cols in [("spread x export ratio", ["spread", "exp_ratio"]), ("PV scale x battery size", ["pvscale", "cap"]), ("forecast error x spread", ["eps", "spread"])]:
        sub = df
        if name.startswith("spread x"): sub = df[(df.pvscale == 1) & (df.cap == CAP) & (df.eps == 0.6)]
        elif name.startswith("PV"): sub = df[(df.spread.round(1) == round(P_PEAK - P_OFF, 1)) & (df.exp_ratio.round(3) == round(PEXP / P_OFF, 3)) & (df.eps == 0.6)]
        else: sub = df[(df.pvscale == 1) & (df.cap == CAP) & (df.exp_ratio.round(3) == round(PEXP / P_OFF, 3))]
        for v in ("ctrl_gain", "fc_gain_vs_pers"):
            L += ["", f"[{name}] {v}", sub.pivot_table(index=cols[0], columns=cols[1], values=v).round(0).to_string()]
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        fig, axs = plt.subplots(2, 3, figsize=(13, 7.5))
        spec = [("spread", "exp_ratio", (df.pvscale == 1) & (df.cap == CAP) & (df.eps == 0.6), "peak/off-peak spread (Rs/kWh)", "export price / off-peak price"),
                ("pvscale", "cap", (df.spread.round(1) == round(P_PEAK - P_OFF, 1)) & (df.exp_ratio.round(3) == round(PEXP / P_OFF, 3)) & (df.eps == 0.6), "PV size (x4.96 kWp)", "battery (kWh)"),
                ("eps", "spread", (df.pvscale == 1) & (df.cap == CAP) & (df.exp_ratio.round(3) == round(PEXP / P_OFF, 3)), "forecast error (0 perfect, 1 persistence)", "spread (Rs/kWh)")]
        for j, (xc, yc, m, xl, yl) in enumerate(spec):
            for i, v in enumerate(("ctrl_gain", "fc_gain_vs_pers")):
                d = df[m].pivot_table(index=yc, columns=xc, values=v)
                im = axs[i, j].imshow(d.values, origin="lower", aspect="auto", cmap="viridis"); axs[i, j].set_xticks(range(len(d.columns))); axs[i, j].set_xticklabels([f"{c:.2g}" for c in d.columns])
                axs[i, j].set_yticks(range(len(d.index))); axs[i, j].set_yticklabels([f"{c:.2g}" for c in d.index]); axs[i, j].set_xlabel(xl); axs[i, j].set_ylabel(yl)
                axs[i, j].set_title(["gain of rule v2 over baseline", "gain of forecast over persistence"][i] + " (Rs/yr)"); fig.colorbar(im, ax=axs[i, j])
        fig.tight_layout(); fig.savefig(HERE / "review_decmap.png", dpi=200)
    except Exception as e: L.append(f"(figure skipped: {e})")
    (HERE / "review_decmap.txt").write_text("\n".join(L), encoding="utf-8"); print("\n".join(L))

# ------------------------------------------------------------------ loss re-costing (comment 2)
def eta_curve(stage, pfrac):
    """Converter efficiency vs loading (fraction of rated power). Uses LOSS_MAP csv (stage,p_frac,eta) if given, else a generic
    inverter curve  eta = p / (p + p0 + k1 p + k2 p^2)  with p0 = 0.5%, k1 = 1.0%, k2 = 2.0% (peaks near 97%)."""
    global _MAP
    pfrac = np.clip(pfrac, 1e-3, 1.5)
    if os.environ.get("LOSS_MAP"):
        if "_MAP" not in globals() or _MAP is None:
            _MAP = pd.read_csv(os.environ["LOSS_MAP"])
        m = _MAP[_MAP.stage == stage].sort_values("p_frac")
        return float(np.interp(pfrac, m.p_frac, m.eta))
    return float(pfrac / (pfrac + 0.005 + 0.010 * pfrac + 0.020 * pfrac ** 2))
_MAP = None
def loss_home(h):
    load, kwh = home_setup(h); win, summ = BASE; price = prices(win, summ); peak = price == P_PEAK; nps, npe = peak_runs(peak)
    a, b = TA, N; out = {"house": h}; Prated = PMAX                  # 6 kW household inverter/battery converter rating
    pv_ac = np.array([x * eta_curve("pv", x / Prated) for x in pv]); net_ideal = load - pv; net_loss = load - pv_ac
    eta_rel = lambda pk: ETA * eta_curve("batt", pk / Prated) / eta_curve("batt", 0.5)         # same mean efficiency at half load
    eta_abs = lambda pk: min(0.99, ETA * eta_curve("batt", pk / Prated))      # converter loss on top of the 0.84 figure
    for tag, nets, ef in (("ideal", net_ideal, None), ("rel", net_loss, eta_rel), ("abs", net_loss, eta_abs)):
        p = prm(eta_fn=ef)
        out[f"baseline_{tag}"] = month_vec(sim(nets[a:b], price[a:b], None, p, peak=peak[a:b])[0], MON[a:b])
        for fc in ("persistence", "lstm", "ghi_era5"):
            fl = v2_floors(load - pvf(fc), nps, npe)
            out[f"v2_{fc}_{tag}"] = month_vec(sim(nets[a:b], price[a:b], fl[a:b], p, peak=peak[a:b])[0], MON[a:b])
        # replay the perfect-foresight LP schedule with power-dependent efficiency
        _, sol = opt_gen(nets[a:b], price[a:b], prm(), replay=True)
        if sol is not None:
            chg, dis = sol; soc = smin; cost = np.zeros(b - a)
            for t in range(b - a):
                e_c = ef(max(chg[t], 1e-6)) if ef else ETA; e_d = ef(max(dis[t], 1e-6)) if ef else ETA
                soc = min(CAP, max(smin, soc + chg[t] * e_c - dis[t] / e_d))
                gnet = nets[a + t] - dis[t] + chg[t]
                cost[t] = price[a + t] * max(gnet, 0) - PEXP * max(-gnet, 0) + DEG * dis[t]
            out[f"optimum_{tag}"] = month_vec(cost, MON[a:b])
        else: out[f"optimum_{tag}"] = np.full(12, np.nan)
    return out

def exp_loss():
    with ProcessPoolExecutor(max_workers=3) as ex: R = list(ex.map(loss_home, HOMES))
    M = {k: np.array([r[k] for r in R]) for k in R[0] if k != "house"}
    T = {k: v.sum(axis=1) for k, v in M.items()}
    L = ["RE-COSTING WITH OPERATING-POINT-DEPENDENT CONVERTER LOSSES (loading as a fraction of the 6 kW household converter rating; "
         + ("LOSS_MAP from the Simulink study" if os.environ.get("LOSS_MAP") else "GENERIC inverter curve - replace with the Simulink loss map via LOSS_MAP") + ").",
         "ideal = constant RT 0.84 and lossless PV path (paper); rel = PV-path loss + battery efficiency varying with power but same mean at half load; abs = converter loss added on top of the 0.84 cell-level figure.",
         "NOTE: the optimum under rel/abs replays the ideal-efficiency LP schedule and is NOT feasible (it is not re-solved with the losses), so it is a lower bound on cost; compare the rule-based controllers only.",
         "Rs/yr/home, test slice, month weighted."]
    for tag in ("ideal", "rel", "abs"):
        L += ["", f"[{tag}]"] + [f"  mean annual bill: {k}: {np.nanmean(T[f'{k}_{tag}']):,.0f}" for k in ("baseline", "v2_persistence", "v2_lstm", "v2_ghi_era5", "optimum")]
        L.append("  " + compare("v2+LSTM vs baseline", M[f"v2_lstm_{tag}"], M[f"baseline_{tag}"], 468.0))
        L.append("  " + compare("v2+LSTM vs v2+persistence", M[f"v2_lstm_{tag}"], M[f"v2_persistence_{tag}"], 468.0))
        order = sorted(["baseline", "v2_persistence", "v2_lstm", "v2_ghi_era5", "optimum"], key=lambda k: np.nanmean(T[f"{k}_{tag}"]))
        L.append("  ranking (cheapest first): " + " < ".join(order))
    (HERE / "review_loss.txt").write_text("\n".join(L), encoding="utf-8"); print("\n".join(L))

# ------------------------------------------------------------------ sub-hourly operation (comment 7)
def sub_home(args):
    h, minutes = args
    load_f, kwh = get_load(h, minutes); spd = 1440 // minutes; dt = minutes / 60
    # PV at sub-hourly resolution: hourly ERA5 GHI -> clear-sky index preserved, linear interpolation (NO added variability) ...
    hh = np.arange(N); r_ = 60 // minutes
    def interp(arr_h):
        x = (np.arange(N * r_) + 0.5) * minutes / 60 - 0.5
        return np.interp(x, hh, arr_h)
    pv_s = interp(pv); win, summ = BASE
    pr_h = prices(win, summ); price_s = np.repeat(pr_h, 60 // minutes)
    peak_s = price_s == P_PEAK
    nps, npe = peak_runs_gen(peak_s)
    out = {"house": h, "minutes": minutes}; p = prm()
    a, b = TA * (60 // minutes), N * (60 // minutes); mon_s = np.repeat(MON, 60 // minutes)
    variants = {"interp": pv_s}
    if os.environ.get("PV5_FILE"):
        variants["measured_variability"] = variability_pv(pv, minutes)
    for vn, pvs in variants.items():
        net = load_f - pvs
        c0 = sim(net[a:b], price_s[a:b], None, p, dt=dt, peak=peak_s[a:b])[0]
        out[f"baseline_{vn}"] = month_vec(c0, mon_s[a:b], spd=60 // minutes * 24)
        for fc in ("persistence", "lstm"):
            pf_s = interp(pvf(fc)); lf_s = load_f
            fl = floors_gen(lf_s - pf_s, nps, npe, p, spd=60 // minutes * 24)
            out[f"v2_{fc}_{vn}"] = month_vec(sim(net[a:b], price_s[a:b], fl[a:b], p, dt=dt, peak=peak_s[a:b])[0], mon_s[a:b], spd=60 // minutes * 24)
    return out

def peak_runs_gen(peak):
    n = len(peak); nps, npe = np.full(n, n), np.full(n, n); cs, ce = n, n
    for t in range(n - 1, -1, -1):
        if peak[t]:
            if t == n - 1 or not peak[t + 1]: ce = t + 1
            cs = t
        nps[t], npe[t] = cs, ce
    return nps, npe

def variability_pv(pv_hourly, minutes):
    """Add realistic sub-hourly PV variability: residual shapes (5-min PV / hourly mean) are bootstrapped from a MEASURED site (PV5_FILE,
    column pv_kw, 5-min) within three clear-sky-index classes... simplified: classes by hourly PV relative to the day's max. Hourly means preserved."""
    m = pd.read_csv(os.environ["PV5_FILE"])["pv_kw"].to_numpy(); k = 60 // 5
    m = m[: len(m) // k * k].reshape(-1, k); mean = m.mean(axis=1); ok = mean > 0.05 * mean.max()
    shapes = m[ok] / mean[ok, None]; cls = np.digitize(mean[ok] / mean.max(), [0.3, 0.7])
    rng = np.random.default_rng(11); out = np.empty(len(pv_hourly) * (60 // minutes)); r = 60 // minutes; step = minutes // 5
    for i, v in enumerate(pv_hourly):
        if v <= 0: out[i * r:(i + 1) * r] = 0; continue
        c = int(np.digitize(v / max(pv_hourly.max(), 1e-6), [0.3, 0.7])); pool = np.where(cls == c)[0]
        pool = pool if len(pool) else np.arange(len(shapes)); sh = shapes[rng.choice(pool)]
        out[i * r:(i + 1) * r] = np.minimum(PMAX, v * sh.reshape(r, step).mean(axis=1))
    return out

def exp_subhourly():
    reps = os.environ.get("SUB_HOMES")
    homes = [int(x) for x in reps.split(",")] if reps else [HOMES[0], HOMES[len(HOMES) // 2], HOMES[-1]]
    jobs = [(h, m) for h in homes for m in (60, 15, 5)]
    with ProcessPoolExecutor(max_workers=3) as ex: R = list(ex.map(sub_home, jobs))
    L = [f"HOURLY vs 15-min vs 5-min OPERATION on representative homes {homes} (1-min loads averaged to the step). Test slice, month weighted. Rs/yr.",
         "PV: ERA5 hourly GHI interpolated to the step ('interp' - cannot reproduce real PV variability) " + ("and 'measured_variability' from PV5_FILE (residual-shape bootstrap)." if os.environ.get("PV5_FILE") else "(no PV5_FILE given: variability case skipped)."),
         "Dispatch is instantaneous at each step (battery follows measured net load) - the realistic causal controller; the hourly result is the paper's idealised case."]
    for vn in ["interp"] + (["measured_variability"] if os.environ.get("PV5_FILE") else []):
        L += ["", f"[{vn}]", f"{'home':>5s} {'step':>5s} {'baseline':>10s} {'v2+pers':>10s} {'v2+LSTM':>10s} {'gain v2+LSTM vs baseline':>26s} {'LSTM vs pers':>13s}"]
        for r in sorted(R, key=lambda r: (r["house"], -r["minutes"])):
            b_, p_, l_ = r[f"baseline_{vn}"].sum(), r[f"v2_persistence_{vn}"].sum(), r[f"v2_lstm_{vn}"].sum()
            L.append(f"{r['house']:5d} {r['minutes']:4d}m {b_:10,.0f} {p_:10,.0f} {l_:10,.0f} {b_ - l_:26,.0f} {p_ - l_:13,.0f}")
    (HERE / "review_subhourly.txt").write_text("\n".join(L), encoding="utf-8"); print("\n".join(L))

# ------------------------------------------------------------------ outage / backup (comment 8)
def outage_masks(scenario, seed=3):
    """Hourly grid-outage mask over the whole calendar. scenario = (start_hour, duration_h, share_of_days, announced)."""
    st, dur, share, _ = scenario; rng = np.random.default_rng(seed); m = np.zeros(N, bool)
    for d in range(n_days):
        if rng.random() < share:
            s = (st + rng.integers(-1, 2)) % 24 if not scenario[3] else st
            for k in range(dur):
                i = d * 24 + s + k
                if i < N: m[i] = True
    return m

def sim_outage(load, pvt, price, outage, crit_frac, floor_fn, p, a, b):
    """Hourly dispatch with outages. When the grid is up: as the normal simulator (floors from floor_fn, may include backup reserve).
    When down: only the critical load (crit_frac x load) is served from PV + battery; no import/export; PV surplus beyond the battery is curtailed.
    Returns bill cost array, unserved critical energy array (kWh)."""
    cap, pmax, eta, dg, pe = p["cap"], p["pmax"], p["eta"], p["deg"], p["pexp"]; sm = p["smin_frac"] * cap; soc = sm
    cost, uns = np.zeros(b - a), np.zeros(b - a); peak = price == P_PEAK
    for i, t in enumerate(range(a, b)):
        if outage[t]:
            need = crit_frac * load[t] - pvt[t]
            if need < 0: soc = min(cap, soc + min(-need, pmax, (cap - soc) / eta) * eta)
            else:
                x = min(need, pmax, max(0.0, (soc - sm) * eta)); soc -= x / eta; uns[i] = need - x; cost[i] = dg * x
        else:
            net = load[t] - pvt[t]
            if net < 0:
                c = min(-net, pmax, (cap - soc) / eta); soc += c * eta; cost[i] = -pe * (-net - c)
            else:
                fl = sm if (floor_fn is None or peak[t]) else max(sm, floor_fn[t])
                x = min(net, pmax, max(0.0, (soc - fl) * eta)); soc -= x / eta; cost[i] = price[t] * (net - x) + dg * x
    return cost, uns

def outage_home(h):
    load, kwh = home_setup(h)
    if os.environ.get("IMPUTE_ZEROS") != "1": pass          # zero-reading handling is done in load_fine (see header)
    win, summ = BASE; price = prices(win, summ); peak = price == P_PEAK; nps, npe = peak_runs(peak); p = prm()
    a, b = TA, N; k = 365 / ((b - a) / 24); out = {"house": h}; crit = 0.3
    SC = {"evening_2h_20%": (18, 2, 0.2, True), "evening_4h_50%": (18, 4, 0.5, True), "night_4h_50%": (1, 4, 0.5, True), "unannounced_4h_50%": (18, 4, 0.5, False)}
    for sn, sc in SC.items():
        om = outage_masks(sc); st, dur, share, ann_ = sc
        # backup reserve: kWh needed to cover critical load in the NEXT scheduled outage window not covered by forecast PV
        def reserve(fc):
            pvf_ = pvf(fc); r = np.zeros(N)
            for t in range(N):
                hr = t % 24; ahead = (st - hr) % 24
                w0 = t + ahead; w1 = min(N, w0 + dur)
                if w0 >= N: continue
                need = np.clip(crit * load[w0:w1] - pvf_[w0:w1], 0, pmaxc).sum() / ETA
                r[t] = need
            return r
        pmaxc = PMAX
        pols = {"baseline": None}
        for fc in ("persistence", "lstm"):
            f2 = v2_floors(load - pvf(fc), nps, npe); pols[f"v2_{fc}"] = f2
            if ann_:
                bk = smin + reserve(fc); pols[f"v2_{fc}+backup"] = np.minimum(CAP, np.maximum(f2, bk))
        pols["fixed_reserve_30%"] = np.full(N, 0.3 * CAP)
        for pn, fl in pols.items():
            c, u = sim_outage(load, pv, price, om, crit, fl, p, a, b)
            out[(sn, pn)] = (c.sum() * k, u.sum() * k)
    return out

def exp_outage():
    with ProcessPoolExecutor(max_workers=3) as ex: R = list(ex.map(outage_home, HOMES))
    L = ["OUTAGE / BACKUP SCENARIOS (hypothesis test): critical load = 30% of the household load; grid down => only critical load served from PV+battery.",
         "Outage timing/duration/share-of-days as named; 'announced' = schedule known to the controller (forecast-aware backup reserve = critical energy not covered by forecast PV in the next window).",
         "Metered zero readings must NOT be read as zero demand: use IMPUTE_ZEROS=1 so that runs of exact zeros (>=15 min) become missing and are filled from the same hour of other days.",
         "Mean over homes; bill = Rs/yr in the test slice annualised linearly (outage/PV runs are for scenario comparison; not month weighted); unserved = kWh/yr of critical energy."]
    keys = sorted({k for r in R for k in r if k != "house"})
    rows = []
    for sn in sorted({k[0] for k in keys}):
        L += ["", f"[{sn}]", f"{'policy':22s} {'bill Rs/yr':>11s} {'unserved kWh/yr':>16s}"]
        for k in [k for k in keys if k[0] == sn]:
            bill = np.mean([r[k][0] for r in R if k in r]); un = np.mean([r[k][1] for r in R if k in r])
            L.append(f"{k[1]:22s} {bill:11,.0f} {un:16,.1f}"); rows.append(dict(scenario=sn, policy=k[1], bill=bill, unserved_kWh=un))
    pd.DataFrame(rows).to_csv(HERE / "review_outage.csv", index=False)
    (HERE / "review_outage.txt").write_text("\n".join(L), encoding="utf-8"); print("\n".join(L))

# ------------------------------------------------------------------ zero-reading diagnostic
def exp_zeros():
    L = ["ZERO-READING DIAGNOSTIC (share of 1-min readings equal to exactly 0, and share lying in runs >= 15 min):"]
    for h in HOMES:
        d = pd.read_csv(PRECON_DIR / f"House{h}.csv", usecols=["Date_Time", "Usage_kW"], parse_dates=["Date_Time"]).dropna().set_index("Date_Time")["Usage_kW"]
        z = d == 0; run = z.ne(z.shift()).cumsum(); long = z & (z.groupby(run).transform("size") >= 15)
        L.append(f"House{h:>2}: zeros {100 * z.mean():5.2f}%  in runs>=15min {100 * long.mean():5.2f}%")
    (HERE / "review_zeros.txt").write_text("\n".join(L), encoding="utf-8"); print("\n".join(L))

EXPS = {"main": exp_main, "info": exp_info, "mpc": exp_mpc, "ageing": exp_ageing, "gcmap": exp_gcmap, "decmap": exp_decmap,
        "loss": exp_loss, "subhourly": exp_subhourly, "outage": exp_outage, "zeros": exp_zeros}

if __name__ == "__main__":
    want = sys.argv[1:] or ["main"]
    print(f"Homes {len(HOMES)}, calendar {n_days} days, validation {VAL_DAYS} days, test {n_days - VAL_DAYS} days. Experiments: {want}. Do NOT press Ctrl+C.", flush=True)
    for w in want:
        print(f"\n===== {w} =====", flush=True); EXPS[w]()
    print("\nDONE. Paste the review_*.txt files (or their text) here.")