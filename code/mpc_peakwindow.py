# MPC sensitivity to the peak window on 4 high-use homes (peak -1 h and +1 h). Needs sim_precon.py and sim_mpc_precon.py in the same folder.
# Run in the terminal:  C:\Python314\python.exe mpc_peakwindow.py   (about 30-50 minutes; one progress line per job; do NOT press Ctrl+C)
# Writes mpc_peakwindow_results.csv and mpc_peakwindow_summary.txt (does NOT overwrite mpc_precon_results.csv).
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
import sim_mpc_precon as M

HOMES = [4, 16, 26, 34]
SCENS = ["peak_minus1h", "peak_plus1h"]

if __name__ == "__main__":
    jobs = [(h, s) for s in SCENS for h in HOMES]
    print(f"{len(jobs)} jobs. Progress line per finished job. Do NOT press Ctrl+C.", flush=True)
    rows = []
    with ProcessPoolExecutor(max_workers=3) as ex:
        for r, sec in ex.map(M.run_home, jobs):
            rows.append(r); sv = r["no_battery"] - r["optimum"]
            print(f"House{r['house']:>2} [{r['scenario']}] {sec:4.0f}s  baseline {100*(r['no_battery']-r['baseline'])/sv:5.1f}%  "
                  f"v2+LSTM {100*(r['no_battery']-r['rule_v2_lstm'])/sv:5.1f}%  MPC+LSTM {100*(r['no_battery']-r['mpc_lstm'])/sv:5.1f}%  "
                  f"probMPC {100*(r['no_battery']-r['pmpc_lstm'])/sv:5.1f}%", flush=True)
    df = pd.DataFrame(rows); df.to_csv(M.HERE / ("mpc_peakwindow_results" + M.P.TAG + ".csv"), index=False)
    txt = M.summarise(df); (M.HERE / ("mpc_peakwindow_summary" + M.P.TAG + ".txt")).write_text(txt, encoding="utf-8")
    print("\n" + txt); print("\nDONE. Paste the text above here.")