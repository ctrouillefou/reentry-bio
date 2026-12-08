#!/usr/bin/env python3
# ============================================================================
# Contrôles 3A et 3B (demandés par la revue GPT2001 de la v2.2) :
#  3A — cohérence de la définition de la dose : F = ln(10)·∫dt/D[T], S = e^−F,
#       S = 0,5 ⇔ F = ln 2 (vérification code–équations–CSV)
#  3B — test champ par champ de la hiérarchie : ΔT(x,t) = T_L1(x,t) − T_L2(x,t)
#       sur le domaine de comparaison (x ≤ 25 mm) et sur tout le domaine
# ============================================================================
import sys, csv
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from thermal_1d_np import solve, VERSION
from level1_convolution import T_hist as L1_T_hist, d50 as L1_d50

OUT = Path(__file__).parent / 'results'
OUT.mkdir(exist_ok=True)

print("=== 3A : cohérence de la définition de la dose (SS, humide, q=300) ===")
r = solve(3e5, 'SS', 'wet', L=0.06, nx=400, dt=0.1)
err = float(np.max(np.abs(r['chi'] - np.exp(-r['F']))))
print(f"  max |S(x) − exp(−F(x))| = {err:.3e}   (attendu ≈ 0 par construction)")
if r['d50'] is not None:
    i0 = int(np.argmin(np.abs(r['x'] - r['d50'])))
    print(f"  au front : S(d50) = {r['chi'][i0]:.4f} ; F(d50) = {r['F'][i0]:.4f} "
          f"(ln 2 = {np.log(2):.4f})")

print("\n=== 3B : ΔT(x,t) = T_L1 − T_L2 (champ par champ, ε = 0,8) ===")
deps = [1, 2, 5, 10, 15, 20, 25, 30, 40, 50, 58]          # mm
deps_m = [d * 1e-3 for d in deps]
rows = []
for mat in ('SS', 'Ti'):
    for q in (3e5, 5e5):
        r2 = solve(q, mat, 'wet', L=0.06, nx=400, dt=0.1, track_depths=deps_m)
        t2, T2 = r2['T_track']                              # (n_steps, n_depths)
        dT_min_all = np.inf
        dT_min_25 = np.inf
        arg_all = arg_25 = None
        for i, d in enumerate(deps_m):
            t1, T1 = L1_T_hist(d, q, mat, eps=0.8, n=240)
            T1i = np.interp(t2, t1, T1)
            dT = T1i - T2[:, i]
            jmin = int(np.argmin(dT))
            if dT.min() < dT_min_all:
                dT_min_all = float(dT.min())
                arg_all = (deps[i], t2[jmin])
            if deps[i] <= 25 and dT.min() < dT_min_25:
                dT_min_25 = float(dT.min())
                arg_25 = (deps[i], t2[jmin])
        d1 = L1_d50(q, mat, 'wet')
        d2 = r2['d50']
        rows.append([mat, q / 1e3, d1, None if d2 is None else d2 * 1e3,
                     dT_min_25, dT_min_all, arg_25, arg_all])
        print(f"  {mat} q={q/1e3:.0f}: d50 L1/L2 = {d1:5.2f} / "
              f"{None if d2 is None else d2*1e3:5.2f} mm ; "
              f"min ΔT (x≤25 mm) = {dT_min_25:+6.2f} K @ (x={arg_25[0]} mm, t={arg_25[1]:.0f} s) ; "
              f"min ΔT (tout) = {dT_min_all:+6.2f} K @ (x={arg_all[0]} mm, t={arg_all[1]:.0f} s)")

with open(OUT / 'phase3B_deltaT.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['mat', 'q_kWm2', 'd50_L1_mm', 'd50_L2_mm',
                'min_dT_K_x25mm', 'min_dT_K_all',
                'arg_x25_mm', 'arg_t25_s', 'arg_x_all_mm', 'arg_t_all_s'])
    for row in rows:
        w.writerow([row[0], row[1], round(row[2], 3),
                    None if row[3] is None else round(row[3], 3),
                    round(row[4], 3), round(row[5], 3),
                    row[6][0], round(row[6][1], 1), row[7][0], round(row[7][1], 1)])
print(f"  -> {OUT}/phase3B_deltaT.csv  ({VERSION})")
