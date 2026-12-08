#!/usr/bin/env python3
# ============================================================================
# Phase 2B — Campagne de convergence, bilans d'énergie et grille de référence
# (convention verrouillée thermal_conventions_v2.md v2.1)
# Sorties : results/phase2b_*.csv + phase2b_meta.json
# ============================================================================

import sys, json, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from thermal_1d_np import solve, save_csv, VERSION

OUT = Path(__file__).parent / 'results'
OUT.mkdir(exist_ok=True)

rows = []
def run(q=3e5, mat='SS', kin='wet', eps=0.8, L=0.06, nx=400, dt=0.1):
    res = solve(q, mat, kin, eps, L, nx, dt=dt)
    rows.append({'q': q, 'mat': mat, 'kin': kin, 'eps': eps, 'L': L,
                 'nx': nx, 'dt': dt, 'res': res})
    return res

def fmt(v):
    return "    NA" if v is None else f"{v:6.2f}"

print("="*78)
print("PHASE 2B — Campagne de vérification numérique (conventions v2.1)")
print("="*78)

print("\n[1] Convergence spatiale — SS wet, q=300, L=60 mm, dt=0,1 s")
print(f"    {'nx':>5} {'d50 mm':>8} {'Ts_max K':>9} {'closure %':>10}")
for nx in (100, 200, 400, 800):
    r = run(nx=nx)
    print(f"    {nx:5d} {fmt(None if r['d50'] is None else r['d50']*1e3)} "
          f"{r['Ts_max']:9.1f} {r['closure']*100:10.4f}")

print("\n[2] Convergence temporelle — nx=400, L=60")
print(f"    {'dt s':>5} {'d50 mm':>8} {'Ts_max K':>9} {'closure %':>10}")
for dt in (0.4, 0.2, 0.1, 0.05):
    r = run(dt=dt)
    print(f"    {dt:5.2f} {fmt(None if r['d50'] is None else r['d50']*1e3)} "
          f"{r['Ts_max']:9.1f} {r['closure']*100:10.4f}")

print("\n[3] Convergence domaine — nx=400, dt=0,1 s")
print(f"    {'cas':>22} {'L mm':>6} {'d50 mm':>8} {'T_arriere_max K':>14}")
for mat, kin, q in (('SS','wet',3e5), ('SS','wet',5e5), ('Ti','wet',5e5)):
    for L in (0.03, 0.04, 0.06, 0.08):
        r = run(q=q, mat=mat, kin=kin, L=L)
        print(f"    {mat+' '+kin+' q='+str(int(q/1e3)):>22} {L*1e3:6.0f} "
              f"{fmt(None if r['d50'] is None else r['d50']*1e3)} {r['T_max_back']:14.1f}")

print("\n[4] Bilans d'énergie — wet, L=60, nx=400, dt=0,1 (MJ/m²)")
print(f"    {'mat':>3} {'q kW/m2':>8} {'E_abs':>7} {'E_rad':>7} {'E_in':>7} "
      f"{'E_stock':>7} {'closure %':>10}")
for mat in ('SS', 'Ti', 'Al'):
    for q in (1e5, 3e5, 5e5):
        r = run(q=q, mat=mat)
        print(f"    {mat:>3} {q/1e3:8.0f} {r['E_abs']/1e6:7.3f} {r['E_rad']/1e6:7.3f} "
              f"{r['E_in']/1e6:7.3f} {r['E_stored']/1e6:7.3f} {r['closure']*100:10.4f}")

print("\n[5] Grille de référence d50 (mm) — ε=0,8, L=60, nx=400, dt=0,1")
print(f"    {'mat':>3} {'kin':>9} | {'q=100':>7} {'q=300':>7} {'q=500':>7}")
for mat in ('SS', 'Ti', 'Al'):
    for kin in ('pyrolysis', 'wet', 'dry_a', 'dry_b'):
        vals = []
        for q in (1e5, 3e5, 5e5):
            r = run(q=q, mat=mat, kin=kin)
            vals.append(None if r['d50'] is None else r['d50']*1e3)
        print(f"    {mat:>3} {kin:>9} | " + " ".join(fmt(v) for v in vals))

print("\n[6] Sensibilité ε — SS wet, q=300")
print(f"    {'eps':>5} {'d50 mm':>8} {'Ts_max K':>9} {'E_rad/E_abs':>11}")
for eps in (0.3, 0.5, 0.6, 0.8, 0.9):
    r = run(eps=eps)
    print(f"    {eps:5.1f} {fmt(None if r['d50'] is None else r['d50']*1e3)} "
          f"{r['Ts_max']:9.1f} {r['E_rad']/r['E_abs']:11.4f}")

save_csv(rows, OUT / 'phase2b_all.csv')
meta = {'campaign': 'phase2b', 'version': VERSION,
        'date': time.strftime('%Y-%m-%d %H:%M:%S'),
        'n_scenarios': len(rows),
        'convention': 'thermal_conventions_v2.md v2.1 (Robin grise, eps=0.8)',
        'scenarios': [(r['q'], r['mat'], r['kin'], r['eps'], r['L'], r['nx'], r['dt'])
                      for r in rows]}
with open(OUT / 'phase2b_meta.json', 'w') as f:
    json.dump(meta, f, indent=2)
print(f"\nSorties : {OUT}/phase2b_all.csv ({len(rows)} scénarios) + phase2b_meta.json")
