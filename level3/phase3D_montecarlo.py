#!/usr/bin/env python3
# ============================================================================
# Phase 3D — Monte-Carlo ε × q_peak × scénarios D/z corrélés (conventions v2.3)
# Surface de réponse d50(ε, q) calculée par Level 2 (nx=200, dt=0,2, L=60),
# puis tirage Monte-Carlo (N=20000) avec interpolation.
#   ε    : triangulaire(0,5 ; 0,8 ; 0,95) — métaux oxydés SS/Ti, EXPLORATOIRE
#   q    : log-uniforme [100, 500] kW/m² — scénario exploratoire
#   D/z  : scénarios CORRÉLÉS (pas de tirage indépendant — précision GPT2001) :
#          sec : nominal (300 s, 18 °C) 0,6 | fit central (354 s, 18,1 °C) 0,2
#                | sensibilité (90 s, 20 °C) 0,2   (analyse de scénarios)
#          humide : nominal (18 s, 10 °C) uniquement
# Sorties : P(d50=0), quantiles, part hors domaine de validité (front > 433 K =
#           zone d'extrapolation D/z), sensibilité (tornado), histogrammes.
# ============================================================================
import sys, csv, json
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'level2_v2'))
import thermal_1d_np as tnp
from scipy.interpolate import RegularGridInterpolator
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).parent / 'outputs'
OUT.mkdir(exist_ok=True)

EPS_G = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95])
Q_G = np.linspace(100e3, 500e3, 9)
N = 20000
RNG = np.random.default_rng(42)
NA = 100.0          # mm, code « aucune survie dans le domaine »

DRY_SCEN = {0: (300.0, 18.0, 'nominal (b)'),
            1: (354.0, 18.1, 'fit central Nicholson'),
            2: (90.0, 20.0, 'sensibilité (a)')}

def set_dry(D_ref, z):
    tnp.KINETICS['dry']['D_ref'] = D_ref
    tnp.KINETICS['dry']['z'] = z

def surface(mat, kin):
    D = np.full((len(EPS_G), len(Q_G)), np.nan)
    Tf = np.full_like(D, np.nan)
    for i, eps in enumerate(EPS_G):
        for j, q in enumerate(Q_G):
            r = tnp.solve(q, mat, kin, eps=eps, L=0.06, nx=200, dt=0.2)
            if r['d50'] is None:
                D[i, j] = NA
            else:
                D[i, j] = r['d50'] * 1e3
                if r['d50'] > 0:
                    k = int(np.argmin(np.abs(r['x'] - r['d50'])))
                    Tf[i, j] = r['Tmax'][k]
    return D, Tf

COMBOS = [('SS', 'wet'), ('Ti', 'wet'), ('SS', 'dry'), ('Ti', 'dry')]
results = {}
print("=== 3D : surfaces de réponse d50(ε, q) — Level 2 ===")
for mat, kin in COMBOS:
    if kin == 'dry':
        scen_surf = {}
        for s, (D_ref, z, lab) in DRY_SCEN.items():
            set_dry(D_ref, z)
            D, Tf = surface(mat, 'dry')
            scen_surf[s] = (D, Tf)
        results[(mat, kin)] = {'scen': scen_surf}
        print(f"  {mat} dry : 3 scénarios construits")
    else:
        D, Tf = surface(mat, kin)
        results[(mat, kin)] = {'D': D, 'Tf': Tf}
        print(f"  {mat} {kin}: ok")

print("\n=== 3D : Monte-Carlo (N = 20000) ===")
summary = {}
for mat, kin in COMBOS:
    eps = RNG.triangular(0.5, 0.8, 0.95, N)
    q = 10**RNG.uniform(np.log10(1e5), np.log10(5e5), N)
    if kin == 'dry':
        scen = RNG.choice(3, N, p=[0.6, 0.2, 0.2])
        d50s = np.zeros(N); tf = np.full(N, np.nan)
        for s in range(3):
            m = scen == s
            D, Tf = results[(mat, kin)]['scen'][s]
            itp = RegularGridInterpolator((EPS_G, Q_G), D, bounds_error=False,
                                          fill_value=NA)
            itp_t = RegularGridInterpolator((EPS_G, Q_G), Tf, bounds_error=False,
                                            fill_value=np.nan)
            d50s[m] = itp(np.column_stack([eps[m], q[m]]))
            tf[m] = itp_t(np.column_stack([eps[m], q[m]]))
    else:
        scen = np.zeros(N, int)
        D, Tf = results[(mat, kin)]['D'], results[(mat, kin)]['Tf']
        itp = RegularGridInterpolator((EPS_G, Q_G), D, bounds_error=False,
                                      fill_value=NA)
        itp_t = RegularGridInterpolator((EPS_G, Q_G), Tf, bounds_error=False,
                                        fill_value=np.nan)
        pts = np.column_stack([eps, q])
        d50s = itp(pts); tf = itp_t(pts)
    p0 = float(np.mean(d50s == 0.0))
    quant = {p: float(np.quantile(d50s, p)) for p in (0.05, 0.25, 0.5, 0.75, 0.95)}
    valid = ~np.isnan(tf)
    frac_extrap = float(np.mean((tf > 433.15) & (d50s > 0)))
    summary[f'{mat}_{kin}'] = {'P_d50_zero': p0, 'quantiles_mm': quant,
                               'mean_mm': float(np.mean(d50s)),
                               'frac_front_extrapolated_Dz': frac_extrap}
    print(f"  {mat} {kin:4s}: P(d50=0)={p0:.3f} ; q50={quant[0.5]:5.1f} mm "
          f"[{quant[0.05]:4.1f}, {quant[0.95]:5.1f}] ; mean={np.mean(d50s):5.1f} ; "
          f"front en zone extrapolée D/z : {frac_extrap*100:.1f} %")
    with open(OUT / f'phase3D_samples_{mat}_{kin}.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['eps', 'q_kWm2', 'scenario', 'd50_mm', 'T_front_K'])
        for k in range(0, N, 20):
            w.writerow([round(eps[k], 3), round(q[k]/1e3, 0), scen[k],
                        round(d50s[k], 2), ('' if np.isnan(tf[k]) else round(tf[k], 1))])

print("\n=== 3D : sensibilité (tornado) — d50 médian (mm) aux quantiles 10/90 ===")
for mat in ('SS', 'Ti'):
    for kin in ('wet', 'dry'):
        eps = RNG.triangular(0.5, 0.8, 0.95, N)
        q = 10**RNG.uniform(np.log10(1e5), np.log10(5e5), N)
        if kin == 'dry':
            D0, _ = results[(mat, kin)]['scen'][0]
            itp0 = RegularGridInterpolator((EPS_G, Q_G), D0, bounds_error=False,
                                           fill_value=NA)
            d = itp0(np.column_stack([eps, q]))
        else:
            D0 = results[(mat, kin)]['D']
            itp0 = RegularGridInterpolator((EPS_G, Q_G), D0, bounds_error=False,
                                           fill_value=NA)
            d = itp0(np.column_stack([eps, q]))
        e_lo = np.quantile(eps, 0.1); e_hi = np.quantile(eps, 0.9)
        q_lo = 10**np.quantile(np.log10(q), 0.1); q_hi = 10**np.quantile(np.log10(q), 0.9)
        em = 0.8; qm = np.exp(np.mean(np.log(q)))
        dm = float(itp0([[em, qm]])[0])
        de_lo = float(itp0([[e_lo, qm]])[0]); de_hi = float(itp0([[e_hi, qm]])[0])
        dq_lo = float(itp0([[em, q_lo]])[0]); dq_hi = float(itp0([[em, q_hi]])[0])
        print(f"  {mat} {kin:4s}: median={dm:5.1f} ; eps[{e_lo:.2f},{e_hi:.2f}] -> "
              f"[{de_lo:5.1f},{de_hi:5.1f}] ; q[{q_lo/1e3:4.0f},{q_hi/1e3:4.0f} kW] -> "
              f"[{dq_lo:5.1f},{dq_hi:5.1f}]")

with open(OUT / 'phase3D_summary.json', 'w') as f:
    json.dump({'N': N, 'eps_dist': 'triangular(0.5,0.8,0.95)',
               'q_dist': 'log-uniform [100,500] kW/m2',
               'dry_scenarios': {str(k): v for k, v in DRY_SCEN.items()},
               'results': summary,
               'note': 'scenario analysis, not experimental probability propagation'},
              f, indent=2, ensure_ascii=False)
print(f"\n-> {OUT}/phase3D_*.csv + phase3D_summary.json")

# histogrammes
import csv as _csv
fig, axes = plt.subplots(2, 2, figsize=(8.6, 6.6))
for ax, (mat, kin) in zip(axes.ravel(), COMBOS):
    with open(OUT / f'phase3D_samples_{mat}_{kin}.csv') as f:
        rows = list(_csv.reader(f))[1:]
    d = np.array([float(r[3]) for r in rows])
    ax.hist(d[d < NA], bins=60, color='#0072B2', alpha=0.8)
    ax.axvline(np.median(d[d < NA]), color='#D55E00', lw=1.2)
    p0 = np.mean(d == 0.0)
    ax.set_title(f"{mat} — {kin}  (P(d50=0) = {p0:.2f})", fontsize=9)
    ax.set_xlabel('$d_{50}$ (mm)')
plt.tight_layout()
plt.savefig(OUT / 'fig8_montecarlo_d50.png', dpi=200, bbox_inches='tight')
print('-> fig8_montecarlo_d50.png')
