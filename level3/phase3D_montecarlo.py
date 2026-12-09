#!/usr/bin/env python3
# ============================================================================
# Phase 3D — Monte-Carlo ε × q_peak × scénarios D/z corrélés — v2 (revue GPT2001)
# Corrections 2026-12-09 :
#  - trois états EXPLICITES pour d50 (0 = tout survit ; front ; « aucune
#    survie ≥ 50 % dans le domaine » = censuré) — plus de sentinelle NA=100 ;
#  - test de précision de l'interpolation de la surface de réponse sur des
#    calculs Level 2 indépendants ;
#  - sensibilité « one-at-a-time au point de référence » (renommée, ce n'est
#    pas un tornado conditionnel) ;
#  - statistiques de l'extrapolation D/z présentées AVEC et SANS les tirages
#    concernés ; histogrammes = sous-échantillon 1/20 (statistiques sur 20k).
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
NE, NQ = len(EPS_G), len(Q_G)

DRY_SCEN = {0: (300.0, 18.0, 'nominal (b)'),
            1: (354.0, 18.1, 'fit central Nicholson'),
            2: (90.0, 20.0, 'sensibilité (a)')}

def set_dry(D_ref, z):
    tnp.KINETICS['dry']['D_ref'] = D_ref
    tnp.KINETICS['dry']['z'] = z

def surface(mat, kin):
    """D : fronts (mm, NaN ailleurs) ; st : 0 tout survit / 1 front / 2 censuré ;
    Tf : T_max au front (K)."""
    D = np.full((NE, NQ), np.nan)
    st = np.zeros((NE, NQ), int)
    Tf = np.full((NE, NQ), np.nan)
    for i, eps in enumerate(EPS_G):
        for j, q in enumerate(Q_G):
            r = tnp.solve(q, mat, kin, eps=eps, L=0.06, nx=200, dt=0.2)
            if r['d50'] is None:
                st[i, j] = 2
            elif r['d50'] == 0.0:
                st[i, j] = 0
            else:
                st[i, j] = 1
                D[i, j] = r['d50'] * 1e3
                k = int(np.argmin(np.abs(r['x'] - r['d50'])))
                Tf[i, j] = r['Tmax'][k]
    return D, st, Tf

def interp_cell(eps0, q0, D, st, Tf):
    ie = int(np.searchsorted(EPS_G, eps0))
    jq = int(np.searchsorted(Q_G, q0))
    i0, i1 = max(ie - 1, 0), min(ie, NE - 1)
    j0, j1 = max(jq - 1, 0), min(jq, NQ - 1)
    corners = [st[i0, j0], st[i1, j0], st[i0, j1], st[i1, j1]]
    if all(s == 0 for s in corners):
        return 'zero', 0.0, np.nan
    if any(s == 2 for s in corners):
        return 'cens', np.nan, np.nan
    vals = [D[i, j] if st[i, j] == 1 else 0.0 for i, j in
            ((i0, j0), (i1, j0), (i0, j1), (i1, j1))]
    t = (eps0 - EPS_G[i0]) / (EPS_G[i1] - EPS_G[i0]) if i1 > i0 else 0.0
    u = (q0 - Q_G[j0]) / (Q_G[j1] - Q_G[j0]) if j1 > j0 else 0.0
    d = ((1 - t) * (1 - u) * vals[0] + t * (1 - u) * vals[1]
         + (1 - t) * u * vals[2] + t * u * vals[3])
    tv = [Tf[i, j] if st[i, j] == 1 and not np.isnan(Tf[i, j]) else np.nan
          for i, j in ((i0, j0), (i1, j0), (i0, j1), (i1, j1))]
    tf = np.nan
    if not all(np.isnan(v) for v in tv):
        tw = [0.0 if np.isnan(v) else v for v in tv]
        ww = [(1 - t) * (1 - u), t * (1 - u), (1 - t) * u, t * u]
        ok = [k for k in range(4) if not np.isnan(tv[k])]
        tf = sum(ww[k] * tw[k] for k in ok) / sum(ww[k] for k in ok)
    return 'front', d, tf

COMBOS = [('SS', 'wet'), ('Ti', 'wet'), ('SS', 'dry'), ('Ti', 'dry')]
print("=== 3D v2 : surfaces de réponse d50(ε, q) — Level 2 ===")
results = {}
for mat, kin in COMBOS:
    if kin == 'dry':
        scen_map = {}
        for s, (D_ref, z, _) in DRY_SCEN.items():
            set_dry(D_ref, z)
            scen_map[s] = surface(mat, 'dry')
        results[(mat, kin)] = {'scen': scen_map}
        print(f"  {mat} dry : 3 scénarios construits")
    else:
        D, st, Tf = surface(mat, kin)
        results[(mat, kin)] = {'D': D, 'st': st, 'Tf': Tf}
        print(f"  {mat} {kin}: états : tout-survit={np.sum(st==0)} cellules, "
              f"front={np.sum(st==1)}, censuré={np.sum(st==2)}")

print("\n=== 3D v2 : précision d'interpolation (30 points Level 2 indépendants) ===")
for mat, kin in COMBOS:
    if kin == 'dry':
        set_dry(*DRY_SCEN[0][:2])
        D, st, Tf = results[(mat, kin)]['scen'][0]
    else:
        D, st, Tf = results[(mat, kin)]['D'], results[(mat, kin)]['st'], \
                    results[(mat, kin)]['Tf']
    errs = []
    for _ in range(30):
        eps0 = RNG.uniform(0.5, 0.95)
        q0 = 10**RNG.uniform(np.log10(1e5), np.log10(5e5))
        state, d_interp, _ = interp_cell(eps0, q0, D, st, Tf)
        r = tnp.solve(q0, mat, kin, eps=eps0, L=0.06, nx=200, dt=0.2)
        d_direct = None if r['d50'] is None else r['d50'] * 1e3
        if state == 'front' and d_direct is not None and d_direct > 0:
            errs.append(abs(d_interp - d_direct))
    print(f"  {mat} {kin:4s}: |err| interp (fronts) : moy = {np.mean(errs):.2f} mm, "
          f"max = {np.max(errs):.2f} mm  ({len(errs)}/30 points en front)")

print("\n=== 3D v2 : Monte-Carlo (N = 20000) ===")
summary = {}
for mat, kin in COMBOS:
    eps = RNG.triangular(0.5, 0.8, 0.95, N)
    q = 10**RNG.uniform(np.log10(1e5), np.log10(5e5), N)
    d50s = np.full(N, np.nan)
    tf = np.full(N, np.nan)
    state = np.zeros(N, dtype='U5')
    if kin == 'dry':
        scen = RNG.choice(3, N, p=[0.6, 0.2, 0.2])
        for s in range(3):
            m = scen == s
            D, st, Tf = results[(mat, kin)]['scen'][s]
            for k in np.nonzero(m)[0]:
                state[k], d50s[k], tf[k] = interp_cell(eps[k], q[k], D, st, Tf)
    else:
        D, st, Tf = results[(mat, kin)]['D'], results[(mat, kin)]['st'], \
                    results[(mat, kin)]['Tf']
        scen = np.zeros(N, int)
        for k in range(N):
            state[k], d50s[k], tf[k] = interp_cell(eps[k], q[k], D, st, Tf)
    n_zero = int(np.sum(state == 'zero'))
    n_cens = int(np.sum(state == 'cens'))
    n_front = int(np.sum(state == 'front'))
    p0 = n_zero / N
    d_front = d50s[state == 'front']
    q5, q50, q95 = (np.quantile(d_front, p) for p in (0.05, 0.5, 0.95)) \
        if n_front else (np.nan, np.nan, np.nan)
    frac_extrap = float(np.mean(tf[state == 'front'] > 433.15)) if n_front else np.nan
    # sous-ensemble sans extrapolation (sec)
    d_noext = d_front[tf[state == 'front'] <= 433.15] if n_front else np.array([])
    q50_noext = float(np.quantile(d_noext, 0.5)) if len(d_noext) else np.nan
    summary[f'{mat}_{kin}'] = {
        'P_d50_zero': p0, 'n_censored': n_cens,
        'n_front': n_front, 'quantiles_mm_fronts_only':
            {'q5': float(q5), 'q50': float(q50), 'q95': float(q95)},
        'mean_mm_fronts_only': float(np.mean(d_front)) if n_front else np.nan,
        'frac_front_extrapolated_Dz': frac_extrap,
        'q50_mm_excluding_extrapolated': q50_noext}
    print(f"  {mat} {kin:4s}: P(d50=0)={p0:.3f} ; censuré={n_cens} ; fronts={n_front} ; "
          f"q50={q50:5.1f} mm [{q5:4.1f}, {q95:5.1f}] ; mean={np.mean(d_front):5.1f} ; "
          f"extrapolation D/z : {frac_extrap*100:.1f} % ; "
          f"q50 sans extrapolation = {q50_noext:5.1f} mm")
    with open(OUT / f'phase3D_samples_{mat}_{kin}.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['eps', 'q_kWm2', 'scenario', 'state', 'd50_mm', 'T_front_K'])
        for k in range(0, N, 20):   # sous-échantillon 1/20 pour le CSV (illustration)
            w.writerow([round(eps[k], 3), round(q[k] / 1e3, 0), scen[k],
                        state[k], ('' if np.isnan(d50s[k]) else round(d50s[k], 2)),
                        ('' if np.isnan(tf[k]) else round(tf[k], 1))])

print("\n=== 3D v2 : sensibilité locale (one-at-a-time, point de référence) ===")
print("  (ce n'est PAS un tornado conditionnel — précision GPT2001)")
for mat in ('SS', 'Ti'):
    for kin in ('wet', 'dry'):
        eps = RNG.triangular(0.5, 0.8, 0.95, N)
        q = 10**RNG.uniform(np.log10(1e5), np.log10(5e5), N)
        if kin == 'dry':
            set_dry(*DRY_SCEN[0][:2])
            D, st, Tf = results[(mat, kin)]['scen'][0]
        else:
            D, st, Tf = results[(mat, kin)]['D'], results[(mat, kin)]['st'], \
                        results[(mat, kin)]['Tf']
        e_lo, e_hi = np.quantile(eps, 0.1), np.quantile(eps, 0.9)
        q_lo = 10**np.quantile(np.log10(q), 0.1)
        q_hi = 10**np.quantile(np.log10(q), 0.9)
        em, qm = 0.8, float(np.exp(np.mean(np.log(q))))
        _, dm, _ = interp_cell(em, qm, D, st, Tf)
        _, de_lo, _ = interp_cell(e_lo, qm, D, st, Tf)
        _, de_hi, _ = interp_cell(e_hi, qm, D, st, Tf)
        _, dq_lo, _ = interp_cell(em, q_lo, D, st, Tf)
        _, dq_hi, _ = interp_cell(em, q_hi, D, st, Tf)
        print(f"  {mat} {kin:4s}: d50(ref)={dm:5.1f} mm ; ε[{e_lo:.2f},{e_hi:.2f}] -> "
              f"[{de_lo:5.1f},{de_hi:5.1f}] ; q[{q_lo/1e3:4.0f},{q_hi/1e3:4.0f} kW] -> "
              f"[{dq_lo:5.1f},{dq_hi:5.1f}]")

with open(OUT / 'phase3D_summary.json', 'w') as f:
    json.dump({'N': N, 'eps_dist': 'triangular(0.5,0.8,0.95)',
               'q_dist': 'log-uniform [100,500] kW/m2',
               'dry_scenarios': {str(k): v for k, v in DRY_SCEN.items()},
               'states': 'zero=all survive / front / censored=no 50% survival within domain',
               'note': 'scenario analysis, not experimental probability propagation; '
                       'CSV stores 1-in-20 subsample, statistics use all draws',
               'results': summary}, f, indent=2, ensure_ascii=False)
print(f"\n-> {OUT}/phase3D_*.csv + phase3D_summary.json")

import csv as _csv
fig, axes = plt.subplots(2, 2, figsize=(8.6, 6.6))
for ax, (mat, kin) in zip(axes.ravel(), COMBOS):
    with open(OUT / f'phase3D_samples_{mat}_{kin}.csv') as f:
        rows = list(_csv.reader(f))[1:]
    d = np.array([float(r[4]) for r in rows if r[4] != ''])
    ax.hist(d[d > 0], bins=60, color='#0072B2', alpha=0.8)
    p0 = sum(1 for r in rows if r[3] == 'zero') / len(rows)
    ax.axvline(np.median(d[d > 0]), color='#D55E00', lw=1.2)
    ax.set_title(f"{mat} — {kin}  (P(d50=0)≈{p0:.2f}, fronts>0 uniquement)", fontsize=9)
    ax.set_xlabel('$d_{50}$ (mm)')
plt.tight_layout()
plt.savefig(OUT / 'fig8_montecarlo_d50.png', dpi=200, bbox_inches='tight')
print('-> fig8_montecarlo_d50.png (fronts > 0 uniquement ; sous-échantillon 1/20)')
