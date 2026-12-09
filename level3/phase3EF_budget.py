#!/usr/bin/env python3
# ============================================================================
# Phase 3E/3F — v3 (revue finale GPT2001, 2026-12-09)
# Correction majeure : la survie des spores est calculée sur la solution EXACTE
# d'une PLAQUE FINIE chauffée sur ses DEUX faces (BC Robin des deux côtés) —
# plus de composition de deux profils semi-infinis (fausse pour les plaques
# minces : les deux fronts thermiques se recouvrent, et une plaque mince tend
# vers l'équilibre radiatif uniforme ~1600 K → stérilisée).
#   - d_f ≤ 2 mm : modèle lumped (capacité) — 2·(q_abs − εσ(T⁴−T_amb⁴)) ;
#   - d_f > 2 mm : solveur Level 2, bc_right='robin' (domaine = épaisseur).
# Les chants (4·Lc·d_f) sont traités avec la même survie moyenne que les faces
# (hypothèse affichée). Budget organique : ablation géométrique deux faces,
# δ_abl exploratoire. Bioburden sur toute la surface = MAJORANT affiché.
# Aucune conversion CFU <-> masse.
# ============================================================================
import csv
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'level2_v2'))
import thermal_1d_np as tnp

OUT = Path(__file__).parent / 'outputs'
OUT.mkdir(exist_ok=True)

RHO_F = 2700.0            # kg/m³ fragment (alliage léger) — exploratoire
D_ABL = 1e-3              # m, couche ablatée en surface — exploratoire
Gg = 1e6                  # kg
REENTRY_MASS = 11.0 * Gg  # kg/an [2]
BIO = {'min': 1e4, 'logmean': 10**6.5, 'max': 1e9}   # CFU/m² [4]
EPS = 0.8
SIGMA, T0 = tnp.SIGMA, tnp.T0

LCG = np.geomspace(5e-3, 0.5, 90)

# --- survie spores : PLAQUE FINIE, deux faces chauffées -----------------------
def lumped(d_f, q_peak, mat):
    """Plaque mince : T uniforme, implicite linéarisé (terme T⁴ raide).
    dT/dt = 2[q_abs(t) − εσ(T⁴−T_amb⁴)]/(ρcₚ·d_f)"""
    rho_cp = tnp.MATERIALS[mat]['rho_cp']
    dt = 0.02
    t = 0.0
    T = T0
    F = 0.0
    c = 2.0 / (rho_cp * d_f)
    while t < tnp.T_END - 1e-12:
        q_abs = EPS * tnp.heat_flux(t, q_peak)
        T3 = T**3
        T = (T + dt * c * (q_abs + EPS * SIGMA * (3 * T3 * T + T0**4))) \
            / (1.0 + dt * c * 4.0 * EPS * SIGMA * T3)
        T = max(T, T0)
        k = tnp._k_rate('wet', np.array([T]))[0]
        F += k * dt
        t += dt
    return float(np.exp(-F))

def plate_survival(mat, q_peak, Lc_max=0.5):
    """S̄(d_f) = survie moyenne sur l'épaisseur, plaque finie deux faces."""
    grid = np.geomspace(5e-3, Lc_max, 90)
    out = np.empty(len(grid))
    for i, Lc in enumerate(grid):
        d_f = Lc / 10.0
        if d_f <= 2e-3:
            out[i] = lumped(d_f, q_peak, mat)
        else:
            alpha = tnp.MATERIALS[mat]['alpha']
            dt_i = min(0.2, max(0.02, d_f**2 / (4 * alpha) * 0.5))
            r = tnp.solve(q_peak, mat, 'wet', eps=EPS, L=d_f, nx=200, dt=dt_i,
                          bc_right='robin')
            out[i] = float(np.mean(r['chi']))
    return grid, out

def size_dist(Lc_min, Lc_max=0.5):
    Lc = np.geomspace(Lc_min, Lc_max, 90)
    d_f = Lc / 10.0
    n_dens = Lc**(-2.6)
    m_frag = RHO_F * Lc**3 / 10.0
    A_frag = 2.0 * Lc**2 + 4.0 * Lc * d_f          # surface TOTALE exposée
    c_norm = Gg / np.trapezoid(n_dens * m_frag, Lc)
    N = c_norm * np.trapezoid(n_dens, Lc)
    A_tot = c_norm * np.trapezoid(n_dens * A_frag, Lc)
    def cum(f):
        c = cumulative_trapezoid(f, Lc, initial=0.0)
        return c / c[-1]
    med_num = float(np.interp(0.5, cum(n_dens), Lc))
    med_mass = float(np.interp(0.5, cum(n_dens * m_frag), Lc))
    med_area = float(np.interp(0.5, cum(n_dens * A_frag), Lc))
    def S_mean_mass(S):
        return float(np.trapezoid(n_dens * m_frag * S, Lc)
                     / np.trapezoid(n_dens * m_frag, Lc))
    def S_mean_area(S):
        return float(np.trapezoid(n_dens * A_frag * S, Lc)
                     / np.trapezoid(n_dens * A_frag, Lc))
    return dict(Lc=Lc, N=N, A_tot=A_tot, med_num=med_num, med_mass=med_mass,
                med_area=med_area, S_mean_mass=S_mean_mass,
                S_mean_area=S_mean_area)

print("=== 3F v3 : distribution de tailles (plaque cohérente, NASA SBM) ===")
for Lc_min in (5e-3, 5e-2):
    for Lc_max in (0.5, 2.0):
        d = size_dist(Lc_min, Lc_max)
        print(f"  Lc_min = {Lc_min*1e3:4.0f} mm, Lc_max = {Lc_max:4.1f} m : "
              f"N(>Lc_min) = {d['N']:.2e} /Gg ; Lc médian (masse) = {d['med_mass']*1e3:5.0f} mm ; "
              f"(surface) = {d['med_area']*1e3:5.0f} mm ; A_tot = {d['A_tot']:.2e} m²/Gg")

print("\n=== 3E v3 : survie plaques finies (deux faces) ===")
SCEN = [('SS wet, q=300', 'SS', 3e5), ('SS wet, q=500', 'SS', 5e5),
        ('Ti wet, q=300', 'Ti', 3e5)]
for lab, mat, q in SCEN:
    g, S = plate_survival(mat, q, Lc_max=2.0)
    print(f"  {lab:>16} : S̄(d_f) = {S[0]:.3e} à Lc=5mm ; {float(np.interp(0.1, g, S)):.3f} à Lc=100mm ; "
          f"{float(np.interp(0.3, g, S)):.3f} à Lc=300mm ; {float(np.interp(0.5, g, S)):.3f} à Lc=500mm ; "
          f"{float(np.interp(1.0, g, S)):.3f} à Lc=1m ; {float(np.interp(2.0, g, S)):.3f} à Lc=2m")

print("\n  -- Budget CFU (viabilité spores), PAR AN, 11 Gg/an [2] --")
print("  [bioburden sur TOUTE la surface des fragments = MAJORANT ; chants traités\n"
      "   comme les faces — hypothèses affichées]")
cfu_rows = []
for Lc_min in (5e-3, 5e-2):
    for Lc_max in (0.5, 2.0):
        d = size_dist(Lc_min, Lc_max)
        for lab, mat, q in SCEN:
            g, S_full = plate_survival(mat, q, Lc_max=Lc_max)
            S_int = np.interp(d['Lc'], g, S_full)
            sbar = d['S_mean_area'](S_int)
            N_perGg = BIO['logmean'] * d['A_tot'] * sbar
            print(f"  Lc∈[{Lc_min*1e3:4.0f}mm,{Lc_max:4.1f}m] | {lab:>16} : <S>_aire = {sbar:6.4f} ; "
                  f"{N_perGg:.2e} CFU/Gg ; {N_perGg*11:.2e} CFU/an "
                  f"[{N_perGg*11*BIO['min']/BIO['logmean']:.1e}, "
                  f"{N_perGg*11*BIO['max']/BIO['logmean']:.1e}]")
            cfu_rows.append([Lc_min, Lc_max, lab, sbar, N_perGg * 11,
                             N_perGg * 11 * BIO['min'] / BIO['logmean'],
                             N_perGg * 11 * BIO['max'] / BIO['logmean']])

print("  -- Budget massique organique (ablation deux faces) --")
mass_rows = []
F_ORG = {'f=1e-7 (bas)': 1e-7, 'f=1e-6 (films de surface)': 1e-6,
         'f=1e-4 (moyen)': 1e-4, 'f=1e-3 (composites/payloads)': 1e-3}
for Lc_min in (5e-3, 5e-2):
    d = size_dist(Lc_min, 0.5)
    S_org = np.clip(1 - 2 * D_ABL / (d['Lc'] / 10.0), 0, None)
    S_org_m = d['S_mean_mass'](S_org)
    for lab, f_org in F_ORG.items():
        M_init = f_org * REENTRY_MASS
        M_surv = M_init * S_org_m
        print(f"  Lc_min={Lc_min*1e3:4.0f} mm | {lab:>26} : M_init = {M_init:8.1f} kg/an ; "
              f"<S_org>_masse = {S_org_m:5.3f} ; M_surv = {M_surv:8.1f} kg/an")
        mass_rows.append([Lc_min, f_org, M_init, M_surv, S_org_m])

print("  -- Sensibilité à l'épaisseur ablatée δ_abl (Lc_min=5 mm) --")
for dab in (0.5e-3, 1e-3, 2e-3, 5e-3):
    d = size_dist(5e-3)
    S_org = np.clip(1 - 2 * dab / (d['Lc'] / 10.0), 0, None)
    print(f"    δ_abl = {dab*1e3:4.1f} mm : <S_org>_masse = {d['S_mean_mass'](S_org):5.3f}")

with open(OUT / 'phase3EF_budget.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['type', 'Lc_min_mm', 'Lc_max_m', 'scenario', 'S_mean', 'value1',
                'value2', 'value3'])
    for r in cfu_rows:
        w.writerow(['CFU_yr', r[0]*1e3, r[1], r[2], round(r[3], 6), f"{r[4]:.3e}",
                    f"{r[5]:.3e}", f"{r[6]:.3e}"])
    for r in mass_rows:
        w.writerow(['mass_kg_yr', r[0]*1e3, '', round(r[4], 4), round(r[2], 2),
                    round(r[3], 2), ''])

# --- Fig. 5 ------------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.6))
ax = axes[0]
x = np.arange(3)
for i, Lc_max in enumerate((0.5, 2.0)):
    vals = [r[4] for r in cfu_rows if r[1] == Lc_max and r[0] == 5e-3]
    lo = [r[5] for r in cfu_rows if r[1] == Lc_max and r[0] == 5e-3]
    hi = [r[6] for r in cfu_rows if r[1] == Lc_max and r[0] == 5e-3]
    err = np.array([[vals[j] - lo[j], hi[j] - vals[j]] for j in range(3)]).T
    ax.bar(x + 0.19 * i - 0.095, vals, width=0.19, yerr=err, capsize=2.5,
           color=['#0072B2', '#D55E00'][i], alpha=0.85,
           label=f'Lc ≤ {Lc_max:4.1f} m')
ax.set_yscale('log'); ax.set_ylim(1e0, 1e15)
ax.set_xticks(x); ax.set_xticklabels(['SS, 300', 'SS, 500', 'Ti, 300'], fontsize=7)
ax.set_ylabel('$N_{surv}$ (CFU yr$^{-1}$)')
ax.set_title('(a) Biological budget (viable spores)', fontsize=9)
ax.legend(fontsize=6.5); ax.grid(axis='y', alpha=0.3, which='both')
ax = axes[1]
x = np.arange(4)
for i, Lc_min in enumerate((5e-3, 5e-2)):
    vals = [r[3] for r in mass_rows if r[0] == Lc_min]
    ax.bar(x + 0.19 * i - 0.095, vals, width=0.19, color=['#009E73', '#E69F00'][i],
           alpha=0.85, label=f'Lc ≥ {Lc_min*1e3:.0f} mm')
ax.set_yscale('log')
ax.set_xticks(x)
ax.set_xticklabels(['$10^{-7}$', '$10^{-6}$', '$10^{-4}$', '$10^{-3}$'], fontsize=8)
ax.set_xlabel('organic mass fraction $f_{org}$ (scenarios)')
ax.set_ylabel('$M_{org,surv}$ (kg yr$^{-1}$)')
ax.set_title('(b) Organic mass budget (after surface ablation)', fontsize=9)
ax.legend(fontsize=6.5); ax.grid(axis='y', alpha=0.3, which='both')
plt.tight_layout()
plt.savefig(OUT / 'fig5_budget.png', dpi=200, bbox_inches='tight')
print(f"\n-> {OUT}/phase3EF_budget.csv + fig5_budget.png")
