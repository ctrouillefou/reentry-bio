#!/usr/bin/env python3
# ============================================================================
# Phase 3E/3F — v2 (revue technique GPT2001, 2026-12-09)
# Corrections :
#  - géométrie plaque COHÉRENTE : d_f = Lc/10, V = Lc²·d_f = Lc³/10,
#    m = ρ_f·Lc³/10, surface totale exposée A = 2Lc² + 4·Lc·d_f = 2,4Lc² ;
#  - la survie n'utilise PLUS max(0, 1−2·d50/d_f) : on intègre le PROFIL LOCAL
#    de survie S(x) du Level 2 sur l'épaisseur, chauffage deux faces :
#    S_eff(Lc) = (1/d_f)·∫₀^{d_f} S(x)·S(d_f−x) dx ;
#  - S_org : profil d'ablation (S=1 hors des couches δ_abl sous chaque face,
#    pyrolyse non limitante) → S_eff,org = max(0, 1−2·δ_abl/d_f) ;
#  - scénario f_org = 10⁻⁷ ajouté ; bioburden appliqué à toute la surface des
#    fragments = hypothèse MAJORANTE (faces de fracture fraîches) — affichée.
# Aucune conversion CFU ↔ masse.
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

def size_dist(Lc_min):
    """Plaque Lc×Lc×d_f, d_f = Lc/10 — géométrie interne cohérente."""
    Lc = np.geomspace(Lc_min, 0.5, 300)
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
    return dict(Lc=Lc, d_f=d_f, N=N, A_tot=A_tot, med_num=med_num,
                med_mass=med_mass, med_area=med_area, S_mean_mass=S_mean_mass,
                S_mean_area=S_mean_area)

# --- profils locaux de survie S(x) (Level 2) ---------------------------------
XG = np.linspace(0, 0.05, 2501)          # 0..50 mm, grille fine
def spore_profile(mat, q):
    r = tnp.solve(q, mat, 'wet', eps=0.8, L=0.06, nx=400, dt=0.1)
    return np.interp(XG, r['x'], r['chi'])

PROF = {('SS', 300): spore_profile('SS', 3e5),
        ('SS', 500): spore_profile('SS', 5e5),
        ('Ti', 300): spore_profile('Ti', 3e5)}

def S_eff_profile(d_f, prof):
    """∫₀^{d_f} S(x)·S(d_f−x) dx / d_f — chauffage deux faces."""
    out = np.empty_like(d_f)
    for i, dd in enumerate(d_f):
        mask = XG <= dd
        S_rev = np.interp(dd - XG[mask], XG, prof)
        out[i] = np.trapezoid(prof[mask] * S_rev, XG[mask]) / dd
    return out

SCEN = [('SS wet, q=300', 'SS', 300, 4.6), ('SS wet, q=500', 'SS', 500, 12.4),
        ('Ti wet, q=300', 'Ti', 300, 9.1)]
F_ORG = {'f=1e-7 (bas)': 1e-7, 'f=1e-6 (films de surface)': 1e-6,
         'f=1e-4 (moyen)': 1e-4, 'f=1e-3 (composites/payloads)': 1e-3}

print("=== 3F v2 : distribution de tailles (plaque cohérente, NASA SBM) ===")
for Lc_min in (5e-3, 5e-2):
    d = size_dist(Lc_min)
    print(f"  Lc_min = {Lc_min*1e3:4.0f} mm : N(>Lc_min) = {d['N']:.2e} /Gg ; "
          f"Lc médian (nb) = {d['med_num']*1e3:5.1f} mm ; (masse) = {d['med_mass']*1e3:5.0f} mm ; "
          f"(surface) = {d['med_area']*1e3:5.0f} mm ; A_tot = {d['A_tot']:.2e} m²/Gg")

print("\n=== 3E v2 : budgets PAR AN (11 Gg/an [2]) — profils de survie intégrés ===")
print("  [hypothèse majorante : bioburden sur TOUTE la surface des fragments]")
cfu_rows = []
for Lc_min in (5e-3, 5e-2):
    d = size_dist(Lc_min)
    for lab, mat, qkw, d50_ref in SCEN:
        S_eff = S_eff_profile(d['d_f'], PROF[(mat, qkw)])
        sbar = d['S_mean_area'](S_eff)
        N_perGg = BIO['logmean'] * d['A_tot'] * sbar
        print(f"  Lc_min={Lc_min*1e3:4.0f} mm | {lab:>16} : <S>_aire = {sbar:5.3f} ; "
              f"{N_perGg:.2e} CFU/Gg ; {N_perGg*11:.2e} CFU/an "
              f"[{N_perGg*11*BIO['min']/BIO['logmean']:.1e}, "
              f"{N_perGg*11*BIO['max']/BIO['logmean']:.1e}]")
        cfu_rows.append([Lc_min, lab, sbar, N_perGg * 11,
                         N_perGg * 11 * BIO['min'] / BIO['logmean'],
                         N_perGg * 11 * BIO['max'] / BIO['logmean']])

print("  -- Budget massique organique --")
mass_rows = []
for Lc_min in (5e-3, 5e-2):
    d = size_dist(Lc_min)
    S_org = np.clip(1 - 2 * D_ABL / d['d_f'], 0, None)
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
    S_org = np.clip(1 - 2 * dab / d['d_f'], 0, None)
    print(f"    δ_abl = {dab*1e3:4.1f} mm : <S_org>_masse = {d['S_mean_mass'](S_org):5.3f}")

with open(OUT / 'phase3EF_budget.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['type', 'Lc_min_mm', 'scenario', 'S_mean', 'value1', 'value2', 'value3'])
    for r in cfu_rows:
        w.writerow(['CFU_yr', r[0]*1e3, r[1], round(r[2], 4), f"{r[3]:.3e}",
                    f"{r[4]:.3e}", f"{r[5]:.3e}"])
    for r in mass_rows:
        w.writerow(['mass_kg_yr', r[0]*1e3, '', round(r[4], 4), round(r[2], 2),
                    round(r[3], 2), ''])

# --- Fig. 5 ------------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.6))
ax = axes[0]
x = np.arange(3)
for i, Lc_min in enumerate((5e-3, 5e-2)):
    vals = [r[3] for r in cfu_rows if r[0] == Lc_min]
    lo = [r[4] for r in cfu_rows if r[0] == Lc_min]
    hi = [r[5] for r in cfu_rows if r[0] == Lc_min]
    err = np.array([[vals[j] - lo[j], hi[j] - vals[j]] for j in range(3)]).T
    ax.bar(x + 0.19 * i - 0.095, vals, width=0.19, yerr=err, capsize=2.5,
           color=['#0072B2', '#D55E00'][i], alpha=0.85,
           label=f'Lc ≥ {Lc_min*1e3:.0f} mm')
ax.set_yscale('log'); ax.set_ylim(1e6, 1e19)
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
