#!/usr/bin/env python3
# ============================================================================
# Phase 3E/3F — Budget biologique (CFU) et budget massique organique SÉPARÉS,
# avec distribution de tailles de fragments (NASA Standard Breakup Model).
# Conventions v2.3. Hypothèses EXPLICITES et EXPLORATOIRES ; AUCUNE conversion
# CFU <-> masse (précision GPT2001).
#
# 3F : N(>Lc) = 6·c·Lc^(−1,6) (NASA SBM) ; densité n(Lc) ∝ Lc^(−2,6) ;
#      normalisation : masse totale des fragments = masse du parent.
#      Géométrie : plaque — épaisseur d_f = Lc/10, surface A = 2·Lc²,
#      masse m = ρ_f·Lc³ (cube équivalent, ρ_f = 2700 kg/m³).
#      Coupure basse Lc_min ∈ {5 mm, 5 cm} : la surface totale (et donc le
#      budget CFU) est dominée par les petits fragments — sensibilité affichée.
# 3E : N_surv = bioburden × A_tot × <S_spore>_aire ;
#      M_org,surv = f_org × M_parent × <S_org>_masse ;
#      S_spore(Lc) = max(0, 1 − 2·d50/d_f) (deux faces chauffées) ;
#      S_org(Lc)   = max(0, 1 − 2·δ_abl/d_f) (ablation δ_abl = 1 mm ;
#      pyrolyse non limitante en profondeur — résultats 2B/2C).
# ============================================================================
import csv
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid

OUT = Path(__file__).parent / 'outputs'
OUT.mkdir(exist_ok=True)

RHO_F = 2700.0          # kg/m³ fragment (alliage léger) — exploratoire
D_ABL = 1e-3            # m, couche ablatée en surface — exploratoire
Gg = 1e6                # kg
REENTRY_MASS = 11.0 * Gg  # kg/an [2]
BIO = {'min': 1e4, 'logmean': 10**6.5, 'max': 1e9}   # CFU/m² [4]

def size_dist(Lc_min):
    Lc = np.geomspace(Lc_min, 0.5, 300)
    n_dens = Lc**(-2.6)
    m_frag = RHO_F * Lc**3
    A_frag = 2.0 * Lc**2
    c_norm = Gg / np.trapezoid(n_dens * m_frag, Lc)      # fragments par Gg de parent
    N = c_norm * np.trapezoid(n_dens, Lc)
    A_tot = c_norm * np.trapezoid(n_dens * A_frag, Lc)   # m² par Gg
    def cum(f):
        c = cumulative_trapezoid(f, Lc, initial=0.0)
        return c / c[-1]
    med_num = float(np.interp(0.5, cum(n_dens), Lc))
    med_mass = float(np.interp(0.5, cum(n_dens * m_frag), Lc))
    med_area = float(np.interp(0.5, cum(n_dens * A_frag), Lc))
    d_f = Lc / 10.0
    def S_spore(d50_mm):
        return np.clip(1 - 2 * d50_mm * 1e-3 / d_f, 0, None)
    def S_mean_mass(S):
        return float(np.trapezoid(n_dens * m_frag * S, Lc)
                     / np.trapezoid(n_dens * m_frag, Lc))
    def S_mean_area(S):
        return float(np.trapezoid(n_dens * A_frag * S, Lc)
                     / np.trapezoid(n_dens * A_frag, Lc))
    S_org = np.clip(1 - 2 * D_ABL / d_f, 0, None)
    return dict(Lc=Lc, N=N, A_tot=A_tot, med_num=med_num, med_mass=med_mass,
                med_area=med_area, S_spore=S_spore, S_mean_mass=S_mean_mass,
                S_mean_area=S_mean_area, S_org_mean_mass=S_mean_mass(S_org))

SCEN_SPORE = [('SS wet, q=300', 4.6), ('SS wet, q=500', 12.4), ('Ti wet, q=300', 9.1)]
F_ORG = {'f=1e-6 (films de surface)': 1e-6, 'f=1e-4 (moyen)': 1e-4,
         'f=1e-3 (composites/payloads)': 1e-3}

print("=== 3F : distribution de tailles (NASA SBM, par Gg de parent) ===")
rows = []
for Lc_min in (5e-3, 5e-2):
    d = size_dist(Lc_min)
    print(f"  Lc_min = {Lc_min*1e3:4.0f} mm : N(>Lc_min) = {d['N']:.2e} /Gg ; "
          f"Lc médian (nombre) = {d['med_num']*1e3:5.1f} mm ; (masse) = {d['med_mass']*1e3:5.0f} mm ; "
          f"(surface) = {d['med_area']*1e3:5.0f} mm ; A_tot = {d['A_tot']:.2e} m²/Gg")

print("\n=== 3E : budgets PAR AN (11 Gg/an [2]) ===")
print("  -- Budget CFU (viabilité spores) --")
cfu_rows = []
for Lc_min in (5e-3, 5e-2):
    d = size_dist(Lc_min)
    for lab, d50 in SCEN_SPORE:
        S = d['S_spore'](d50)
        sbar = d['S_mean_area'](S)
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
    for lab, f_org in F_ORG.items():
        M_init = f_org * REENTRY_MASS
        M_surv = M_init * d['S_org_mean_mass']
        print(f"  Lc_min={Lc_min*1e3:4.0f} mm | {lab:>26} : M_init = {M_init:8.1f} kg/an ; "
              f"<S_org>_masse = {d['S_org_mean_mass']:5.3f} ; M_surv = {M_surv:8.1f} kg/an")
        mass_rows.append([Lc_min, f_org, M_init, M_surv, d['S_org_mean_mass']])

print("  -- Sensibilité à l'épaisseur ablatée δ_abl (masse, Lc_min=5 mm) --")
for dab in (0.5e-3, 1e-3, 2e-3, 5e-3):
    d = size_dist(5e-3)
    S_org = np.clip(1 - 2 * dab / (d['Lc'] / 10.0), 0, None)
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

# --- Fig. 5 (remplace l'ancienne) --------------------------------------------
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
           label=f'Lc ≥ {Lc_min*1e3:.0f} mm' if i == 0 else f'Lc ≥ {Lc_min*1e3:.0f} mm')
ax.set_yscale('log'); ax.set_ylim(1e6, 1e19)
ax.set_xticks(x); ax.set_xticklabels(['SS, 300', 'SS, 500', 'Ti, 300'], fontsize=7)
ax.set_ylabel('$N_{surv}$ (CFU yr$^{-1}$)')
ax.set_title('(a) Biological budget (viable spores)', fontsize=9)
ax.legend(fontsize=6.5); ax.grid(axis='y', alpha=0.3, which='both')
ax = axes[1]
x = np.arange(3)
for i, Lc_min in enumerate((5e-3, 5e-2)):
    vals = [r[3] for r in mass_rows if r[0] == Lc_min]
    ax.bar(x + 0.19 * i - 0.095, vals, width=0.19, color=['#009E73', '#E69F00'][i],
           alpha=0.85, label=f'Lc ≥ {Lc_min*1e3:.0f} mm' if i == 0 else f'Lc ≥ {Lc_min*1e3:.0f} mm')
ax.set_yscale('log')
ax.set_xticks(x); ax.set_xticklabels(['$10^{-6}$', '$10^{-4}$', '$10^{-3}$'], fontsize=8)
ax.set_xlabel('organic mass fraction $f_{org}$ (scenarios)')
ax.set_ylabel('$M_{org,surv}$ (kg yr$^{-1}$)')
ax.set_title('(b) Organic mass budget (after surface ablation)', fontsize=9)
ax.legend(fontsize=6.5); ax.grid(axis='y', alpha=0.3, which='both')
plt.tight_layout()
plt.savefig(OUT / 'fig5_budget.png', dpi=200, bbox_inches='tight')
print(f"\n-> {OUT}/phase3EF_budget.csv + fig5_budget.png")
