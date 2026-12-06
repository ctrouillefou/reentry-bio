#!/usr/bin/env python3
# ============================================================================
# reentry_bio_level1.py — Modèle Niveau 1 (0-D, Arrhenius) — REENTRY-BIO
# Auteur : K2000 (Chatbox) — session 2026-12-06
# Corrections Phoenix (session 2026-12-06) :
#   - Fusion survival_spores (un seul def, mode wet/dry)
#   - Matériau Al cohérent (α = k/ρcp = 7,0e-5)
#   - Plancher d'affichage S ≥ 1e-10
#   - Légende lower right
# ============================================================================

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import argparse
import time
import json

# ----------------------------------------------------------------------------
# 1. CONSTANTES PHYSIQUES
# ----------------------------------------------------------------------------
R_GAS   = 8.314          # J/mol/K
SIGMA   = 5.67e-8        # W/m²/K⁴
EPS     = 0.8            # émissivité
T0      = 293.15         # K (20 °C)

# ----------------------------------------------------------------------------
# 2. MATÉRIAUX DE BLINDAGE (α = k / ρcp, cohérent)
# ----------------------------------------------------------------------------
MATERIALS = {
    'Al':  {'alpha': 7.0e-5, 'k': 167.0, 'rho_cp': 2.4e6, 'name': 'Aluminium (alloy)'},
    'Ti':  {'alpha': 9.0e-6, 'k':  21.9, 'rho_cp': 2.4e6, 'name': 'Titane'},
    'SS':  {'alpha': 4.0e-6, 'k':  16.2, 'rho_cp': 4.0e6, 'name': 'Inox 304'},
}

# ----------------------------------------------------------------------------
# 3. CINÉTIQUE DE PYROLYSE (matière organique, proxy cellulose)
#    Source : Antal & Várhegyi (1998), doi:10.1021/ie970144v
# ----------------------------------------------------------------------------
EA_PYRO = 2.38e5         # J/mol (238 kJ/mol)
A_PYRO  = 1.0e13         # s⁻¹ (défaut conservateur)

# ----------------------------------------------------------------------------
# 4. CINÉTIQUE D'INACTIVATION DES SPORES
#    Source : Setlow (2006), doi:10.1111/j.1365-2672.2005.02736.x
#    Présentation dans le papier : D/z (D₁₂₁=18 s, z=10 °C), pas A/Ea.
# ----------------------------------------------------------------------------
# --- Humide (conservateur) ---
D121_WET = 0.3 * 60.0    # s (0,3 min)
Z_WET    = 10.0          # °C
T_REF    = 121.0 + 273.15  # K
EA_VIAB  = np.log(10) * R_GAS * T_REF**2 / Z_WET   # ≈ 3,0e5 J/mol
A_VIAB   = np.log(10) / D121_WET * np.exp(EA_VIAB / (R_GAS * T_REF))  # ≈ 3,3e38 s⁻¹

# --- Sec (biofilms secs, [10] : ~1000× plus résistant) ---
D160_DRY = 1.5 * 60.0    # s (1,5 min)
Z_DRY    = 20.0          # °C
T_REF_D  = 160.0 + 273.15
EA_DRY   = np.log(10) * R_GAS * T_REF_D**2 / Z_DRY        # ≈ 1,8e5 J/mol
A_DRY    = np.log(10) / D160_DRY * np.exp(EA_DRY / (R_GAS * T_REF_D))

# ----------------------------------------------------------------------------
# 5. SCÉNARIO THERMIQUE DE RENTRÉE
# ----------------------------------------------------------------------------
TAU     = 30.0           # s
T_PEAK  = 1.5 * TAU      # s
SIGMA_T = 0.5 * TAU      # s
T_END   = 3.0 * TAU      # s

def heat_flux(t, q_peak):
    """Flux thermique surfacique (W/m²) — profil gaussien."""
    return q_peak * np.exp(-((t - T_PEAK) / SIGMA_T)**2)

def T_surface(t, q_peak):
    """Température de surface à l'équilibre radiatif (K)."""
    return (heat_flux(t, q_peak) / (EPS * SIGMA))**0.25

# ----------------------------------------------------------------------------
# 6. TEMPÉRATURE INTÉRIEURE — MODÈLE QUASI-STATIONNAIRE
#    Conservative en deux sens (à documenter dans le papier) :
#    (i) atténuation exp(-d/δ) ; (ii) limitation par capacité thermique.
# ----------------------------------------------------------------------------
def T_interior(t, x, q_peak, mat):
    if x <= 0:
        return T_surface(t, q_peak)

    alpha  = MATERIALS[mat]['alpha']
    rho_cp = MATERIALS[mat]['rho_cp']
    delta  = np.sqrt(alpha * TAU)
    tau_diff = x**2 / (np.pi**2 * alpha)
    tau_cool = x**2 / (4 * alpha)

    T_surf = T_surface(t, q_peak)
    attenuation = np.exp(-x / delta)
    fill = min(1.0, t / tau_diff)

    # Refroidissement après le pic (double conservativité, documentée)
    if t > T_PEAK:
        cool = np.exp(-(t - T_PEAK) / tau_cool)
    else:
        cool = 1.0

    T_int = T0 + (T_surf - T0) * attenuation * fill * cool

    # Limitation par capacité thermique
    Q_pic = q_peak * TAU * 0.5
    T_max_capacity = T0 + Q_pic / (rho_cp * x)

    return min(T_int, T_max_capacity)

# ----------------------------------------------------------------------------
# 7. SURVIE — SOLUTION ANALYTIQUE
# ----------------------------------------------------------------------------
def survival_organic(q_peak, d, mat, n_time=300):
    """Fraction de matière organique survivante S = exp(−∫k(t)dt)."""
    t_eval = np.linspace(0, T_END, n_time)
    T_int  = np.array([T_interior(t, d, q_peak, mat) for t in t_eval])
    k_t    = A_PYRO * np.exp(-EA_PYRO / (R_GAS * T_int))
    integral = np.trapezoid(k_t, t_eval)
    return max(0.0, min(1.0, np.exp(-integral)))

def survival_spores(q_peak, d, mat, n_time=300, mode='wet'):
    """Fraction de spores viables S = exp(−∫k(t)dt).
    mode='wet' : D121=18 s, z=10 °C (Setlow 2006) — conservateur
    mode='dry' : D160=90 s, z=20 °C (idem, [10] ×1000 sec vs humide)
    """
    Ea_v, A_v = (EA_VIAB, A_VIAB) if mode == 'wet' else (EA_DRY, A_DRY)
    t_eval = np.linspace(0, T_END, n_time)
    T_int  = np.array([T_interior(t, d, q_peak, mat) for t in t_eval])
    k_t    = A_v * np.exp(-Ea_v / (R_GAS * T_int))
    integral = np.trapezoid(k_t, t_eval)
    return max(0.0, min(1.0, np.exp(-integral)))

# ----------------------------------------------------------------------------
# 8. VERSION PHOENIX (pour comparaison)
# ----------------------------------------------------------------------------
def T_interior_phoenix(t, x, q_peak, mat):
    """Approximation exp(-x/δ) — NON conservative, à ne pas utiliser."""
    alpha = MATERIALS[mat]['alpha']
    delta = np.sqrt(alpha * TAU)
    T_surf = T_surface(t, q_peak)
    return T0 + (T_surf - T0) * np.exp(-x / delta)

def survival_organic_phoenix(q_peak, d, mat, n_time=300):
    """Version Phoenix (comparaison uniquement)."""
    t_eval = np.linspace(0, T_END, n_time)
    T_int  = np.array([T_interior_phoenix(t, d, q_peak, mat) for t in t_eval])
    k_t    = A_PYRO * np.exp(-EA_PYRO / (R_GAS * T_int))
    integral = np.trapezoid(k_t, t_eval)
    return max(0.0, min(1.0, np.exp(-integral)))

# ----------------------------------------------------------------------------
# 9. BALAYAGE PARAMÉTRIQUE
# ----------------------------------------------------------------------------
def compute_heatmap(mat='SS', n_q=30, n_d=30, n_time=150, spore_mode='wet'):
    """Calcule la heatmap S(q_peak, d) pour un matériau donné."""
    q_grid = np.linspace(1e5, 5e5, n_q)      # 100–500 kW/m²
    d_grid = np.linspace(0, 0.02, n_d)       # 0–20 mm

    S_org     = np.zeros((n_d, n_q))
    S_spore   = np.zeros((n_d, n_q))
    S_phoenix = np.zeros((n_d, n_q))

    for i, d in enumerate(d_grid):
        for j, q in enumerate(q_grid):
            S_org[i, j]     = survival_organic(q, d, mat, n_time)
            S_spore[i, j]   = survival_spores(q, d, mat, n_time, mode=spore_mode)
            S_phoenix[i, j] = survival_organic_phoenix(q, d, mat, n_time)

    return q_grid, d_grid, S_org, S_spore, S_phoenix

# ----------------------------------------------------------------------------
# 10. FIGURE 2
# ----------------------------------------------------------------------------
def plot_figure2(q_grid, d_grid, S_org, S_spore, S_phoenix, mat='SS', spore_mode='wet'):
    """Produit la Figure 2 en 2 panneaux : (a) organique, (b) spores.
    Le panneau (c) ratio Phoenix/exact est un artefact de développement — retiré.
    """
    FLOOR = 1e-10
    S_org_plot    = np.maximum(S_org, FLOOR)
    S_spore_plot  = np.maximum(S_spore, FLOOR)

    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.2), sharey=True)

    # --- (a) Survie matière organique ---
    ax = axes[0]
    im = ax.pcolormesh(q_grid/1e3, d_grid*1e3, S_org_plot,
                       shading='nearest', cmap='viridis', vmin=0, vmax=1)
    ax.contour(q_grid/1e3, d_grid*1e3, S_org_plot,
               levels=[0.01, 0.5, 0.99], colors='k', linewidths=0.6)
    ax.set_xlabel('Peak heat flux $q_{peak}$ (kW/m²)')
    ax.set_ylabel('Shielding thickness $d$ (mm)')
    ax.set_title(f'(a) Organic survival $S$ ({mat})')
    fig.colorbar(im, ax=ax, label='$S$')

    # --- (b) Viabilité spores ---
    ax = axes[1]
    im = ax.pcolormesh(q_grid/1e3, d_grid*1e3, S_spore_plot,
                       shading='nearest', cmap='viridis', vmin=0, vmax=1)
    ax.contour(q_grid/1e3, d_grid*1e3, S_spore_plot,
               levels=[0.01, 0.5, 0.99], colors='k', linewidths=0.6)
    # Contour de viabilité 100 °C
    T_LIM = 373.15
    d_lim = np.zeros_like(q_grid)
    for j, q in enumerate(q_grid):
        d_test = np.linspace(0, 0.02, 200)
        T_max  = np.array([np.max([T_interior(t, d, q, mat)
                                   for t in np.linspace(0, T_END, 100)])
                           for d in d_test])
        idx = np.argmin(np.abs(T_max - T_LIM))
        d_lim[j] = d_test[idx]
    ax.plot(q_grid/1e3, d_lim*1e3, 'w--', lw=1.3,
            label='100 °C viability limit [9]')
    ax.set_xlabel('Peak heat flux $q_{peak}$ (kW/m²)')
    ax.set_title(f'(b) Spore viability $S$ ({mat}, {spore_mode} heat)')
    fig.colorbar(im, ax=ax, label='$S$')
    ax.legend(loc='lower right', fontsize=7)

    plt.tight_layout()
    return fig

# ----------------------------------------------------------------------------
# 11. EXÉCUTION PRINCIPALE
# ----------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description='REENTRY-BIO — Modèle Niveau 1')
    parser.add_argument('--mat', default='SS', choices=['SS', 'Al', 'Ti'],
                        help='Matériau de blindage')
    parser.add_argument('--spore', default='wet', choices=['wet', 'dry'],
                        help='Cinétique spores : wet (D121/z=10) ou dry (D160/z=20)')
    parser.add_argument('--n', type=int, default=30,
                        help='Résolution de la grille (n×n)')
    parser.add_argument('--out', default='fig2',
                        help='Préfixe des fichiers de sortie')
    args = parser.parse_args()

    print("=" * 70)
    print("REENTRY-BIO — Modèle Niveau 1 (0-D, Arrhenius)")
    print(f"Matériau : {MATERIALS[args.mat]['name']} ({args.mat})")
    print(f"Spores : {args.spore} heat")
    print(f"Grille : {args.n}×{args.n}")
    print("=" * 70)

    # --- Test unitaire ---
    print("\n[1] Test de cohérence numérique")
    q_test, d_test = 3e5, 0.01
    S_org = survival_organic(q_test, d_test, args.mat)
    S_spo = survival_spores(q_test, d_test, args.mat, mode=args.spore)
    S_pho = survival_organic_phoenix(q_test, d_test, args.mat)
    t_eval = np.linspace(0, T_END, 200)
    T_int = np.array([T_interior(t, d_test, q_test, args.mat) for t in t_eval])
    T_max_exact = np.max(T_int)
    print(f"  q={q_test/1e3:.0f} kW/m², d={d_test*1e3:.0f} mm")
    print(f"  S_organic (exact)  = {S_org:.4e}")
    print(f"  S_spore   (exact)  = {S_spo:.4e}")
    print(f"  S_organic (Phoenix)= {S_pho:.4e}  (ratio {S_pho/max(S_org,1e-30):.2f}×)")
    print(f"  T_int,max (exact)  = {T_max_exact:.1f} K  ({T_max_exact-273.15:.1f} °C)")

    # --- Calcul de la heatmap ---
    print(f"\n[2] Calcul de la heatmap ({args.n}×{args.n})")
    t0 = time.time()
    q_grid, d_grid, S_org, S_spore, S_phoenix = compute_heatmap(
        mat=args.mat, n_q=args.n, n_d=args.n, n_time=100, spore_mode=args.spore)
    print(f"  Temps de calcul : {time.time()-t0:.1f} s")

    # --- Statistiques ---
    print(f"\n[3] Statistiques de survie")
    print(f"  S_organic : min={S_org.min():.2e}, max={S_org.max():.2e}, "
          f"médiane={np.median(S_org):.2e}")
    print(f"  S_spore   : min={S_spore.min():.2e}, max={S_spore.max():.2e}, "
          f"médiane={np.median(S_spore):.2e}")
    ratio = S_phoenix / (S_org + 1e-30)
    print(f"  Ratio Phoenix/exact : min={np.nanmin(ratio):.2f}, "
          f"max={np.nanmax(ratio):.2f}, médiane={np.nanmedian(ratio):.2f}")

    # --- Figure 2 ---
    print(f"\n[4] Production de la Figure 2")
    fig = plot_figure2(q_grid, d_grid, S_org, S_spore, S_phoenix,
                       mat=args.mat, spore_mode=args.spore)
    out_png = Path(f'{args.out}_{args.mat}_{args.spore}.png')
    fig.savefig(out_png, dpi=300, bbox_inches='tight')
    print(f"  Sauvegardée : {out_png}")

    # --- Sauvegarde des données ---
    np.savez(f'{args.out}_{args.mat}_{args.spore}.npz',
             q_grid=q_grid, d_grid=d_grid,
             S_org=S_org, S_spore=S_spore, S_phoenix=S_phoenix)
    print(f"  Données : {args.out}_{args.mat}_{args.spore}.npz")

    # --- Métadonnées JSON ---
    meta = {
        'model': 'REENTRY-BIO Level 1 (0-D, Arrhenius)',
        'version': '1.1 (corrections Phoenix)',
        'date': time.strftime('%Y-%m-%d %H:%M:%S'),
        'material': args.mat,
        'spore_mode': args.spore,
        'grid': f'{args.n}x{args.n}',
        'q_range_kWm2': [100, 500],
        'd_range_mm': [0, 20],
        'tau_s': TAU,
        'Ea_pyro_Jmol': EA_PYRO,
        'A_pyro_s': A_PYRO,
        'spore_kinetics': {
            'wet': {'D121_s': D121_WET, 'z_C': Z_WET, 'Ea_Jmol': float(EA_VIAB)},
            'dry': {'D160_s': D160_DRY, 'z_C': Z_DRY, 'Ea_Jmol': float(EA_DRY)},
        },
        'references': {
            'pyrolysis': 'Antal & Várhegyi 1998, doi:10.1021/ie970144v',
            'spores': 'Setlow 2006, doi:10.1111/j.1365-2672.2005.02736.x',
            'reentry': '[1] Murphy 2023, [2] Barker 2026, [16] Horneck 2010',
            'viability': '[9] Mileikowsky 2000, [10] Nicholson 2000',
        }
    }
    with open(f'{args.out}_{args.mat}_{args.spore}_meta.json', 'w') as f:
        json.dump(meta, f, indent=2)
    print(f"  Métadonnées : {args.out}_{args.mat}_{args.spore}_meta.json")

    print("\n" + "=" * 70)
    print("FIN — Vérifier la figure et les ordres de grandeur avant soumission.")
    print("=" * 70)

if __name__ == '__main__':
    main()
