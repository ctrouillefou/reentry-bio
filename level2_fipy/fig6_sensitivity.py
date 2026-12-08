#!/usr/bin/env python3
# ============================================================================
# fig6_sensitivity.py — Figure 6 : sensibilité du seuil d50 aux paramètres
# cinétiques A et Ea (pyrolyse, Level 1) — heatmap log(A) × Ea
# Objectif : montrer que la hiérarchie des seuils est robuste
# ============================================================================

import numpy as np
import matplotlib.pyplot as plt
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from heatmap_level2 import survival_0d

def d50_for_kinetics(q_peak, mat, A, Ea):
    """Seuil d50 (mm) pour une cinétique (A, Ea) donnée, par recherche binaire."""
    d_lo, d_hi = 0.0, 0.025
    n_time = 150
    t_eval = np.linspace(0, 90, n_time)

    from heatmap_level2 import T_interior_0d, R_GAS
    for _ in range(30):
        d_mid = 0.5 * (d_lo + d_hi)
        T_int = np.array([T_interior_0d(t, d_mid, q_peak, mat) for t in t_eval])
        k_t = A * np.exp(-Ea / (R_GAS * T_int))
        S = np.exp(-np.trapezoid(k_t, t_eval))
        if S > 0.5:
            d_hi = d_mid
        else:
            d_lo = d_mid
    return 0.5 * (d_lo + d_hi) * 1e3  # mm

def main():
    q_peak, mat = 3e5, 'SS'

    # Balayage log(A) × Ea
    logA_grid = np.linspace(12, 14, 13)          # A : 1e12 → 1e14
    Ea_grid   = np.linspace(150e3, 250e3, 11)    # Ea : 150 → 250 kJ/mol

    D50 = np.zeros((len(Ea_grid), len(logA_grid)))
    for i, Ea in enumerate(Ea_grid):
        for j, logA in enumerate(logA_grid):
            D50[i, j] = d50_for_kinetics(q_peak, mat, 10**logA, Ea)
        print(f"Ea = {Ea/1e3:.0f} kJ/mol : d50 = {D50[i].min():.1f}–{D50[i].max():.1f} mm")

    # Figure
    fig, ax = plt.subplots(figsize=(5.5, 4.0))
    im = ax.pcolormesh(logA_grid, Ea_grid/1e3, D50, cmap='viridis', shading='nearest')
    cs = ax.contour(logA_grid, Ea_grid/1e3, D50, levels=[2, 4, 6, 10, 15],
                    colors='w', linewidths=0.8)
    ax.clabel(cs, fmt='%d mm', fontsize=7)
    # Point nominal [18]
    ax.plot(13.0, 238, 'r*', ms=12, label='Nominal [18]')
    ax.set_xlabel('log$_{10}$($A$)  ($A$ in s$^{-1}$)')
    ax.set_ylabel('$E_a$ (kJ/mol)')
    ax.set_title(f'Survival front $d_{{50}}$ sensitivity ({mat}, $q_{{peak}}$ = 300 kW/m²)')
    fig.colorbar(im, label='$d_{50}$ (mm)')
    ax.legend(loc='lower right', fontsize=8)
    plt.tight_layout()
    plt.savefig('fig6_sensitivity.png', dpi=300, bbox_inches='tight')
    print("\nFigure : fig6_sensitivity.png")
    print(f"Plage d50 sur toute la grille : {D50.min():.1f}–{D50.max():.1f} mm")
    print(f"Variation relative : {(D50.max()-D50.min())/D50.mean()*100:.0f} % autour de la moyenne {D50.mean():.1f} mm")

if __name__ == '__main__':
    main()
