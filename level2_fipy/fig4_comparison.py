#!/usr/bin/env python3
# ============================================================================
# fig4_comparison.py — Figure 4 : comparaison Level 1 vs Level 2
# Fronts d50(q_peak) : 0-D (lignes) vs FiPy (points) — 2 panneaux
# ============================================================================

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).parent))
from heatmap_level2 import survival_0d, MATERIALS
from reactive_transport_1d import EA_PYRO, A_PYRO, EA_VIAB, A_VIAB

# Données FiPy hires (extraites du log VM, nx=200, t_end=90)
Q_KW = np.array([100, 157, 214, 271, 329, 386, 443, 500])
FIPY = {
    ('SS', 'pyrolysis'): np.array([6.4, 8.1, 9.1, 9.9, 10.5, 11.0, 11.3, 11.4]),
    ('SS', 'spores'):    np.array([17.8, 18.1, 18.3, 18.4, 18.5, 18.5, 18.5, 18.5]),
    ('Ti', 'pyrolysis'): np.array([7.1, 8.8, 9.8, 10.6, 11.1, 11.5, 11.9, 12.2]),
    ('Ti', 'spores'):    np.array([17.8, 18.1, 18.3, 18.4, 18.5, 18.6, 18.6, 18.7]),
}

# Okabe-Ito palette (style TECP)
C = {'0d': '#0072B2', 'fipy': '#D55E00'}

def d50_0d(q_peak, mat, kinetics):
    """Seuil d50 Level 1 par recherche binaire sur la profondeur."""
    kin = 'pyrolysis' if kinetics == 'pyrolysis' else 'spores'
    d_lo, d_hi = 0.0, 0.025
    for _ in range(40):
        d_mid = 0.5 * (d_lo + d_hi)
        if survival_0d(q_peak, d_mid, mat, kin) > 0.5:
            d_hi = d_mid
        else:
            d_lo = d_mid
    return 0.5 * (d_lo + d_hi) * 1e3  # mm

def main():
    q_dense = np.linspace(1e5, 5e5, 25)
    mats = ['SS', 'Ti']

    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.2), sharey=True)

    for col, kin in enumerate(['pyrolysis', 'spores']):
        ax = axes[col]
        for mat, ls, mk in [('SS', '-', 'o'), ('Ti', '--', 's')]:
            # 0-D (lignes)
            d_0d = np.array([d50_0d(q, mat, kin) for q in q_dense])
            ax.plot(q_dense/1e3, d_0d, ls, color=C['0d'], lw=1.4,
                    label=f'0-D {mat}' if col == 0 else None)
            # FiPy (points hires)
            ax.plot(Q_KW, FIPY[(mat, kin)], mk, color=C['fipy'], ms=4,
                    ls=':' if mat == 'Ti' else '-', lw=1.0,
                    label=f'FiPy {mat}' if col == 0 else None)
        ax.set_xlabel('Peak heat flux $q_{peak}$ (kW/m²)')
        ax.set_title(f"({'ab'[col]}) {'Organic matter' if kin=='pyrolysis' else 'Viable spores'}")
        ax.grid(alpha=0.3)
        ax.set_ylim(0, 22)
    axes[0].set_ylabel('Survival front $d_{50}$ (mm)')
    axes[0].legend(fontsize=7, loc='lower right')

    plt.tight_layout()
    plt.savefig('fig4_L1_vs_L2.png', dpi=300, bbox_inches='tight')
    print("Figure : fig4_L1_vs_L2.png")

    # Tableau récapitulatif (Tab. 2 de la publication)
    print("\nTab. 2 — Seuils d50 à 300 kW/m² (mm) :")
    print(f"{'Config':<16}{'Level 1 (0-D)':>14}{'Level 2 (FiPy)':>16}{'Ratio':>8}")
    j300 = np.argmin(np.abs(Q_KW - 300))
    for mat in mats:
        for kin in ['pyrolysis', 'spores']:
            d1 = d50_0d(3e5, mat, kin)
            d2 = FIPY[(mat, kin)][j300]
            print(f"{mat}/{kin:<10}{d1:>13.1f}{d2:>16.1f}{d2/d1:>8.1f}")

if __name__ == '__main__':
    main()
