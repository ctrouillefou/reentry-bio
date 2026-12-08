#!/usr/bin/env python3
# ============================================================================
# fig5_budget.py — Figure 5 : budget M_bio par catégorie d'objet (Eq. 1)
# M_bio(Δt) = Σ m_i · f_i · S_i
# Scénario 2029 : masse de rentrée > 11 Gg/an [2]
# ============================================================================

import numpy as np
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------------
# Données (sources : [1], [2], [4], [5], [3])
# ----------------------------------------------------------------------------
# Catégories d'objets et masses annuelles de rentrée (ordres de grandeur 2029)
# [2] Barker : re-entry mass > 11 Gg/an ; payloads ~ SMC dominant
CATEGORIES = {
    'Payloads\n(megaconstellation)': {'mass_Gg': 6.0, 'f_bio': 1e-6, 'S': 0.01},
    'Upper stages':                  {'mass_Gg': 3.0, 'f_bio': 1e-7, 'S': 0.005},
    'Debris\n(fragments)':           {'mass_Gg': 2.0, 'f_bio': 1e-6, 'S': 0.02},
}
# f_bio : fraction organique/biologique
#   - surfaces : biofilms 10^4-10^9 CFU/m² [4] → ~1 mg/m² → ~1e-6 en masse (ordre de grandeur)
#   - payloads biologiques [3] : 1.2 kg total, fraction organique ~1 %, mais MASSE TOTALE FAIBLE
# S : survivabilité (issue de Level 1/2, ordre de grandeur conservateur)
# ⚠️ Toutes ces valeurs sont des ORDRES DE GRANDEUR à documenter comme tels
#
# NOTE : les payloads biologiques sont rares (quelques unités/an, pas des tonnes).
# Leur contribution en masse est négligeable, mais leur viabilité S est élevée.
# On les exclut du budget de masse (trop incertain) et on les traite séparément.

def main():
    names = list(CATEGORIES.keys())
    masses = np.array([CATEGORIES[n]['mass_Gg'] for n in names])      # Gg
    f_bio  = np.array([CATEGORIES[n]['f_bio'] for n in names])
    S      = np.array([CATEGORIES[n]['S'] for n in names])

    # M_bio = m_i · f_i · S_i (Gg → kg)
    M_bio = masses * 1e6 * f_bio * S                                  # kg/an

    fig, ax = plt.subplots(figsize=(5.5, 3.2))
    colors = ['#0072B2', '#009E73', '#E69F00', '#D55E00']  # Okabe-Ito
    bars = ax.bar(range(len(names)), M_bio, color=colors, alpha=0.85)
    ax.set_yscale('log')
    ax.set_ylim(1e-3, 1)  # échelle log jusqu'à 1e-3 pour éviter le chevauchement
    ax.set_ylabel('$M_{bio}$ (kg yr$^{-1}$)')
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels(names, fontsize=7)
    ax.set_title('Returned biological mass budget $M_{bio}$ (2029 projection)')
    ax.grid(axis='y', alpha=0.3, which='both')

    # Annotations (sous les barres pour éviter le chevauchement avec le titre)
    for b, v in zip(bars, M_bio):
        ax.text(b.get_x() + b.get_width()/2, v*0.5, f'{v:.2f}',
                ha='center', va='top', fontsize=7, color='white')

    plt.tight_layout()
    plt.savefig('fig5_Mbio_budget.png', dpi=300, bbox_inches='tight')
    print("Figure : fig5_Mbio_budget.png")
    print(f"\nM_bio total : {M_bio.sum():.1f} kg/an")
    for n, v in zip(names, M_bio):
        print(f"  {n.replace(chr(10),' '):35s} {v:8.2f} kg/an")

if __name__ == '__main__':
    main()
