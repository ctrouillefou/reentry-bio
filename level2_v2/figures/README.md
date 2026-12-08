# level2_v2/figures — Figures Phase 2C (générées depuis les sorties réelles)

Toutes les figures sont produites en exécutant les scripts ci-dessous :
aucune donnée n'est codée en dur. Sorties dans `outputs/` (PNG + CSV/NPZ).

| Script | Figure manuscrit | Contenu |
|---|---|---|
| `fig2_heatmaps.py` | Fig. 2 | Heatmaps $S(q_{inc}, d)$ du Level 2 corrigé (SS/Ti × humide/sec) + front d50. La cellulose ($S \approx 1$ partout) est signalée en légende. |
| `fig3_profiles.py` | Fig. 3 | Profils $T(x,t)$ à t=30/45/90 s et profil $\chi(x)$ final (SS humide, q=300 kW/m²). |
| `fig4_comparison.py` | Fig. 4 | Comparaison L1 (convolution) vs L2 (Robin 1-D) : fronts $d_{50}(q_{inc})$ ; sensibilité sèche Ti (dry vs dry_a → plage 0–0,75 mm). Remplace `level2_fipy/fig4_comparison.py` (FiPy codé en dur). |
| `fig6_kinetic_sensitivity.py` | Fig. 6 (remplacée) | Sensibilité cinétique des SPORES : $d_{50}$ sur la grille ($D_{ref}$, $z$). L'ancienne sensibilité pyrolyse $A/E_a$ n'a plus de contenu (pyrolyse non limitante dans le modèle corrigé). Basée sur L1 (accord L1/L2 ≤ 3 %, validé). |
| `fig7_damage.py` | Fig. 7 (nouvelle) | Distribution des dommages thermiques : (a) $T_{max}(d)$, (b) dose $F = \ln(10)\int dt/D(T)$ (S = 0,5 ⇔ F = ln 2), (c) survie $S(d)$, (d) front $d_{50}(q_{inc})$. Quatre grandeurs distinctes, panneaux séparés. |

La Fig. 5 (budget + incertitudes) reste pour la Phase 3 (Monte-Carlo).
La Fig. 1 (framework) est inchangée.
