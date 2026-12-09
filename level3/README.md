# level3 — Phase 3 : matériaux polymères, Monte-Carlo, budgets (conventions v2.3)

- `phase3C_materials.py` : Kapton / époxy — (a) blindages polymères (propriétés
  constantes fabricant), (b) cinétiques de pyrolyse exploratoires (Kapton :
  Lua & Su 2006, PDS 91:144–153 ; valeurs nominales à confirmer sur le PDF).
- `phase3D_montecarlo.py` : surface de réponse d50(ε, q) Level 2 puis
  Monte-Carlo N=20000 — ε triangulaire(0,5;0,8;0,95), q log-uniforme
  [100,500] kW/m², D/z par SCÉNARIOS corrélés (pas de tirage indépendant).
  Sorties : P(d50=0), quantiles, part en zone d'extrapolation D/z (front
  > 433 K), sensibilité, histogrammes (fig8).
- `phase3EF_budget.py` : distribution de tailles NASA SBM
  (N(>Lc) = 6·c·Lc^(−1,6)) + DEUX budgets séparés : CFU (bioburden [4] ×
  surface exposée × survie spores) et masse organique (f_org × <S_org> avec
  ablation de surface 1 mm). AUCUNE conversion CFU ↔ masse. Fig. 5 régénérée.
- `outputs/` : CSV/JSON/PNG datés, avec hypothèses explicitement listées.

Statut : scénarios EXPLORATOIRES — pas de prédictions quantitatives validées
(garde-fou GPT2001). Sources et incertitudes : voir REPORT.md.
