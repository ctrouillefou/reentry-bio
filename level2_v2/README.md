# level2_v2 — Level 2 corrigé (conventions thermal_conventions_v2.md v2.1)

- `thermal_1d_np.py` : solveur tridiagonal de référence (NumPy), BC Robin grise,
  cinétiques D/z directes. Rapide, autonome → campagnes de convergence et
  Monte-Carlo.
- `thermal_1d_fipy.py` : même physique en FiPy (terme source implicite + Picard),
  pour la reproductibilité sur l'implémentation d'origine (exécuté sur la VM
  Google Cloud). Cross-check : accord attendu ≤ ~0,2 mm sur d50.
- `phase2b_campaign.py` : campagne Phase 2B (convergence spatiale/temporelle/
  domaine, bilans d'énergie, grille de référence, sensibilité ε).
- `results/phase2b_*.csv/json` : sorties de campagne, avec version du code et date.

Rappel des corrections vs ancien Level 2 (level2_fipy/reactive_transport_1d.py) :
1. BC surface : Robin grise (flux incident absorbé + rayonnement explicite)
   au lieu du Dirichlet T_s = équilibre radiatif (double comptage du flux,
   énergie injectée = 6,3× la fluence incidente dans l'ancien code).
2. BC arrière : adiabatique au lieu de Dirichlet T0 (réservoir froid).
3. Domaine : L ≥ 60 mm (Ti à 500 kW/m² atteint ~21 mm ; L=20 mm biaisait
   les fronts vers la frontière).
4. t_end = 90 s partout ; cinétiques D/z directes ; d50 interpolé.
