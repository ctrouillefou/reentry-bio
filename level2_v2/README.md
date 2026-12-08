# level2_v2 — Level 2 corrigé (conventions thermal_conventions_v2.md v2.2)

- `thermal_1d_np.py` : solveur tridiagonal de référence (NumPy + scipy solve_banded),
  BC Robin grise, cinétiques D/z directes, bilans d'énergie (clôture relative +
  résidu absolu J/m²), sorties d50/Tmax/dose/survie. ~0,2 s/scénario.
- `thermal_1d_fipy.py` : même physique en FiPy (terme source implicite + Picard),
  exécuté localement et sur la VM Google Cloud. Cross-check : accord ≤ 0,1 %
  sur d50 (4,591–4,599 mm pour SS humide q=300 ; 12,355 vs 12,36 ; 9,11 vs 9,12).
- `phase3AB_checks.py` : contrôles permanents — 3A cohérence de la dose
  (|S − e^(−F)| < 10⁻¹³) et 3B test champ par champ ΔT = T_L1 − T_L2
  (borne L1 vérifiée sur x ≤ 25 mm ; échec ponctuel près du fond adiabatique
  pour Ti à temps tardifs, sans effet sur les fronts).
- `level1_convolution.py` : Level 1 de référence — conduction semi-infinie
  pilotée par le flux absorbé, sans pertes → borne sup de T(x,t) sur le
  domaine de comparaison vérifié (correction analytique du dernier
  sous-intervalle d'intégration incluse).
- `phase2b_campaign.py` : convergence spatiale (100/200/400/800), temporelle
  (dt 0,4→0,05 s), domaine (30–80 mm), bilans d'énergie, grille de référence,
  sensibilité ε. Sorties dans `results/`.
- `figures/` : scripts Phase 2C — toutes les figures sont générées depuis les
  sorties réelles (aucune donnée codée en dur). Voir `figures/README.md`.

Cinétiques (sources vérifiées, v2.2) :
- pyrolyse : Ea = 236 kJ/mol, A = 10^17,9 s⁻¹ (Antal & Várhegyi 1998, Table 1
  p. 1270, Avicel PH-105, évaluation simultanée 10 °C/min)
- spores humides : D₁₂₁ = 18 s, z = 10 °C (Nicholson et al. 2000, Fig. 1 p. 552,
  données Fox & Eder 1969, B. subtilis 5230)
- spores sèches (nominal) : D₁₆₀ = 300 s, z = 18 °C (même figure ; fit central
  354 s / 18,1 °C) ; `dry_a` (90 s, 20 °C) = sensibilité secondaire

Corrections vs ancien Level 2 (`level2_fipy/reactive_transport_1d.py`) :
1. BC surface : Robin grise (flux incident absorbé + rayonnement explicite)
   au lieu du Dirichlet T_s = équilibre radiatif (double comptage : l'ancien
   code injectait 6,3× la fluence incidente).
2. BC arrière : adiabatique au lieu de Dirichlet T0 (réservoir froid).
3. Domaine : L ≥ 60 mm (Ti à 500 kW/m² atteint d50 ≈ 21 mm).
4. t_end = 90 s partout ; cinétiques D/z directes ; d50 interpolé.
5. Bilan d'énergie systématique (relatif + résidu absolu).
