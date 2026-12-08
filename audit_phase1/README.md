# audit_phase1 — Diagnostics de la Phase 1 (audit scientifique, 2026-12-08)

Scripts de vérification des modèles Level 1/Level 2 tels que codés fin 2026,
produits pendant l'audit (revue « Major Revision », 13 points). Ils ne font
PAS partie du modèle final (voir `thermal_conventions_v2.md` et `level2_v2/`).

- `audit_l1.py` : seuils d50 du Level 1 original (cap thermique), variantes
  diagnostiques (refroidissement post-pic, cap, T0⁴), D/z vs Arrhenius.
- `audit_l1b.py` : référence analytique — conduction semi-infinie pilotée par
  le flux (borne sup de T), comparaison au cap.
- `audit_l2_np.py` : solveur tridiagonal indépendant ; reproduction de
  l'ancien Level 2 (Dirichlet T_eq, fond froid) ; BC Robin corrigée ;
  bilans d'énergie (double comptage = 6,3× mesuré) ; convergence.
- `phase2a_fluxcheck.py` : quantification des conventions de flux
  (Robin grise / audit / Neumann) et de la sensibilité à ε.

Principaux constats (détails dans le rapport de session du 2026-12-08) :
- L'ancien Level 2 injectait 6,3× la fluence incidente (Dirichlet T_s = Teq)
  → les fronts 9,9–18,5 mm étaient des artefacts de condition aux limites.
- Le « 2–4 mm organique » du Level 1 était un artefact du cap de capacité
  (T surestimée de ~2× à 2 mm) ; en physique corrigée, la pyrolyse n'est pas
  le mécanisme limitant dans le domaine thermique exploré.
- Le « facteur 3–5 » L1/L2 et la hiérarchie numérique correspondante ne sont
  pas reproductibles après correction (L1/L2 corrigés concordent à ≤ 3 %).
