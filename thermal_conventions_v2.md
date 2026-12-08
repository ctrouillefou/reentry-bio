# REENTRY-BIO — Conventions thermiques verrouillées (Phase 2A) — v2.1
# Validées le 2026-12-08 par DS2001 et GPT2001 ; précisions GPT2001 intégrées (§2.3, §4.2).
# v2.1 (2026-12-08) : corrections bibliographiques des cinétiques (§6, §10).

## 1. Scénario thermique
- q_inc(t) = q_peak·exp(−((t−t_peak)/σ_t)²), t_peak = 45 s, σ_t = 15 s, t ∈ [0, 90 s]
- q_peak ∈ [100, 500] kW/m² — balayage exploratoire (hypothèse de scénario,
  PAS une reconstruction de trajectoire de rentrée)
- q_inc est un FLUX INCIDENT (convectif + radiatif), absorbé par une surface
  grise d'absorptivité α_s = ε (loi de Kirchhoff)

## 2. Condition de surface (Robin, formulation 1 retenue)
  −k ∂T/∂x|₀ = ε·q_inc(t) − εσ(T_s⁴ − T_amb⁴)
- ε = 0,8 (défaut, inox oxydé)
- T_amb = 293,15 K : perte radiative maximale (pas de contre-rayonnement de la
  couche de choc) → choix conservateur sur la température
- L'ablation n'est PAS modélisée : limite explicite du modèle. Son omission
  surestime T intérieure → survie sous-estimée → direction conservative.
  (Elle ne doit pas être présentée comme « déjà intégrée » au flux.)
- Propriétés thermophysiques constantes dans chaque simulation.

### 2.3 ε = incertitude physique (précision GPT2001, intégrée)
- ε = 0,8 est le scénario de référence, PAS une constante universelle :
  ε dépend de l'état de surface, de l'oxydation, de la température et du
  matériau (Al / Ti / inox différents).
- Sensibilité calculée sur ε ∈ {0,3 ; 0,5 ; 0,6 ; 0,8 ; 0,9} (voir résultats 2B).
- Phase 3 (Monte-Carlo) : distribution probabiliste justifiée pour ε.

## 3. Condition arrière et domaine
- Arrière : adiabatique (∂T/∂x = 0)
- Domaine : L ≥ 60 mm (SS et Ti) ; Ti wet à 500 kW/m² atteint ~21 mm →
  L ≥ 3× d50 max requis (étude de sensibilité de domaine en Phase 2B)

## 4. Level 1 — référence analytique (borne sup de T)
- Conduction semi-infinie pilotée par le flux absorbé, sans pertes :
  T(x,t) = T0 + ∫₀ᵗ ε·q_inc(t')/(ρcₚ)·(1/√(πα(t−t')))·exp(−x²/(4α(t−t'))) dt'
- Pas de refroidissement exponentiel ajouté, pas de cap empirique

### 4.2 Hiérarchie des températures — formulation SOUS CONDITIONS (précision GPT2001)
- À flux absorbé, propriétés, géométrie et conditions initiales identiques,
  le modèle sans pertes radiatives donne : T_L1(x,t) ≥ T_L2(x,t).
- Les cinétiques (Arrhenius et D/z) étant monotones croissantes en T :
  S_L1(x) ≤ S_L2(x). Le Level 1 est donc une référence conservative DÉMONTRÉE
  vis-à-vis du Level 2.
- T_L2 ≥ T_réelle : hypothèse physique plausible (l'ablation retire de
  l'énergie), mais PAS une borne mathématique démontrée — l'ablation modifie
  aussi la géométrie, l'épaisseur et les propriétés. À présenter comme
  hypothèse, non comme théorème.

## 5. Level 2 — référence numérique
- Conduction 1-D transitoire implicite, BC Robin (§2), arrière adiabatique (§3)
- Deux implémentations croisées : solveur tridiagonal indépendant (NumPy) et
  FiPy (BC Robin par terme source implicite + Picard)
- Bilan d'énergie vérifié à chaque scénario : E_abs = E_cond + E_rad
  (E_stockée = E_cond en arrière adiabatique, à la clôture numérique près)
- Convergence : maillage 100/200/400/800, dt 0,4→0,05 s, domaine 30–80 mm

## 6. Cinétiques (corrections bibliographiques v2.1)
- Pyrolyse (proxy cellulose) : Ea = 236 kJ/mol, A = 10^17,9 s⁻¹
  (Antal & Várhegyi 1998, Ind. Eng. Chem. Res. 37:1267–1275, Table 1 p. 1270,
  Avicel PH-105, évaluation simultanée : E = 236 kJ/mol, log A = 17,7–18,2)
  - Ea = 238 kJ/mol provient de l'abstract d'Antal & Várhegyi 1995
    (IECR 34:703–717, doi:10.1021/ie00042a001), SANS facteur A associé.
  - L'ancien couple (238 kJ/mol ; 10¹³ s⁻¹) est RETIRÉ : A = 10¹³ s⁻¹ est
    introuvable dans 1995/1998, et le couple est incohérent physiquement
    (k(350 °C) ≈ 10⁻⁷ s⁻¹, ~5 ordres de grandeur trop lent).
- Spores, chaleur humide : D₁₂₁ = 18 s, z = 10 °C
  - Source corrigée : Nicholson et al. 2000 (MMBR 64:548–572), Fig. 1 p. 552
    (données Fox & Eder 1969, J. Food Sci. 34:518–521 ; lecture de graphe :
    D₁₂₁ ≈ 13–19 s pour B. subtilis 5230). Setlow 2006 ne contient PAS ces
    valeurs (son Table 2 p. 519 donne 18 min à 90 °C humide, 18 min à 120 °C
    sec) ; Setlow reste citable pour les mécanismes d'inactivation.
- Spores, chaleur sèche : DEUX options (décision Christophe requise) :
  (a) D₁₆₀ = 90 s, z = 20 °C — provenance probable : standards de
      stérilisation ISO 11138-4 (B. atrophaeus, D₁₆₀ ≈ 1–3 min, z ≥ 20 °C).
      À CONFIRMER. (valeur historique du modèle, à re-sourcer)
  (b) D₁₆₀ ≈ 300 s, z ≈ 18 °C — lecture Nicholson 2000 Fig. 1 (point
      155 °C ≈ 10 min) — cohérente avec la source citée.
- Forme D/z DIRECTE partout : D(T) = D_ref·10^((T_ref−T)/z) ;
  S = 10^(−∫dt/D(T(t))). Pas de conversion Arrhenius (A ≈ 10³⁸ s⁻¹
  non interprétable, divergence croissante au-delà de ~430 K).
- Plage de validité D/z déclarée : extrapolation > 150 °C = hypothèse.

## 7. Terminologie
- L1 vs L2 = « cross-verification » (cohérence mutuelle), pas « validation »
- « Survie organique ≈ 1 partout » = la dégradation thermique du proxy
  cellulose n'est pas le mécanisme limitant dans le domaine exploré ;
  ablation/oxydation/fragmentation peuvent changer la conclusion
- « Conservateur » toujours défini par rapport à une grandeur précise (T_max,
  S, d50)

## 8. Sorties et reproductibilité
- d50 (interpolation linéaire entre cellules), T_max(d), dose thermique
  ∫dt/D(T(t)), profils T(x,t) et χ(x,t)
- Figures générées par les scripts, sans données codées en dur
- Résultats CSV/JSON avec paramètres de simulation, version du code et date

## 9. Valeurs candidates (convention grise ε = 0,8 — à confirmer en Phase 2B)
| d50 (mm) à q=100/300/500 kW/m² | SS | Ti | Al |
|---|---|---|---|
| pyrolyse | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| spores humides | 0 / 4,6 / 12,4 | 0 / 9,1 / 21,2 | 0 / 0 / 0 |
| spores sèches (a) | 0 / 0 / 6,1 | 0 / 0,8 / 11,5 | 0 / 0 / 0 |
- Sensibilité à la convention : spores humides SS q=300 → 4,6 mm (gris ε=0,8)
  à 7,9 mm (Neumann/ε=1) ; ε=0,5 → 0 mm ⇒ ε = paramètre d'incertitude majeur
- Cross-verification L1/L2 (q=300) : SS wet 4,72 vs 4,59 mm ; Ti wet 9,35 vs
  9,11 mm — accord ≤ 3 %

## 10. Vérifications bibliographiques restantes
- Confirmer l'option sèche (a) ISO 11138-4 ou adopter (b) Nicholson Fig. 1.
- Vérifier la lecture de graphe (Fox & Eder 1969, via Nicholson Fig. 1)
  sur le PDF original si la précision le justifie.
- Antal & Várhegyi 1998 : confirmer le choix (E = 236 kJ/mol, log A = 17,7–18,2,
  Table 1 Avicel) comme défaut du modèle ; le cas échéant citer aussi l'abstract
  1995 pour Ea = 238 kJ/mol (sans A).
- Fig. 6 (sensibilité cinétique) : la plage A ∈ [10¹², 10¹⁴] devient obsolète ;
  nouvelle plage A ∈ [10¹⁶, 10¹⁹] s⁻¹, Ea ∈ [190, 250] kJ/mol.
