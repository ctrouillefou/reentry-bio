# REENTRY-BIO — Conventions thermiques verrouillées (Phase 2A) — v2.3
# v2.0 validée par GPT2001 (2026-12-08). v2.1 : corrections bibliographiques.
# v2.2 : décision chaleur sèche (b), précisions GPT2001.
# v2.3 : corrections suite à la revue GPT2001 de la v2.2 :
#   - définition explicite de la dose (F = ln10·∫dt/D) — le code était déjà
#     cohérent, la formulation du document ne l'était pas ;
#   - portée de la borne L1/L2 limitée au domaine vérifié (test 3B) ;
#   - ε = coefficient global effectif d'absorption (Kirchhoff ≠ convection) ;
#   - Fig. 6 : spécifications complètes ; Fox & Eder 1969 cité en source primaire.

## 1. Scénario thermique
- q_inc(t) = q_peak·exp(−((t−t_peak)/σ_t)²), t_peak = 45 s, σ_t = 15 s, t ∈ [0, 90 s]
- q_peak ∈ [100, 500] kW/m² — balayage exploratoire (hypothèse de scénario,
  PAS une reconstruction de trajectoire de rentrée)
- q_inc est un FLUX THERMIQUE INCIDENT EFFECTIF : composantes convective et
  radiative AGRÉGÉES. ε·q_inc est une paramétrisation GLOBALE d'absorption,
  pas une décomposition physique du flux (précision GPT2001 v2.3).

## 2. Condition de surface (Robin, formulation 1 retenue)
  −k ∂T/∂x|₀ = ε·q_inc(t) − εσ(T_s⁴ − T_amb⁴)
- ε = 0,8 (scénario de référence) : coefficient global effectif d'absorption
  ET émissivité (convention de surface grise). La loi de Kirchhoff justifie
  absorptivité = émissivité pour la composante RADIATIVE uniquement ; son
  application à la part convective agrégée est une paramétrisation de scénario.
- T_amb = 293,15 K : perte radiative maximale (pas de contre-rayonnement de la
  couche de choc) → choix conservateur sur la température
- L'ablation n'est PAS modélisée : limite explicite du modèle. Son omission
  surestime T intérieure → survie sous-estimée → direction conservative.
- Propriétés thermophysiques constantes dans chaque simulation.

### 2.3 ε = incertitude physique de PREMIER ORDRE (précision GPT2001)
- ε = 0,8 est le scénario de référence, PAS une constante universelle :
  ε dépend de l'état de surface, de l'oxydation, de la température et du
  matériau (Al / Ti / inox différents).
- Mesuré : d50 (SS humide, q=300) passe de 0 mm (ε=0,3–0,5) à 4,6 mm (ε=0,8)
  et 6,3 mm (ε=0,9) → zone de bascule ε ∈ [0,6 ; 0,9].
- Les valeurs à ε=0,8 ne doivent pas être présentées comme des prédictions
  universelles ; ε est distribué au Monte-Carlo (Phase 3).

## 3. Condition arrière et domaine
- Arrière : adiabatique (∂T/∂x = 0)
- Domaine : L = 60 mm nominal ; Ti à 500 kW/m² atteint d50 ≈ 21 mm →
  L ≥ 3× d50 max requis (Phase 2B : L=80 mm ne change d50 que de 0,05 mm)

## 4. Level 1 — référence analytique
- Conduction semi-infinie pilotée par le flux absorbé, sans pertes :
  T(x,t) = T0 + ∫₀ᵗ ε·q_inc(t')/(ρcₚ)·(1/√(πα(t−t')))·exp(−x²/(4α(t−t'))) dt'
- Intégration avec correction analytique du dernier sous-intervalle
  (singularité intégrable en 1/√τ) — sans elle, T_L1 sous-estimée de ~10 K
  près de la surface (corrigé 2026-12-08).
- Implémentation : level2_v2/level1_convolution.py

### 4.2 Hiérarchie L1/L2 — PORTÉE LIMITÉE AU DOMAINE VÉRIFIÉ (v2.3)
- Deux effets opposés : L2 perd de l'énergie par rayonnement (→ T_L2 < T_L1),
  mais accumule à la face arrière adiabatique (→ T_L2 peut dépasser T_L1 près
  du fond à temps tardifs). L'inégalité n'est PAS garantie a priori partout.
- Test champ par champ (script phase3AB_checks.py, ΔT = T_L1 − T_L2) :
  - domaine de comparaison x ≤ 25 mm (tous les fronts d50 ≤ 21,2 mm) :
    min ΔT = −0,3 à −0,5 K selon le cas ≈ bruit de discrétisation → T_L1 ≥ T_L2
    VÉRIFIÉ sur ce domaine, à la tolérance numérique près ;
  - tout le domaine (jusqu'à 58 mm) : min ΔT = −0,5 K (SS) et −7,2/−11,9 K (Ti,
    q=300/500) à x=58 mm, t=90 s → échec ponctuel près du fond adiabatique,
    comme anticipé. Hors du domaine de survie pertinent, aucune conséquence.
- Langage retenu : « borne supérieure de température VÉRIFIÉE sur le domaine de
  comparaison (x ≤ 25 mm, t ≤ 90 s, L = 60 mm) » ; S_L1 ≤ S_L2 sur ce même
  domaine (cinétiques monotones en T). Ailleurs : cross-verification seulement.
- T_L2 ≥ T_réelle : hypothèse physique plausible, PAS une borne démontrée
  (l'ablation modifie géométrie, épaisseur, propriétés).

## 5. Level 2 — référence numérique
- Conduction 1-D transitoire implicite, BC Robin (§2), arrière adiabatique (§3)
- Deux implémentations croisées : tridiagonale NumPy (thermal_1d_np.py) et
  FiPy (thermal_1d_fipy.py, terme source implicite + Picard)
- Bilan d'énergie à chaque scénario : clôture relative ET résidu absolu en
  J/m² (précision GPT2001 : un % peut être trompeur à faibles énergies)
- Convergence : maillage 100/200/400/800, dt 0,4→0,05 s, domaine 30–80 mm
- Contrôles permanents : 3A (cohérence dose : |S − e^−F| < 10⁻¹³) ; 3B (ΔT
  champ par champ) — script phase3AB_checks.py

## 6. Cinétiques (sources vérifiées — v2.1/v2.2)
- Pyrolyse (proxy cellulose) : Ea = 236 kJ/mol, A = 10^17,9 s⁻¹
  (Antal & Várhegyi 1998, Ind. Eng. Chem. Res. 37:1267–1275, Table 1 p. 1270,
  Avicel PH-105, évaluation SIMULTANÉE à 10 °C/min, log A = 17,9 publié)
  - Justification du choix : paire (Ea, A) cohérente issue d'un seul tableau ;
    l'abstract 1998 cite 228 kJ/mol (ajustement global) et l'abstract 1995
    238 kJ/mol (sans A) — 236 n'est PAS une constante universelle de la
    cellulose ; la dépendance substrat/procédure est explicitement reconnue.
    Avicel = PROXY, pas « la matière organique ».
- Spores, chaleur humide : D₁₂₁ = 18 s, z = 10 °C
  - Nicholson et al. 2000 (MMBR 64:548–572), Fig. 1 p. 552 (données Fox &
    Eder 1969, J. Food Sci. 34:518–521 : « Comparison of survivor curves of
    Bacillus subtilis spores subjected to wet and dry heat »), B. subtilis 5230.
    Setlow 2006 reste cité pour les mécanismes (Table 2 p. 519 : 18 min à
    90 °C, pas 18 s).
- Spores, chaleur sèche — DÉCISION 2026-12-08 : option (b) nominale
  - NOMINAL : D₁₆₀ = 300 s, z = 18 °C — régression de la droite « Dry heat »
    de la même Fig. 1 (fit central : 354 s / 18,1 °C, R² = 0,998 ; 300 s
    légèrement plus tuant → cohérent « survie = borne inférieure »).
  - SENSIBILITÉ secondaire : D₁₆₀ = 90 s, z = 20 °C — NE PAS citer comme
    valeur ponctuelle ISO 11138-4 (le standard donne des minima ; l'option
    sert uniquement de borne de sensibilité).
  - Croisement des deux jeux à T* ≈ 254 °C ; Ti sec à 300 kW/m² → présenter
    « 0–0,75 mm selon le paramétrage », pas une valeur binaire.
  - EXTRAPOLATION : la Fig. 1 couvre ~95–155 °C ; au-delà de ~160 °C la
    log-linéarité D/z est une HYPOTHÈSE, pas une cinétique validée. Le dire.
  - Rapport sec/humide : dépendant de la température (≈ 2,4×10³ à 121 °C avec
    le nominal), JAMAIS un facteur universel « ×1000 ».
- Forme D/z DIRECTE partout : D(T) = D_ref·10^((T_ref−T)/z) ;
  S = 10^(−∫dt/D(T(t))). Pas de conversion Arrhenius pour les spores.

## 7. Terminologie
- L1 vs L2 = « cross-verification » (cohérence mutuelle), pas « validation »
- « Survie organique ≈ 1 partout » = la dégradation thermique du proxy
  cellulose n'est pas le mécanisme limitant dans le domaine exploré ;
  ablation/oxydation/fragmentation peuvent changer la conclusion
- « d50 = 0 » = le front de 50 % de survie n'est pas atteint à profondeur
  positive dans le domaine ; cela ne signifie ni destruction totale en
  surface, ni survie nulle partout (précision GPT2001)
- « Conservateur » toujours défini par rapport à une grandeur précise

## 8. Dose thermique — DÉFINITION VERROUILLÉE (v2.3)
- Spores : F(d) = ln(10)·∫₀^{t_f} dt / D[T(d,t)]   ;   S = e^(−F)  ;
  S = 0,5 ⇔ F = ln 2. (Équivaut à S = 10^(−∫dt/D), avec k(T) = ln10/D(T).)
- Pyrolyse : F(d) = ∫₀^{t_f} A·e^(−Ea/RT(d,t)) dt ; S = e^(−F).
- Cohérence code–équations vérifiée (contrôle 3A) : max|S(x) − e^(−F(x))|
  = 1,4×10⁻¹⁴ ; à la cellule la plus proche du front, S = 0,489 et F = 0,716
  (F interpolé au front = ln 2 à la précision d'interpolation près).
- Fig. 7 : T_max, dose F, survie S et front d50 sont QUATRE grandeurs
  distinctes, affichées en panneaux séparés (précision GPT2001).

## 9. Valeurs candidates (convention grise ε = 0,8, L = 60 mm — Phase 2B/2C)
| d50 (mm) à q=100/300/500 kW/m² | SS | Ti | Al |
|---|---|---|---|
| pyrolyse | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| spores humides | 0 / 4,6 / 12,4 | 0 / 9,1 / 21,2 | 0 / 0 / 0 |
| spores sèches (nominal b) | 0 / 0 / 5,2 | 0 / 0–0,75* / 10,1 | 0 / 0 / 0 |
- *Ti sec à 300 kW/m² : 0 mm avec (b), 0,75 mm avec (a) — plage de sensibilité
- Sensibilité ε : SS humide q=300 → 0 mm (ε=0,5) à 4,6 mm (ε=0,8), 6,3 mm (ε=0,9)
- Cross-verification L1/L2 (q=300) : SS wet 4,72 vs 4,60 mm ; Ti wet 9,35 vs
  9,11 mm — accord ≤ 3 %

## 10. Figures et précisions
- Fig. 6 (remplacée) : « Sensitivity of spore survival depth to reference
  decimal-reduction time and temperature sensitivity » — chaleur HUMIDE,
  T_ref = 121 °C, SS, q_inc = 300 kW/m², ε = 0,8, Level 1 (convolution),
  D_ref ∈ [6, 60] s et z ∈ [6, 16] °C variés INDÉPENDAMMENT ; nominal (18, 10)
  marqué. Résultat : d50 = 4,0–6,6 mm sur la grille.
- NB incertitude corrélée : D_ref et z proviennent d'une même régression
  (Fig. 1 de Nicholson) — leur incertitude est CORRÉLÉE. Le Monte-Carlo
  (Phase 3) doit soit rééchantillonner les points/paramètres de la régression,
  soit présenter une analyse de scénarios assumée comme telle (pas une
  distribution expérimentale indépendante). Précision GPT2001.
- Fox & Eder 1969 : source primaire des données de la Fig. 1 de Nicholson
  (réf. 47) — à citer directement dans le manuscrit.

## 11. Phase 3 — feu vert conditionnel (GPT2001, 2026-12-08) — EXÉCUTÉE 2026-12-09
| Étape | Travail | Statut |
|---|---|---|
| 3A | Définition de la dose vérifiée (code–équations) | FAIT (v2.3) |
| 3B | Hiérarchie L1/L2 testée champ par champ (ΔT) | FAIT (v2.3) |
| 3C | Kapton et époxy (propriétés constantes + cinétiques exploratoires, Lua & Su 2006) | FAIT — level3/phase3C_materials.py |
| 3D | Monte-Carlo ε × q × scénarios D/z corrélés (N=20000, surface de réponse L2) | FAIT — level3/phase3D_montecarlo.py |
| 3E | Budget CFU et budget massique SÉPARÉS (aucune conversion CFU↔masse) | FAIT — level3/phase3EF_budget.py |
| 3F | Distribution de tailles (NASA SBM, nombre/masse/surface séparés) | FAIT — level3/phase3EF_budget.py |
| Synthèse | Rapport consolidé + Fig. 5 (budgets) + Fig. 8 (distributions d50) | FAIT — level3/REPORT.md |
