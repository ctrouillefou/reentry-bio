# REENTRY-BIO — Conventions thermiques verrouillées (Phase 2A) — v2.2
# v2.0 validée par GPT2001 (2026-12-08, réserves levées sur la BC Robin grise).
# v2.1 : corrections bibliographiques (§6).
# v2.2 : décision chaleur sèche (option b nominale) + précisions GPT2001
#        (résidu énergétique absolu, ε incertitude de 1er ordre, d50=0).

## 1. Scénario thermique
- q_inc(t) = q_peak·exp(−((t−t_peak)/σ_t)²), t_peak = 45 s, σ_t = 15 s, t ∈ [0, 90 s]
- q_peak ∈ [100, 500] kW/m² — balayage exploratoire (hypothèse de scénario,
  PAS une reconstruction de trajectoire de rentrée)
- q_inc est un FLUX INCIDENT (convectif + radiatif), absorbé par une surface
  grise d'absorptivité α_s = ε (loi de Kirchhoff)

## 2. Condition de surface (Robin, formulation 1 retenue)
  −k ∂T/∂x|₀ = ε·q_inc(t) − εσ(T_s⁴ − T_amb⁴)
- ε = 0,8 (scénario de référence, inox oxydé)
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

## 4. Level 1 — référence analytique (borne sup de T)
- Conduction semi-infinie pilotée par le flux absorbé, sans pertes :
  T(x,t) = T0 + ∫₀ᵗ ε·q_inc(t')/(ρcₚ)·(1/√(πα(t−t')))·exp(−x²/(4α(t−t'))) dt'
- Implémentation : level2_v2/level1_convolution.py

### 4.2 Hiérarchie des températures — SOUS CONDITIONS (précision GPT2001)
- À flux absorbé, propriétés, géométrie et conditions initiales identiques :
  T_L1(x,t) ≥ T_L2(x,t) ; cinétiques monotones ⇒ S_L1(x) ≤ S_L2(x).
  → L1 = référence conservative DÉMONTRÉE vis-à-vis de L2.
- T_L2 ≥ T_réelle : hypothèse physique plausible, PAS une borne démontrée
  (l'ablation modifie géométrie, épaisseur, propriétés).

## 5. Level 2 — référence numérique
- Conduction 1-D transitoire implicite, BC Robin (§2), arrière adiabatique (§3)
- Deux implémentations croisées : tridiagonale NumPy (thermal_1d_np.py) et
  FiPy (thermal_1d_fipy.py, terme source implicite + Picard)
- Bilan d'énergie à chaque scénario : clôture relative ET résidu absolu en
  J/m² (précision GPT2001 : un % peut être trompeur à faibles énergies)
- Convergence : maillage 100/200/400/800, dt 0,4→0,05 s, domaine 30–80 mm

## 6. Cinétiques (sources vérifiées — v2.1/v2.2)
- Pyrolyse (proxy cellulose) : Ea = 236 kJ/mol, A = 10^17,9 s⁻¹
  (Antal & Várhegyi 1998, Ind. Eng. Chem. Res. 37:1267–1275, Table 1 p. 1270,
  Avicel PH-105, évaluation SIMULTANÉE à 10 °C/min, log A = 17,9 publié)
  - Justification du choix : paire (Ea, A) cohérente issue d'un seul tableau ;
    l'abstract 1998 cite 228 kJ/mol (ajustement global) et l'abstract 1995
    238 kJ/mol (sans A) — 236 n'est PAS une constante universelle de la
    cellulose ; la dépendance substrat/procédure est explicitement reconnue
    (sensibilité Fig. 6 : Ea ∈ [190, 250] kJ/mol, A ∈ [10^16, 10^19] s⁻¹).
- Spores, chaleur humide : D₁₂₁ = 18 s, z = 10 °C
  - Nicholson et al. 2000 (MMBR 64:548–572), Fig. 1 p. 552 (données Fox &
    Eder 1969, J. Food Sci. 34:518–521), B. subtilis 5230. Setlow 2006 reste
    cité pour les mécanismes (Table 2 p. 519 : 18 min à 90 °C, pas 18 s).
- Spores, chaleur sèche — DÉCISION 2026-12-08 : option (b) nominale
  - NOMINAL : D₁₆₀ = 300 s, z = 18 °C — régression de la droite « Dry heat »
    de la même Fig. 1 (fit central : 354 s / 18,1 °C, R² = 0,998 ; 300 s
    légèrement plus tuant → cohérent « survie = borne inférieure »).
    Même source, même figure, même organisme que l'humide.
  - SENSIBILITÉ secondaire : D₁₆₀ = 90 s, z = 20 °C — NE PAS citer comme
    valeur ponctuelle ISO 11138-4 (le standard donne des minima ; l'option
    sert uniquement de borne de sensibilité).
  - Croisement des deux jeux à T* ≈ 254 °C : (a) tue plus vite en dessous,
    (b) au-dessus (pente z plus raide). Ti sec à 300 kW/m² → présenter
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

## 8. Sorties et reproductibilité
- d50 (interpolation linéaire), T_max(d), dose cinétique F(d) = ∫k(T)dt
  (S = e^(−F) ; S = 0,5 ⇔ F = ln 2), profils T(x,t), χ(x,t)
- Figure « dommages thermiques » : T_max, dose, S et d50 sont QUATRE
  grandeurs distinctes, affichées séparément (précision GPT2001)
- Figures générées par les scripts depuis les sorties réelles (CSV/JSON),
  sans données codées en dur

## 9. Valeurs candidates (convention grise ε = 0,8, L = 60 mm — Phase 2B)
| d50 (mm) à q=100/300/500 kW/m² | SS | Ti | Al |
|---|---|---|---|
| pyrolyse | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| spores humides | 0 / 4,6 / 12,4 | 0 / 9,1 / 21,2 | 0 / 0 / 0 |
| spores sèches (nominal b) | 0 / 0 / 5,2 | 0 / 0–0,75* / 10,1 | 0 / 0 / 0 |
- *Ti sec à 300 kW/m² : 0 mm avec (b), 0,75 mm avec (a) — plage de sensibilité
- Sensibilité à la convention : SS humide q=300 → 4,6 mm (gris ε=0,8) à
  7,9 mm (Neumann/ε=1) ; à ε : 0 mm (ε=0,5) → 6,3 mm (ε=0,9)
- Cross-verification L1/L2 (q=300) : SS wet 4,72 vs 4,59 mm ; Ti wet 9,35 vs
  9,11 mm — accord ≤ 3 %

## 10. Vérifications restantes
- Fox & Eder 1969 (réf. 47 de Nicholson) : source primaire des données —
  à citer directement si accessible.
- Antal & Várhegyi 1998 : confirmer la justification du choix Avicel/
  10 °C/min dans le manuscrit (vs 228 kJ/mol de l'abstract).
- Fig. 6 : replacée — sensibilité cinétique des SPORES (D_ref × z), la
  sensibilité pyrolyse A/Ea n'ayant plus de contenu dans le modèle corrigé
  (pyrolyse non limitante → d50 = 0 sur toute la grille).
