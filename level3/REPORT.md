# REENTRY-BIO — Rapport consolidé Phase 3 (3C–3F) — 2026-12-09

Conventions : `thermal_conventions_v2.md` v2.3. Statut : scénarios
EXPLORATOIRES — aucune valeur ci-dessous n'est une prédiction quantitative
validée. Les quatre garde-fous de la revue GPT2001 sont respectés et
documentés au fil des sections.

## 1. Phase 3C — Kapton et époxy

Propriétés constantes (fabricant/littérature) : Kapton 100HN k=0,12 W/m/K,
ρcₚ=1,55×10⁶ J/m³/K (α=7,7×10⁻⁸ m²/s) ; époxy générique k=0,30,
ρcₚ=1,56×10⁶ (α=1,9×10⁻⁷). Cinétiques de pyrolyse EXPLORATOIRES :
Kapton (Ea=220 kJ/mol, A=10¹⁴ s⁻¹) ancré sur Lua & Su 2006
(Polym. Degrad. Stab. 91:144–153) — valeurs nominales À CONFIRMER sur le
PDF ; époxy (Ea=170, A=10¹¹) — littérature feu, à consolider.

Résultats (spores humides, ε=0,8) :
- Blindage polymère : d50 = 4,8 mm (Kapton) / 7,4 mm (époxy) à q=300 ;
  5,2 / 8,4 mm à q=500. Le polymère est MOINS protecteur que l'acier
  (4,6 mm) : faible diffusivité → chaleur piégée en surface (Ts_max ≈ 1370 K,
  63 % du flux re-rayonné), zone létale plus profonde que le métal.
- Matière organique Kapton/époxy derrière blindage SS/Ti : d50 = 0 partout
  → la pyrolyse des polymères techniques n'est pas plus limitante que celle
  de la cellulose dans le domaine exploré (T_int < 450 K). La conclusion
  « pyrolyse non limitante » est robuste au changement de proxy.

## 2. Phase 3D — Monte-Carlo (N = 20 000)

Méthode : surface de réponse d50(ε, q) calculée par Level 2 (nx=200, dt=0,2,
L=60 mm), puis tirage interpolé. Distributions : ε ~ triangulaire(0,5 ; 0,8 ;
0,95) (métaux oxydés, exploratoire) ; q ~ log-uniforme [100, 500] kW/m² ;
D/z par SCÉNARIOS CORRÉLÉS (pas de tirage indépendant) : sec nominal
(300 s, 18 °C) 0,6 / fit central (354 s, 18,1 °C) 0,2 / sensibilité
(90 s, 20 °C) 0,2 ; humide nominal uniquement.

| Cas | P(d50 = 0) | q50 (mm) | [q5, q95] (mm) | moyenne (mm) | front > 433 K (extrapolation D/z) |
|---|---|---|---|---|---|
| SS, humide | 0,377 | 0,4 | [0 ; 10,4] | 2,7 | 0,0 % |
| Ti, humide | 0,309 | 1,9 | [0 ; 18,2] | 5,3 | 0,0 % |
| SS, sec | 0,711 | 0,0 | [0 ; 3,7] | 0,5 | 13,2 % |
| Ti, sec | 0,668 | 0,0 | [0 ; 7,8] | 1,3 | 15,8 % |

Sensibilité (tornado) : q_peak domine (médiane 0→9,8 mm SS humide entre
quantiles 10/90), ε secondaire (0→1,8 mm). Sorties : samples CSV,
`phase3D_summary.json`, `fig8_montecarlo_d50.png`.

Lecture honnête : dans 30–70 % des scénarios tirés, aucun front de 50 % de
survie n'apparaît (d50 = 0, tout survit) ; les fronts non nuls restent
≤ ~18 mm ; la part en zone d'extrapolation D/z (front > 433 K) est nulle en
humide et ~13–16 % en sec → l'incertitude cinétique sèche au-delà de 160 °C
se matérialise quantitativement.

## 3. Phase 3F — Distribution de tailles de fragments

NASA Standard Breakup Model : N(>Lc) = 6·c·Lc^(−1,6) ; normalisation :
masse totale des fragments = masse du parent (par Gg). Géométrie « plaque » :
d_f = Lc/10, A = 2Lc², m = ρ_f·Lc³ (ρ_f = 2700 kg/m³). Coupures
Lc_min ∈ {5 mm, 5 cm}.

| Lc_min | N(>Lc_min) par Gg | Lc médian (nombre) | (masse) | (surface) | A_tot (m²/Gg) |
|---|---|---|---|---|---|
| 5 mm | 4,1×10⁶ | 7,7 mm | 305 mm | 128 mm | 4,4×10³ |
| 5 cm | 1,1×10⁵ | 76 mm | 313 mm | 204 mm | 3,3×10³ |

La distribution en masse est dominée par les gros fragments ; la surface
exposée, elle, est peu sensible à la coupure (normalisation en masse).

## 4. Phase 3E — Deux budgets SÉPARÉS (aucune conversion CFU ↔ masse)

Hypothèses : bioburden 10⁴–10⁹ CFU/m² [4] (log-moyenne 3,2×10⁶) appliqué à
TOUTE la surface des fragments (majorant : la fragmentation crée des faces
internes stériles) ; S_spore(Lc) = max(0, 1 − 2·d50/d_f) (deux faces
chauffées) ; S_org(Lc) = max(0, 1 − 2·δ_abl/d_f), δ_abl = 1 mm (la pyrolyse
n'est pas limitante — 2B/2C). Masse de rentrée : 11 Gg/an [2].

Budget CFU (viabilité spores), par an : **5×10¹⁰ CFU/an** (log-moyenne,
SS humide q=300, Lc ≥ 5 mm), plage [1,6×10⁸ ; 1,6×10¹³] dominée par
l'incertitude bioburden ; <S>_aire = 0,085–0,46 selon le scénario ; la
coupure Lc_min change le résultat de ≤ 25 %.

Budget massique organique, par an : M_surv = <S_org>_masse × f_org × 11 Gg.
<S_org>_masse = 0,89 (δ_abl = 1 mm) ; sensibilité δ_abl : 0,94 (0,5 mm) ;
0,79 (2 mm) ; 0,56 (5 mm). Pour f_org ∈ [10⁻⁷, 10⁻⁶] :
**M_surv ≈ 1–10 kg/an** ; f_org = 10⁻⁴ → ~10² kg/an ; 10⁻³ → ~10³ kg/an.
Cela réconcilie le « 1,1–11 kg/an » de la revue (masse initiale, S=1) avec
l'ancien « 0,1 kg/an » (S=0,01 affirmé) : le facteur S est désormais CALCULÉ
(géométrie + ablation), pas postulé. La Fig. 5 (budgets + incertitudes) est
régénérée depuis ces sorties.

## 5. Garde-fous (revue GPT2001) — statut

1. Traçabilité : figures/tables générées depuis les scripts du dépôt ; les
   sorties L1 antérieures au correctif d'intégration sont supersédées.
2. Provenance des incertitudes : distingué dans chaque section
   (mesuré / lu sur figure / hypothèse / distribution exploratoire).
3. Domaine de validité : ablation, oxydation, propriétés constantes et
   extrapolation D/z restent des limites explicites.
4. Pas de conversion directe survie de fragment → flux annuel sans les
   étapes de la distribution de tailles et des budgets séparés ci-dessus.

## 6. Points ouverts pour le manuscrit

- Confirmer sur le PDF Lua & Su 2006 les valeurs cinétiques Kapton.
- Source à consolider pour l'époxy (cinétique et propriétés).
- δ_abl : valeur représentative de l'ablation réelle des débris (0,5–2 mm ?)
  à ancrer sur la littérature de désintégration.
- Bioburden : la fraction de surface réellement contaminée (vs surface
  totale des fragments) est le facteur dominant du budget CFU.
