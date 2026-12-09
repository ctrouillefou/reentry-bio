# REENTRY-BIO — Rapport consolidé Phase 3 (3C–3F) — v2, 2026-12-09

Conventions : `thermal_conventions_v2.md` v2.3. Statut : scénarios
EXPLORATOIRES — aucune valeur n'est une prédiction quantitative validée.
v2 intègre les corrections de la revue technique GPT2001 (géométrie 3F,
états de d50, profils de survie, convergence de domaine, ordres de grandeur).

## 1. Phase 3C — Kapton et époxy

Propriétés constantes (fabricant/littérature) : Kapton 100HN k=0,12 W/m/K,
ρcₚ=1,55×10⁶ J/m³/K (α=7,7×10⁻⁸ m²/s) ; époxy générique k=0,30,
ρcₚ=1,56×10⁶ (α=1,9×10⁻⁷). Cinétiques de pyrolyse EXPLORATOIRES :
Kapton (Ea=220 kJ/mol, A=10¹⁴ s⁻¹) ancré sur Lua & Su 2006 (PDS 91:144–153,
valeurs à confirmer sur le PDF) ; époxy (Ea=170, A=10¹¹) littérature feu.

**Convergence en épaisseur de domaine** (revue GPT2001) — d50 spores humides :

| | L=10 mm | L=20 mm | L=40 mm |
|---|---|---|---|
| Kapton, q=300 | 4,83 | 4,83 | 4,83 |
| Kapton, q=500 | 5,21 | 5,21 | 5,22 |
| Époxy, q=300 | 7,40 | **7,24** | 7,24 |
| Époxy, q=500 | 8,35 | **7,94** | 7,94 |

Le domaine de 10 mm biaisait l'époxy de +0,16/+0,41 mm (front proche de la
face arrière) — L=20 mm est convergé et sert de référence.

**Lecture restreinte** : à T_s ≈ 1370 K avec propriétés constantes, la
comparaison polymère/métal ne vaut que dans ce cadre (décomposition,
carbonisation, retrait et évolution d'émissivité non représentés). On ne
conclut PAS à une propriété intrinsèque des polymères en rentrée réelle :
« dans les configurations simulées à propriétés constantes, l'époxy demande
plus de blindage que l'inox pour les spores » (7,24 vs 4,6 mm à q=300).
Pyrolyse Kapton/époxy derrière blindage SS/Ti : d50 = 0 partout — la
conclusion « pyrolyse non limitante » reste exploratoire tant que les
cinétiques polymères ne sont pas confirmées.

## 2. Phase 3D — Monte-Carlo (N = 20 000) — v2

Corrections : trois états EXPLICITES pour d50 (0 = tout survit ; front ;
« aucune survie ≥ 50 % dans le domaine ») — plus de sentinelle NA=100 ;
statistiques sur les tirages À FRONT uniquement, avec P(d50=0) à part ;
précision d'interpolation vérifiée sur 30 points Level 2 indépendants par
cas : |erreur| moyenne ≤ 0,06 mm, maximale 0,19 mm (SS/Ti, humide/sec) ;
sensibilité « one-at-a-time au point de référence » (renommée — pas un
tornado conditionnel) ; histogrammes = sous-échantillon 1/20 (les
statistiques JSON portent sur les 20 000).

Distributions d'entrée : ε ~ triangulaire(0,5 ; 0,8 ; 0,95) ; q ~
log-uniforme [100, 500] kW/m² ; D/z sec par SCÉNARIOS corrélés
(nominal 0,6 / fit central 0,2 / sensibilité 0,2). Aucun tirage censuré
dans la grille explorée (fronts < 60 mm dans tous les cas).

| Cas | P(d50=0) | q50 fronts (mm) | [q5, q95] fronts | moyenne fronts | fronts en zone extrapolée D/z |
|---|---|---|---|---|---|
| SS, humide | 0,378 | 3,7 | [0,0 ; 11,2] | 4,4 | 0,0 % |
| Ti, humide | 0,310 | 6,6 | [0,1 ; 19,2] | 7,7 | 0,0 % |
| SS, sec | 0,711 | 1,3 | [0,0 ; 5,3] | 1,8 | **100 %** |
| Ti, sec | 0,668 | 3,2 | [0,1 ; 9,8] | 3,9 | **100 %** |

Lecture importante (corrigée) : la température du front sec est TOUJOURS
> 433 K (la cinétique D₁₆₀ = 300 s exige T > 160 °C pour atteindre S = 0,5
en ~1 min) — donc **100 % des seuils secs reposent sur l'extrapolation
log-linéaire au-delà de la plage expérimentale (~95–155 °C)**. Le chiffre
antérieur « 13–16 % » était un artefact de comptage. L'analyse « sans
extrapolation » est vide pour le régime sec — c'est l'information elle-même.
Les fronts humides restent dans la bande expérimentale (0 %).

Sensibilité locale : q_peak domine (SS humide : d50 au point de référence
1,0 mm ; q₁₀→q₉₀ : 0 → 9,8 mm), ε secondaire (0 → 1,8 mm). Les probabilités
sont CONDITIONNELLES aux distributions d'entrée retenues — pas des
probabilités de survie en rentrée réelle.

## 3. Phase 3F — Distribution de tailles (géométrie corrigée)

NASA SBM : N(>Lc) = 6·c·Lc^(−1,6) ; plaque COHÉRENTE : d_f = Lc/10,
V = Lc³/10, m = ρ_f·Lc³/10, surface totale A = 2Lc² + 4Lc·d_f = 2,4Lc²
(ρ_f = 2700 kg/m³) ; normalisation : masse des fragments = masse du parent.

| Lc_min | N(>Lc_min) par Gg | Lc médian (nb) | (masse) | (surface) | A_tot (m²/Gg) |
|---|---|---|---|---|---|
| 5 mm | 4,1×10⁷ | 7,7 mm | 305 mm | 128 mm | 5,2×10⁴ |
| 5 cm | 1,1×10⁶ | 76 mm | 313 mm | 204 mm | 3,9×10⁴ |

## 4. Phase 3E — Deux budgets SÉPARÉS (aucune conversion CFU ↔ masse)

Survie intégrée sur le PROFIL LOCAL S(x) du Level 2 (chauffage deux faces) :
S_eff(Lc) = (1/d_f)·∫₀^{d_f} S(x)·S(d_f−x) dx — remplace la formule
simplifiée max(0, 1−2·d50/d_f). Pour l'organique : profil d'ablation
(S = 1 hors des couches δ_abl sous chaque face, pyrolyse non limitante) →
S_eff,org = max(0, 1−2·δ_abl/d_f). Hypothèse MAJORANTE affichée : bioburden
appliqué à toute la surface des fragments (les faces de fracture fraîches
sont supposées contaminées). Masse de rentrée : 11 Gg/an [2].

**Budget CFU (viabilité spores), par an** (log-moyenne bioburden
3,2×10⁶ CFU/m² ; plage = endpoints 10⁴–10⁹) :

| Scénario | <S>_aire | CFU/an (Lc ≥ 5 mm) |
|---|---|---|
| SS humide, q=300 | 0,321 | 5,9×10¹¹ [1,8×10⁹ ; 1,8×10¹⁴] |
| SS humide, q=500 | 0,083 | 1,5×10¹¹ |
| Ti humide, q=300 | 0,149 | 2,7×10¹¹ |

La plage est dominée par l'incertitude bioburden (5 décades) ; la coupure
Lc_min ne change le résultat que de ≤ 10 %.

**Budget massique organique, par an** — M_surv = <S_org>_masse × f_org ×
11 Gg ; <S_org>_masse = 0,889 (δ_abl = 1 mm) ; sensibilité δ_abl :
0,942 (0,5 mm) ; 0,794 (2 mm) ; 0,564 (5 mm) :

| f_org | M_init (kg/an) | M_surv (kg/an) |
|---|---|---|
| 10⁻⁷ | 1,1 | 1,0 |
| 10⁻⁶ | 11 | 9,8 |
| 10⁻⁴ | 1100 | 978 |
| 10⁻³ | 11000 | 9,8×10³ |

Réconciliation (à présenter dans le papier) : « 1,1–11 kg/an » (revue) =
masse INITIALE pour f ∈ [10⁻⁷, 10⁻⁶] ; l'ancien « 0,1 kg/an » résultait
d'un S = 0,01 affirmé ; désormais S est CALCULÉ (0,56–0,94 selon δ_abl) —
la plage survivante pour f ∈ [10⁻⁷, 10⁻⁶] est ≈ 0,6–10 kg/an. δ_abl reste
une hypothèse exploratoire, pas une mesure d'ablation de fragments réels.

## 5. Garde-fous (revue GPT2001) — statut

1. Traçabilité : figures/tables générées par les scripts du dépôt.
2. Provenance des incertitudes : mesuré / lu sur figure / hypothèse /
   distribution exploratoire — distingué dans chaque section.
3. Domaine de validité : ablation, oxydation, propriétés constantes,
   extrapolation D/z (dont le régime sec, 100 % extrapolé) explicites.
4. Pas de conversion survie → flux annuel sans la chaîne complète
   (tailles + profils + budgets séparés).

## 6. Points ouverts pour le manuscrit

- Confirmer sur le PDF Lua & Su 2006 les valeurs cinétiques Kapton.
- Source à consolider pour l'époxy (cinétique et propriétés).
- δ_abl : ancrer sur la littérature de désintégration (0,5–2 mm ?).
- Bioburden : fraction de surface réellement contaminée (facteur dominant
  du budget CFU) ; les surfaces internes créées par fragmentation sont
  probablement stériles → le budget CFU est un majorant.
- Régime sec : tous les seuils sont extrapolés → à présenter comme
  scénario de sensibilité, pas comme résultat cinétique central.
