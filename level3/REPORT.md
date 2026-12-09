# REENTRY-BIO — Rapport consolidé Phase 3 (3C–3F) — v3, 2026-12-09

Conventions : `thermal_conventions_v2.md` v2.3. Statut : scénarios
EXPLORATOIRES — aucune valeur n'est une prédiction quantitative validée.
v3 intègre la revue finale GPT2001, dont la correction majeure : la survie
des spores dans un fragment est calculée sur la solution EXACTE d'une plaque
FINIE chauffée sur ses DEUX faces (plus de composition de deux profils
semi-infinis — fausse pour les plaques minces).

## 1. Phase 3C — Kapton et époxy (inchangée depuis v2)

Propriétés constantes (fabricant/littérature) ; cinétiques exploratoires
(Kapton ancré sur Lua & Su 2006, PDS 91:144–153, valeurs PDF à confirmer ;
époxy littérature feu). Convergence en domaine vérifiée (L=10/20/40 mm) :
époxy 7,24 mm (q=300) / 7,94 mm (q=500) à L ≥ 20 mm ; Kapton 4,83/5,21 mm.
Comparaison polymère/métal restreinte au cadre à propriétés constantes
(décomposition, carbonisation, évolution d'émissivité non représentés).
Pyrolyse Kapton/époxy derrière blindage : d50 = 0 partout (non limitante
dans le domaine exploré, statut exploratoire).

## 2. Phase 3D — Monte-Carlo (N = 20 000) — v2 inchangée

Trois états explicites de d50 (0 / front / censuré) ; aucune sentinelle ;
interpolation vérifiée sur 30 points par cas tirés uniformément dans
ε ∈ [0,5 ; 0,95] × q ∈ [100 ; 500 kW/m²] : erreur moyenne ≤ 0,06 mm,
maximale 0,19 mm ; quantiles sur les fronts seuls ; sensibilité locale
(one-at-a-time) ; histogrammes = sous-échantillon 1/20 (statistiques sur 20k).

| Cas | P(d50=0) | q50 fronts (mm) | [q5, q95] | extrapolation D/z |
|---|---|---|---|---|
| SS, humide | 0,378 | 3,7 | [0,0 ; 11,2] | 0 % |
| Ti, humide | 0,310 | 6,6 | [0,1 ; 19,2] | 0 % |
| SS, sec | 0,711 | 1,3 | [0,0 ; 5,3] | **100 %** |
| Ti, sec | 0,668 | 3,2 | [0,1 ; 9,8] | **100 %** |

**Statut sec : sensibilité exploratoire hors domaine cinétique validé.** La
température du front sec est toujours > 433 K (D₁₆₀ = 300 s exige T > 160 °C
pour S = 0,5 en ~1 min) : 100 % des seuils secs reposent sur l'extrapolation
log-linéaire au-delà de la plage expérimentale (~95–155 °C). Les statistiques
sèches ne sont PAS mélangées aux humides.

## 3. Phase 3F — Tailles (plaque cohérente) + sensibilité Lc_max

NASA SBM (N(>Lc) = 6c·Lc^(−1,6)) ; plaque : d_f = Lc/10, m = ρ_f·Lc³/10,
A = 2,4Lc² ; normalisation par masse parentale. **Sensibilité ajoutée : la
borne supérieure Lc_max** (les gros débris survivants de ~1 m dominent
surface × survie) :

| Lc_min | Lc_max | N/Gg | Lc médian masse | A_tot (m²/Gg) |
|---|---|---|---|---|
| 5 mm | 0,5 m | 4,1×10⁷ | 305 mm | 5,25×10⁴ |
| 5 mm | 2,0 m | 5,9×10⁶ | 1219 mm | 1,41×10⁴ |
| 5 cm | 0,5 m | 1,05×10⁶ | 313 mm | 3,90×10⁴ |
| 5 cm | 2,0 m | 1,49×10⁵ | 1224 mm | 1,21×10⁴ |

## 4. Phase 3E — Budgets séparés, survie de plaque finie (v3)

**Survie spores — plaque finie chauffée sur les deux faces** (BC Robin des
deux côtés ; d_f ≤ 2 mm : modèle lumped implicite) :

| S̄(d_f) | Lc=5 mm | 100 mm | 300 mm | 500 mm | 1 m | 2 m |
|---|---|---|---|---|---|---|
| SS, q=300 | 0 | 0 | 0,012 | 0,806 | 0,905 | 0,952 |
| SS, q=500 | 0 | 0 | 0 | 0,332 | 0,749 | 0,875 |
| Ti, q=300 | 0 | 0 | 0 | 0,054 | 0,812 | 0,906 |

Physique : une plaque mince (d_f ≲ 10 mm) tend vers l'équilibre radiatif
UNIFORME (~1500 K) — stérilisée ; la survie n'existe que pour
Lc ≳ 300–500 mm, où l'intérieur ne voit pas les deux fronts. Le chauffage
deux faces est une borne conservative pour des débris en culbute ; les
chants (4·Lc·d_f) sont traités comme les faces (hypothèse affichée).

**Budget CFU, par an** (11 Gg/an [2] ; bioburden log-moyen 3,2×10⁶ CFU/m²
appliqué à TOUTE la surface des fragments — MAJORANT affiché ; plage =
endpoints 10⁴–10⁹) :

| Cas | <S>_aire (Lc ≤ 0,5 m) | CFU/an | <S>_aire (Lc ≤ 2 m) | CFU/an |
|---|---|---|---|---|
| SS, q=300 | 0,132 | 2,4×10¹¹ [7,6×10⁸ ; 7,6×10¹³] | 0,493 | 2,4×10¹¹ |
| SS, q=500 | 0,009 | 1,6×10¹⁰ | 0,350 | 1,7×10¹¹ |
| Ti, q=300 | 0,0002 | 3,2×10⁸ | 0,362 | 1,8×10¹¹ |

Le budget CFU est dominé par les plus gros fragments (seuls survivants) et
par l'incertitude bioburden (5 décades).

**Budget massique organique, par an** (ablation deux faces, δ_abl = 1 mm ;
<S_org>_masse = 0,889 ; sensibilité δ_abl : 0,942 / 0,794 / 0,563 pour
0,5 / 2 / 5 mm) : M_surv = 1,0 / 9,8 / 978 / 9,8×10³ kg/an pour
f_org = 10⁻⁷ / 10⁻⁶ / 10⁻⁴ / 10⁻³. Réconciliation : « 1,1–11 kg/an »
(revue) = masse initiale pour f ∈ [10⁻⁷, 10⁻⁶] ; l'ancien « 0,1 kg/an »
utilisait S = 0,01 affirmé ; S est désormais calculé (0,56–0,94). δ_abl
reste une hypothèse exploratoire (pas de valeur représentative affirmée).

## 5. Garde-fous — statut

1. Traçabilité : figures/tables générées par les scripts du dépôt.
2. Provenance des incertitudes : distinguée partout (mesuré / lu sur figure
   / hypothèse / distribution exploratoire).
3. Domaine de validité : ablation, oxydation, propriétés constantes,
   extrapolation D/z (sec : 100 % extrapolé) explicites.
4. Pas de conversion survie → flux sans la chaîne complète.

## 6. Hiérarchie d'intégration dans le manuscrit (décision GPT2001, adoptée)

| Résultat | Statut | Place |
|---|---|---|
| Fronts humides SS/Ti, dépendance à q | Principal (conditionnel au scénario) | Results |
| Monte-Carlo humide | Incertitude exploratoire | Results |
| Monte-Carlo sec | Sensibilité hors domaine validé | Results secondaires / Discussion |
| Distribution 3F | Modèle géométrique | Methods + SI |
| Budget CFU | Estimation de scénario, majorant | Discussion |
| Budget massique | Estimation exploratoire | Discussion |
| Kapton/époxy vs métaux | Comparaison à propriétés constantes | Results secondaires |

## 7. Points ouverts pour le manuscrit

- Confirmer sur les PDF : cinétiques Kapton (Lua & Su 2006) et époxy.
- δ_abl : ancrer sur la littérature de désintégration (aucune valeur
  « représentative » sans source).
- Bioburden : fraction de surface réellement contaminée (facteur dominant
  du budget CFU) ; faces de fracture fraîches probablement stériles.
- Régime sec : présenter comme sensibilité exploratoire uniquement.
- Lc_max : la distribution NASA SBM doit être complétée par les gros
  débris survivants (≥ 0,5–2 m) — sensibilité affichée, à documenter.
