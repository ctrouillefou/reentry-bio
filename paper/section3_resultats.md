# Section 3 — Résultats (publication complète, ~2500 mots)

## 3.1 Survie de la matière organique (Level 1, 0-D)

La Figure 2 présente les fractions de survie S(q_peak, d) calculées par le
modèle 0-D pour un blindage inox (SS) et titane (Ti), en régimes humide et sec.

**Résultat principal** : la survie de la matière organique est une fonction
quasi-binaire de la profondeur de blindage. Pour l'inox, le seuil S = 0,5 est
atteint à **2–4 mm** pour l'ensemble de la plage de flux étudiée (100–500
kW/m²). Le titane, plus diffusif thermiquement (α = 9,0×10⁻⁶ m²/s vs 4,0×10⁻⁶
pour l'inox), exige **3–5 mm** de plus pour atteindre le même niveau de survie.

La sensibilité aux paramètres cinétiques (Figure 6) montre que le seuil absolu
varie de 1,7 à 5,4 mm sur la plage A ∈ [10¹², 10¹⁴] s⁻¹ et Ea ∈ [150, 250]
kJ/mol. Cependant, la **hiérarchie** entre matière organique (seuil millimétrique)
et organismes viables (seuil centimétrique) est conservée sur toute la grille —
c'est la robustesse du résultat qui est le message central, pas la valeur absolue.

## 3.2 Viabilité des spores (Level 1, 0-D)

La survie des spores viables est nettement plus exigeante. Pour l'inox en
régime humide (conservateur), le seuil S = 0,5 est atteint à **12–18 mm** ;
en régime sec (biofilms déshydratés, [10]), il descend à **8–12 mm**. Le titane
exige ~4–5 mm de plus que l'inox dans le régime sec ; dans le régime humide,
le seuil dépasse les 20 mm explorés ici.

Le critère cinétique D/z (Setlow [19]) et le critère thermique ≤ 100 °C
(Mileikowsky [9]) convergent vers les mêmes bornes de blindage — cohérence
attendue, les deux encodant la même sensibilité thermique des spores autour
de 100–121 °C.

## 3.3 Résolution spatiale (Level 2, FiPy)

La Figure 3 présente les profils de température T(x,t) et de survie χ(x,t)
calculés par le modèle 1-D FiPy pour l'inox à 300 kW/m². La conduction
transitoire produit un profil de température monotone décroissant de la surface
vers l'intérieur, avec un front de chaleur qui pénètre progressivement pendant
le pic (30–60 s). Le profil de survie χ(x) présente une transition raide :
χ ≈ 0 en surface (x < 8 mm), χ ≈ 1 en profondeur (x > 12 mm), avec un front
interpolé à **d50 = 10,2 mm** pour la matière organique et **18,5 mm** pour
les spores.

## 3.4 Comparaison Level 1 vs Level 2

La Figure 4 compare les fronts de survie d50(q_peak) des deux niveaux de
modélisation. Le modèle 0-D (Level 1) est **conservateur** : il sous-estime
systématiquement le seuil de survie, avec un écart de ×3–5 pour la matière
organique et ×1,5 pour les spores (Tableau 2). Cet écart est attendu : le
modèle 0-D inclut un refroidissement post-pic artificiel et un cap adiabatique
qui limitent la température intérieure, tandis que le modèle FiPy résout la
conduction pure sans ces hypothèses.

**Tableau 2** — Seuils de survie d50 à 300 kW/m² (mm) :

| Configuration | Level 1 (0-D) | Level 2 (FiPy) | Ratio |
|---|---|---|---|
| SS / organique | 2,0 | 9,9 | 5,0 |
| SS / spores (wet) | 12,2 | 18,4 | 1,5 |
| Ti / organique | 3,3 | 10,6 | 3,2 |
| Ti / spores (wet) | 20,4 | 18,4 | 0,9* |

*Pour Ti/spores, le 0-D dépasse légèrement le FiPy (ratio 0,9) : la cap
adiabatique du 0-D, plus contraignante pour le titane (faible ρcp), limite
artificiellement le chauffage en profondeur et surestime le seuil. Ce cas
particulier illustre la limite du modèle 0-D pour les matériaux à faible
capacité thermique volumique.

## 3.5 Budget de masse biologique

La Figure 5 présente le budget M_bio = Σ m_i · f_i · S_i pour l'année 2029
(projection [2]). Avec une masse de rentrée totale > 11 Gg/an et des fractions
biologiques f_i ∈ [10⁻⁷, 10⁻⁶] (biofilms de surface [4,5]), le budget total
est de l'ordre de **0,1 kg/an** — petit en valeur absolue, mais non négligeable
et croissant avec la population de débris. Les contributions dominantes sont
les payloads de mégaconstellations (0,06 kg/an) et les débris de fragmentation
(0,04 kg/an). Les payloads biologiques dédiés [3,14] sont exclus du budget de
masse (masse totale négligeable) mais traités séparément en discussion (leur
viabilité S est élevée).

## 3.6 Robustesse de la hiérarchie

Le résultat central est la **robustesse de la hiérarchie** : la matière
organique survit derrière quelques millimètres de blindage, tandis que les
organismes viables exigent des centimètres — un facteur 3–5 (Level 1) à 1,6–2
(Level 2) qui est insensible à l'incertitude sur les paramètres cinétiques
(Figure 6) et au choix du niveau de modélisation (Figure 4). Cette hiérarchie
est la conséquence directe de la différence de seuils thermiques : pyrolyse
vers 600–900 K vs inactivation des spores vers 373 K (100 °C).
