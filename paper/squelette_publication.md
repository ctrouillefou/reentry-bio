# Publication complète — squelette IMRaD détaillé
# Titre de travail : "Survivability of organic and biological material during
# atmospheric re-entry of space debris: a reactive-transport modelling framework"

## Cible : Astrobiology (Mary Ann Liebert) — ou Icarus / Acta Astronautica
## Longueur : ~8000-10000 mots, 6-8 figures

---

## 1. Introduction (~1200 mots)

### 1.1 Le problème
- Croissance RSO, rentrées incontrôlées, injection stratosphérique [1,2]
- Fraction organique/biologique non quantifiée [4,5,16]
- Lacune : pas de traitement quantitatif du devenir pendant la rentrée

### 1.2 Contexte scientifique
- Microbiologie spatiale : résistance spores [10,16], Deinococcus [12,17]
- Virus : T7 [8], MS2 [15], revues [6,7]
- Lithopanspermie : [9,11], seuil 100 °C [9]
- Protection planétaire : [13], extension au debris population

### 1.3 Contribution
- Framework couplé : budget (Eq. 1) + fate model (Eq. 2) + impact
- Deux niveaux : 0-D conservatif (Level 1) + 1-D FiPy (Level 2)
- Résultat clé : hiérarchie organique (mm) vs spores (cm), robuste aux incertitudes

---

## 2. Matériel et méthodes (~2000 mots)

### 2.1 Scénario thermique de rentrée
- Profil gaussien q(t), q_peak = 100–500 kW/m², τ = 30 s [16]
- T_surface par équilibre radiatif
- Paramètres : ε = 0,8, T0 = 293 K

### 2.2 Modèle Level 1 (0-D)
- Éq. 2 : dχ/dt = −A·exp(−Ea/(R·T))·χ
- Solution analytique χ = exp(−∫k dt)
- Modèle thermique : atténuation exp(−d/δ) + capacité adiabatique
- Matériaux : SS, Ti, Al (α, k, ρcp)

### 2.3 Modèle Level 2 (1-D FiPy)
- Conduction transitoire : ρcp ∂T/∂t = k ∂²T/∂x²
- BC : T(0,t) = T_surf(t), ∂T/∂x(L,t) = 0
- Réaction in situ : χ ← χ·exp(−k(T)Δt)
- Maillage : 200 cellules, L = 20 mm

### 2.4 Cinétiques
- Pyrolyse cellulose : Ea = 238 kJ/mol, A = 10¹³ s⁻¹ [18]
- Spores : D₁₂₁ = 18 s, z = 10 °C (wet) ; D₁₆₀ = 90 s, z = 20 °C (dry) [19]
- Conversion D/z → Arrhenius équivalente

### 2.5 Validation
- Endpoints expérimentaux : fusées-sondes (1,2 km/s, 145 °C, 1–4 %) [16]
- STONE (7,7 km/s, 0 % à 2 cm) [16]
- Columbia (C. elegans, 61,2 km) [16]
- ALH84001 (≤ 40 °C) [10]

---

## 3. Résultats (~2500 mots)

### 3.1 Level 1 : heatmaps de survie
- Figure 2 : S(q_peak, d) pour SS/Ti × wet/dry
- Seuils : organique 2–4 mm, spores 6–18 mm
- Hiérarchie robuste (facteur 3–5)

### 3.2 Level 2 : profils spatiaux
- Figure 3 : T(x,t) et χ(x,t) à 3 instants
- Front de survie d50(q_peak) : interpolation χ = 0,5
- Comparaison Level 1 vs Level 2 : écart 119 % (justifié par conservativité)

### 3.3 Sensibilité
- Balayage A/Ea : survie quasi-binaire en T → robustesse
- Effet matériau : SS < Ti (α plus faible)
- Effet hydratation : wet > dry (×1000 [10])

### 3.4 Budget M_bio
- Figure 4 : M_bio(Δt) pour scénarios 2029 [2]
- f_i : biofilms [4,5], payloads [3,14]
- S_i : issu de Level 1/Level 2

---

## 4. Discussion (~2000 mots)

### 4.1 Interprétation
- Hiérarchie des seuils : organique survit à mm, spores à cm
- Conséquence : biocontamination possible mais peu probable (fragments profonds rares)

### 4.2 Limites
- Modèle illustratif, pas prédictif
- Pas de fragmentation explicite, pas d'oxydation
- D/z : valeurs représentatives, à affiner par souche

### 4.3 Implications
- Protection planétaire : extension au debris population [13]
- Observation : échantillonnage stratosphérique possible
- Lithopanspermie artificielle : nouveau paradigme

### 4.4 Perspectives
- Level 2 sphérique, fragmentation, oxydation
- Couplage avec modèles atmosphériques [2]
- Validation expérimentale (campagnes de mesure)

---

## 5. Conclusion (~500 mots)

- Résumé des contributions
- Hiérarchie robuste comme résultat principal
- Appel à l'observation et à la discussion protection planétaire

---

## Figures (plan détaillé)

| Figure | Contenu | Taille |
|---|---|---|
| Fig. 1 | Schéma du framework (4 cases + flèches) | Pleine largeur |
| Fig. 2 | Heatmap Level 1 : S(q_peak, d) — 2 panneaux (organique, spores) | 1 colonne |
| Fig. 3 | Profils Level 2 : T(x,t) et χ(x,t) — 2 panneaux | 1 colonne |
| Fig. 4 | Comparaison Level 1 vs Level 2 : fronts d50(q_peak) | 1 colonne |
| Fig. 5 | Budget M_bio : histogramme par catégorie d'objet | 1 colonne |
| Fig. 6 | Sensibilité : seuils vs A/Ea (log-log) | 1 colonne |

## Tableaux

| Tableau | Contenu |
|---|---|
| Tab. 1 | Paramètres du modèle (matériaux, cinétiques, scénario) |
| Tab. 2 | Seuils de survie (Level 1 vs Level 2, par matériau) |
| Tab. 3 | Endpoints expérimentaux (validation) |

---

## Références supplémentaires à ajouter (au-delà de [1]–[19])

| Sujet | Références à chercher |
|---|---|
| Cinétiques matériaux réels | TGA polymères spatiaux (Kapton, époxy, composites) |
| Fragmentation | Revues re-entry break-up (ex. Klinkrad, Lips) |
| Oxydation | Modèles d'ablation oxydative |
| Mesures stratosphériques | Murphy et al. suivis, campagnes futures |

---

## Checklist de soumission

- [ ] Texte final relu (anglais, format Astrobiology)
- [ ] Figures 300 dpi, légendes complètes
- [ ] Tableaux formatés
- [ ] Références [1]–[N] vérifiées (pages, DOI)
- [ ] Supplementary : code disponible (GitHub reentry-bio)
- [ ] Lettre de motivation (cover letter)
- [ ] Suggestion de reviewers (3–5 noms du domaine)
