# Plan de figures et données — publication complète
# REENTRY-BIO

## Figures

### Fig. 1 — Schéma du framework (pleine largeur)
- **Contenu** : 4 cases + flèches
  - Space-surveillance outputs (masse mᵢ, matériaux, corridors Tᵢ)
  - Biological fraction fᵢ (biofilms [4,5,16], virus [6,7], payloads [3,14])
  - Fate model Sᵢ(Tᵢ,χᵢ) (Éq. 1–2 : pyrolyse, blindage, fragmentation)
  - Deux sorties : ↓ downward (biocontamination [9,13]) et ↑ upward (aérosols [1,2])
- **Outil** : draw.io (gratuit, export PNG/PDF 300 dpi)
- **Statut** : à faire

### Fig. 2 — Heatmap Level 1 : S(q_peak, d) — 2 panneaux
- **Contenu** : (a) organique, (b) spores — SS, wet heat
- **Source** : `fig2_SS_wet.png` (n=60, 300 dpi)
- **Statut** : ✅ produit

### Fig. 3 — Profils Level 2 : T(x,t) et χ(x,t)
- **Contenu** : (a) profils de température, (b) profils de survie — SS, 300 kW/m²
- **Source** : `fig_reactive_1d.png` (à régénérer avec t = [30, 45, 60] s)
- **Statut** : à régénérer

### Fig. 4 — Comparaison Level 1 vs Level 2 : fronts d50(q_peak)
- **Contenu** : heatmap 0-D (fond) + front FiPy (points) — 2×2 (SS/Ti × organic/spores)
- **Source** : `fig_heatmap_l2.png` (run lourd nx=200 en cours)
- **Statut** : en attente du run VM

### Fig. 5 — Budget M_bio : histogramme par catégorie
- **Contenu** : M_bio(Δt) pour scénarios 2029 [2], par type d'objet (payloads, étages, débris)
- **Source** : à produire (script Python + données [2])
- **Statut** : à coder

### Fig. 6 — Sensibilité : seuils vs A/Ea
- **Contenu** : heatmap d50(A, Ea) — log-log
- **Source** : à produire (balayage Level 1)
- **Statut** : à coder

## Données à archiver (supplementary)

| Fichier | Contenu |
|---|---|
| `fig2_SS_wet.npz` | Grille Level 1 (q, d, S_org, S_spore) |
| `fig_heatmap_l2.npz` | Grille Level 2 (q, d50_fipy, S_0d) |
| `params_level1_v3.md` | Paramètres consolidés avec sources |
| `level1/reentry_bio_level1.py` | Code Level 1 |
| `level2_fipy/reactive_transport_1d.py` | Code Level 2 |
| `level2_fipy/heatmap_level2.py` | Code balayage |

## Tableaux

### Tab. 1 — Paramètres du modèle
- Matériaux (SS, Ti, Al) : α, k, ρcp
- Cinétiques : Ea, A (pyrolyse), D/z (spores)
- Scénario : q_peak, τ, ε, T0

### Tab. 2 — Seuils de survie (Level 1 vs Level 2)
- Organique : 2–4 mm (0-D) vs 6–12 mm (FiPy)
- Spores : 6–18 mm (0-D) vs 17–19 mm (FiPy)
- Par matériau : SS, Ti

### Tab. 3 — Endpoints expérimentaux (validation)
- Fusée-sonde : 1,2 km/s, 145 °C, 1–4 % [16]
- STONE : 7,7 km/s, 0 % à 2 cm [16]
- Columbia : C. elegans, 61,2 km [16]
- ALH84001 : ≤ 40 °C [10]
