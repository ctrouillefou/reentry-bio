# ⚠️ SUPERSÉDÉ (2026-12-08) — voir thermal_conventions_v2.md (v2.1)
# Les cinétiques D/z attribuées à Setlow 2006 et le couple (238 kJ/mol ; 10¹³ s⁻¹)
# attribué à Antal & Várhegyi 1998 y sont corrigés (sources vérifiées : Nicholson 2000,
# Antal 1998 Table 1).
# params_level1.md — PARAMÈTRES CONSOLIDÉS DU MODÈLE NIVEAU 1 (0-D, Arrhenius) — v3.1
# Statut : valeurs vérifiées dans les PDF sources (session 2026-12-06)

Modèle : dχ/dt = −A·exp(−Ea/(R·T(t)))·χ ; S = χ(t_fin) = exp(−∫k(t)dt)
T_int(t) = T0 + (T_surf(t) − T0) · exp(−d/δ) · min(1, t/τ_diff) · cool(t)
δ = √(α·τ) ; τ_diff = d²/(π²·α) ; cool(t) = exp(−(t−T_peak)/τ_cool) pour t > T_peak

## 1. Constantes
| Symbole | Valeur | Unité | Source |
|---|---|---|---|
| R | 8,314 | J/mol/K | — |
| σ | 5,67×10⁻⁸ | W/m²/K⁴ | — |
| ε | 0,8 | — | hyp. modèle |
| T0 | 293,15 | K | — |

## 2. Scénario thermique de rentrée
| Paramètre | Symbole | Valeur | Source | Statut |
|---|---|---|---|---|
| Flux thermique de pic | q_peak | 100–500 (balayage) | kW/m² | hyp. modèle |
| T_surface (équilibre radiatif) | T_surf | (q/(εσ))^(1/4) ; 1220 K (100 kW/m²) → 1820 K (500 kW/m²) | dérivé | calcul |
| Durée de chauffage | τ | 30 (plage 10–60) | s | [16] « few s to ~1 min » |
| Forme du pic | — | gaussien | — | hyp. modèle |
| Altitude d'ablation | — | 40–70 km | [1] | mesure |
| Vitesse d'entrée | — | 7,7 km/s (orbitale) ; 1,2 km/s (fusée-sonde) | [16] | mesure |
| Fraction vaporisée | — | jusqu'à 90 % | [1] | mesure |
| Empreinte de dépôt | — | ~300 km ; qq centaines d'événements/an ; jusqu'à plusieurs t/événement | [1] | mesure |

## 3. Blindage
| Paramètre | Symbole | Valeur | Source | Statut |
|---|---|---|---|---|
| Diffusivité Al / Ti / inox | α | 7,0×10⁻⁵ / 9,0×10⁻⁶ / 4,0×10⁻⁶ | m²/s | α = k/(ρcp) cohérent |
| Conductivité Al / Ti / inox | k | 167 / 21,9 / 16,2 | W/m/K | standard |
| ρ·cp Al / Ti / inox | — | 2,4×10⁶ / 2,4×10⁶ / 4,0×10⁶ | J/m³/K | standard |
| Profondeur de pénétration (τ=30 s) | δ | Al 54 mm ; Ti 16 mm ; inox 11 mm | calcul | dérivé |
| Épaisseur | d | 0–20 mm (balayage, inox) | — | hyp. modèle |
| Modèle d'atténuation | — | T_int = T0 + (T_surf − T0)·exp(−d/δ)·min(1,t/τ_diff)·cool(t) | — | hyp. (ordre de grandeur) |
| Limitation par capacité thermique | T_max | T0 + Q_pic/(ρ·cp·d) | — | hyp. (conservative) |

## 4. Cinétique — pyrolyse de la matière organique (Éq. 2)
| Paramètre | Symbole | Valeur | Source | Statut |
|---|---|---|---|---|
| Énergie d'activation | Ea | 2,38×10⁵ J/mol (238 kJ/mol) | Antal & Várhegyi 1998, doi:10.1021/ie970144v | article |
| Facteur pré-exponentiel | A | 1×10¹³ s⁻¹ (défaut conservateur ; plage 10¹³–10¹⁷) | idem | article |

## 5. Cinétique — inactivation de spores (organismes viables)
| Paramètre | Symbole | Valeur | Source | Statut |
|---|---|---|---|---|
| D₁₂₁ (humide) | D₁₂₁ | 0,1–0,5 min (défaut 0,3 min = 18 s) | Setlow 2006, doi:10.1111/j.1365-2672.2005.02736.x | article |
| z (humide) | z | 10 °C | idem | article |
| D₁₆₀ (sec) / z (sec) | — | 1–2 min / 20 °C | idem | article |
| Ea équivalente | Ea_viab | ≈ 3,0×10⁵ J/mol | dérivé D/z | calcul |
| A équivalent | A_viab | ≈ 3,3×10³⁸ s⁻¹ (non interprétable — présenter en D/z dans le papier) | dérivé D/z | calcul |

## 6. Critères de viabilité
| Critère | Valeur | Source | Statut |
|---|---|---|---|
| T max de survie | ≤ 100 °C | [9] | mesure |
| Dommage (début) | 60–100 °C selon durée/hydratation | [9] | mesure |
| Intérieur météorite | ≤ 40 °C | [10] | mesure |
| Pression de choc acceptable | ~1 GPa (32 GPa → ~10⁻⁴) | [10] | mesure |
| Blindage efficace (éjecta) | ≥ 20 cm → T < 100 °C dans ≥ 50 % du volume | [9] | simulation préliminaire |
| Blindage insuffisant | 2 cm de roche (STONE) → survie 0 | [16] | mesure |

## 7. Endpoints expérimentaux de survie (calibration de S)
| Cas | Conditions | Survie | Source |
|---|---|---|---|
| Fusée-sonde | 1,2 km/s ; T ≈ 145 °C | 1–4 % des spores (sauf face frontale) | [16] |
| STONE (Foton) | 7,7 km/s ; croûte de fusion | 0 (spores, lichen, cyanobactéries) | [16] |
| Columbia (rupture 61,2 km) | — | C. elegans survit | [16] |
| Choc hypervitesse | 32 GPa | ~10⁻⁴ spores B. subtilis | [10] |
| Chaleur sèche vs humide | — | spores ~1000× plus résistantes à sec | [10] |

## 8. Budget (Éq. 1)
| Paramètre | Valeur | Source | Statut |
|---|---|---|---|
| Masse de rentrée 2029 (projetée) | > 11 Gg/an | [2] | mesure |
| Al₂O₃ de rentrée 2029 | 1,8 Gg | [2] | mesure |
| BC d'ablation | 41 / 29 g·kg⁻¹ (payloads / étages) | [2, via Beck 2019] | mesure |
| NOx thermique | 40 % de la masse rentrante (hyp. modèle) | [2] | hyp. modèle |
| Fraction vaporisée | ~90 % | [1] | mesure |
| m_i (masse/objet) | jusqu'à plusieurs t par événement | [1] | mesure |
| f_i (charge biologique) | 10⁴–10⁹ CFU/m² | [4] | mesure |
| Masse payload incubateur | 1,2 kg total, 2U | [3] | mesure |

## 9. Reste ouvert
- Conversion CFU/m² → masse surfacique (f_i) — optionnel au 1ᵉʳ tour
- Masse organique exacte du payload [3]
- D/z : valeurs « représentatives » (à figer sur une souche précise)
- q_peak : dérivable de T_surf via équilibre radiatif, mais c'est une hyp. modèle
