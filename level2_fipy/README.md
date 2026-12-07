# Level 2 — 1-D reactive transport (FiPy)

Extension spatialement résolue du modèle Niveau 1 :
- Conduction thermique 1-D transitoire (mur semi-infini, flux surfacique gaussien)
- Source réactive : pyrolyse Arrhenius (matière organique) et inactivation spores (D/z)
- Géométrie : sphère ou plan (à préciser)

## Usage (prévisionnel)

```bash
source ~/Documents/BLSS_Simulations/blss_env/bin/activate
python3 level2_fipy/heat_diffusion_1d.py --mat SS --n 200 --t_end 90
```

## Paramètres

| Paramètre | Symbole | Valeur | Source |
|---|---|---|---|
| q_peak | — | 100–500 kW/m² | hyp. modèle |
| τ | — | 30 s | [16] |
| α (SS) | — | 4.0e-6 m²/s | standard |
| k (SS) | — | 16.2 W/m/K | standard |
| ρcp (SS) | — | 4.0e6 J/m³/K | standard |
| Ea (pyrolyse) | — | 238 kJ/mol | [18] |
| A (pyrolyse) | — | 1e13 s⁻¹ | [18] |
| D121, z (spores) | — | 18 s, 10 °C | [19] |
