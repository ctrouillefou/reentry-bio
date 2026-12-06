# REENTRY-BIO — Modèle Niveau 1 (0-D, Arrhenius)

## Fichiers fournis

| Fichier | Description |
|---|---|
| `reentry_bio_level1_vm.py` | Modèle complet (paramétrable, documenté) |
| `setup_vm.sh` | Script d'installation pour VM Ubuntu 22.04 |
| `params_level1_v3.md` | Paramètres consolidés avec sources |
| `README_VM.md` | Ce fichier |

## Installation sur la VM

```bash
# 1. Transfère les fichiers sur la VM
scp -i ~/.ssh/k2000_vm reentry_bio_level1_vm.py setup_vm.sh olfa_mabrouk_pro@34.172.160.108:~/

# 2. Sur la VM, exécute le setup
bash setup_vm.sh

# 3. Active l'environnement
source ~/reentry-bio-env/bin/activate

# 4. Lance le modèle
python3 reentry_bio_level1_vm.py --mat SS --n 30 --out fig2
```

## Options du modèle

| Option | Valeurs | Défaut | Description |
|---|---|---|---|
| `--mat` | SS, Al, Ti | SS | Matériau de blindage |
| `--n` | entier | 30 | Résolution de la grille (n×n) |
| `--out` | chaîne | fig2 | Préfixe des fichiers de sortie |

## Exemples

```bash
# Inox (défaut), 30×30 points
python3 reentry_bio_level1_vm.py --mat SS --n 30 --out fig2

# Aluminium, 50×50 points (plus précis, plus long)
python3 reentry_bio_level1_vm.py --mat Al --n 50 --out fig2_al

# Titane, 20×20 points (rapide, test)
python3 reentry_bio_level1_vm.py --mat Ti --n 20 --out fig2_ti
```

## Sorties

| Fichier | Description |
|---|---|
| `fig2_SS.png` | Figure 2 (300 dpi) |
| `fig2_SS.npz` | Données brutes (q_grid, d_grid, S_org, S_spore, S_phoenix) |
| `fig2_SS_meta.json` | Métadonnées (paramètres, références, date) |

## Interprétation des résultats

- **S_organic ≈ 0** à d < 2 mm : cohérent avec « 90 % vaporisé » [1] et STONE 0 % [16]
- **S_organic ≈ 1** à d > 10 mm : cohérent avec ALH84001 ≤ 40 °C [10]
- **S_spore ≈ 0** à d < 10 mm : cohérent avec STONE (2 cm insuffisant) [16]
- **S_spore ≈ 1** à d > 15 mm : cohérent avec Mileikowsky ≥ 20 cm [9]

## Limites

- Modèle **illustratif** (ordre de grandeur), pas prédictif
- Pas de fragmentation (géométrie sphérique/plan unique)
- Pas d'oxydation (pyrolyse uniquement)
- Spores : D₁₂₁/z sont des valeurs « représentatives » (Setlow 2006)

## Références

- [1] Murphy et al. 2023, PNAS 120(43), e2313374120
- [2] Barker et al. 2026, Earth's Future 14(5), e2025EF007229
- [9] Mileikowsky et al. 2000, Icarus 145, 391–427
- [10] Nicholson et al. 2000, MMBR 64(3), 548–572
- [16] Horneck et al. 2010, MMBR 74(1), 121–156
- Antal & Várhegyi 1998, Ind. Eng. Chem. Res. 37(4), 1267–1275
- Setlow 2006, J. Appl. Microbiol. 101(3), 514–525
