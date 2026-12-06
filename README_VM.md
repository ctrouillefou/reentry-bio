# REENTRY-BIO — Notes VM (exécution du modèle Niveau 1)

> Document de travail interne. Les identifiants et adresses sont volontairement
> génériques : remplacez `<USER>` et `<VM_IP>` par vos propres valeurs.

## Fichiers

| Fichier | Description |
|---|---|
| `level1/reentry_bio_level1.py` | Modèle complet (paramétrable, documenté) |
| `setup_vm.sh` | Script d'installation pour VM Ubuntu 22.04 |
| `params_level1_v3.md` | Paramètres consolidés avec sources |

## Installation sur la VM

```bash
# 1. Transférer les fichiers sur la VM
scp -i ~/.ssh/<KEY> level1/reentry_bio_level1.py setup_vm.sh <USER>@<VM_IP>:~/

# 2. Sur la VM, exécuter le setup
bash setup_vm.sh

# 3. Activer l'environnement
source ~/reentry-bio-env/bin/activate

# 4. Lancer le modèle
python3 reentry_bio_level1.py --mat SS --spore wet --n 60 --out fig2
```

## Options du modèle

| Option | Valeurs | Défaut | Description |
|---|---|---|---|
| `--mat` | SS, Al, Ti | SS | Matériau de blindage |
| `--spore` | wet, dry | wet | Cinétique spores (humide = conservateur) |
| `--n` | entier | 30 | Résolution de la grille (n×n) |
| `--out` | chaîne | fig2 | Préfixe des fichiers de sortie |

## Exemples

```bash
# Inox, spores humides, 60×60 (figure du papier)
python3 reentry_bio_level1.py --mat SS --spore wet --n 60 --out fig2

# Titane, spores sèches, 60×60
python3 reentry_bio_level1.py --mat Ti --spore dry --n 60 --out fig2
```

## Sorties

| Fichier | Description |
|---|---|
| `fig2_<mat>_<spore>.png` | Figure 2 — 2 panneaux (300 dpi) |
| `fig2_<mat>_<spore>.npz` | Données brutes (q_grid, d_grid, S_org, S_spore, S_phoenix) |
| `fig2_<mat>_<spore>_meta.json` | Métadonnées (paramètres, références, date) |

## Ordres de grandeur des résultats (seuils S = 0.5)

- Matière organique : ~2–4 mm de blindage (inox), cohérent avec la fraction
  vaporisée de ~90 % [1] et l'absence de survie STONE [16].
- Spores viables : ~8–12 mm (sec) à ~12–18 mm (humide) en inox ; le titane
  (plus diffusif) exige ~4–5 mm de plus.

## Limites

- Modèle **illustratif** (ordre de grandeur), pas prédictif ; conservatif par
  construction (borne adiabatique + atténuation appliquées indépendamment).
- Pas de fragmentation, pas d'oxydation (pyrolyse uniquement).
- Spores : D₁₂₁/z sont des valeurs représentatives [19].

## Références

- [1] Murphy et al. 2023, PNAS 120(43), e2313374120
- [2] Barker et al. 2026, Earth's Future 14(5), e2025EF007229
- [9] Mileikowsky et al. 2000, Icarus 145, 391–427
- [10] Nicholson et al. 2000, MMBR 64(3), 548–572
- [16] Horneck et al. 2010, MMBR 74(1), 121–156
- [18] Antal & Várhegyi 1998, Ind. Eng. Chem. Res. 37(4), 1267–1275
- [19] Setlow 2006, J. Appl. Microbiol. 101(3), 514–525
