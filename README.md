# REENTRY-BIO — Organic and biological material carried by re-entering space objects

Companion code for the Summary Paper submitted to **URSI AT-RASC 2027**
(Gran Canaria, 23–28 May 2027), session FGH « Observation and Characterization
of Space Objects and their Atmospheric and Geospace Impacts ».

**Author :** C. M. Trouillefou — Lycée Français Blaise Pascal, Lubumbashi, DRC

---

## Scientific context

Re-entering space objects inject metallic ablation products into the
stratosphere [1,2], but their **organic and biological fraction** (surface
biofilms [4,5,16], viruses [6–8,15], biological payloads [3,14]) remains
unquantified. This repository provides the modelling code behind Section 4 of
the paper :

- **Level 1 (0-D, this repo)** : first-order Arrhenius degradation (Eq. 2)
  integrated along a conservative quasi-steady thermal history, producing
  survivability maps S(q_peak, d) for organic matter and for viable spores.
- **Level 2 (1-D, FiPy)** : spatially resolved reactive-transport extension —
  under development.

## Key result (Level 1)

| Material | Organic matter (S > 0.5) | Viable spores (S > 0.5) |
|---|---|---|
| Stainless steel | ~2–4 mm shielding | ~8–12 mm (dry) to ~12–18 mm (wet) |
| Titanium | ~2–4 mm shielding | ~13.6 mm (dry) ; > 20 mm (wet) |

The hierarchy (organic matter ≪ viable spores, factor ~3–5) is robust to the
kinetic-parameter uncertainty because survival is a near-step function of peak
temperature.

## Installation

```bash
python3 -m venv venv && source venv/bin/activate
pip install numpy scipy matplotlib
```

## Usage

```bash
# Heatmap 60×60, stainless steel, wet-heat spore kinetics (conservative)
python3 level1/reentry_bio_level1.py --mat SS --spore wet --n 60 --out fig2

# Options : --mat {SS,Ti,Al}   --spore {wet,dry}   --n <grid>   --out <prefix>
```

Outputs : `fig2_<mat>_<spore>.png` (300 dpi), `.npz` (raw grids), `_meta.json`
(parameters + references).

## Repository layout

```
reentry-bio/
├── README.md                  ← this file
├── params_level1_v3.md        ← all parameters with sources
├── section4_final.md          ← Section 4 of the paper (text + Fig. 2 caption)
├── setup_vm.sh                ← VM provisioning script (Ubuntu 22.04)
├── level1/
│   ├── reentry_bio_level1.py  ← Level-1 model (0-D, Arrhenius)
│   └── outputs/               ← fig2_{SS,Ti}_{wet,dry}.{png,npz,json}
├── level2_fipy/               ← Level-2 model (1-D, FiPy) — placeholder
└── paper/                     ← Summary Paper (.docx / PDF)
```

## Limitations

Order-of-magnitude, illustrative model. Conservative by construction (adiabatic
energy cap + penetration attenuation applied independently). No fragmentation,
no oxidative chemistry. Spore D/z parameters are representative values [19].

## References

- [1] Murphy et al. 2023, PNAS 120(43), e2313374120
- [2] Barker et al. 2026, Earth's Future 14(5), e2025EF007229
- [9] Mileikowsky et al. 2000, Icarus 145, 391–427
- [10] Nicholson et al. 2000, MMBR 64(3), 548–572
- [16] Horneck et al. 2010, MMBR 74(1), 121–156
- [18] Antal & Várhegyi 1998, Ind. Eng. Chem. Res. 37(4), 1267–1275
- [19] Setlow 2006, J. Appl. Microbiol. 101(3), 514–525

(Full reference list : see the Summary Paper.)

## Licence

GPL-v3 (see `LICENSE`).
