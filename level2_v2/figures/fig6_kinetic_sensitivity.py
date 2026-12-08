#!/usr/bin/env python3
# Phase 2C — Figure 6 (remplacée) : sensibilité cinétique des SPORES (D_ref × z).
# L'ancienne sensibilité pyrolyse A/Ea n'a plus de contenu dans le modèle
# corrigé (pyrolyse non limitante : d50 = 0 sur toute la grille).
# Utilise le Level 1 (convolution) : accord L1/L2 ≤ 3 % (validé), ~100× plus rapide.
import sys, csv
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from level1_convolution import d50_dz, VERSION
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).parent / 'outputs'
OUT.mkdir(exist_ok=True)

D_refs = np.geomspace(6, 60, 15)     # s
zs = np.linspace(6, 16, 11)          # °C
D50 = np.zeros((len(zs), len(D_refs)))
for i, z in enumerate(zs):
    for j, D in enumerate(D_refs):
        v = d50_dz(3e5, 'SS', D, z, dmax=0.10)
        D50[i, j] = np.nan if v is None else v
    print(f"z = {z:.0f} °C : d50 = "
          + " – ".join(f"{v:.1f}" if not np.isnan(v) else ">100"
                       for v in D50[i, ::2]))

fig, ax = plt.subplots(figsize=(5.8, 4.4))
im = ax.pcolormesh(D_refs, zs, D50, cmap='viridis', shading='nearest')
cs = ax.contour(D_refs, zs, D50, levels=[2, 4, 6, 10, 15, 25], colors='w',
                linewidths=0.7)
ax.clabel(cs, fmt='%d mm', fontsize=7)
ax.plot(18.0, 10.0, 'r*', ms=13, label='Nominal [10]:\n$D_{121}$=18 s, $z$=10 °C')
ax.set_xscale('log')
ax.set_xlabel('$D_{ref}$ (s) at $T_{ref}$ = 121 °C (wet heat)')
ax.set_ylabel('$z$ (°C)')
ax.set_title('Sensitivity of spore survival depth to reference\n'
             'decimal-reduction time and temperature sensitivity\n'
             '(wet heat, $T_{ref}$ = 121 °C; SS, $q_{inc}$ = 300 kW/m²,\n'
             'ε = 0.8; Level 1 convolution; $D_{ref}$ and $z$ varied\n'
             'independently)')
ax.legend(fontsize=7, loc='lower left')
fig.colorbar(im, label='$d_{50}$ (mm)')
plt.tight_layout()
plt.savefig(OUT / 'fig6_kinetic_sensitivity.png', dpi=200, bbox_inches='tight')
with open(OUT / 'fig6_d50.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['D_ref_s'] + list(D_refs))
    for i, z in enumerate(zs):
        w.writerow([z] + list(D50[i]))
print('fig6_kinetic_sensitivity.png + fig6_d50.csv  (' + VERSION + ')')
print(f"Plage d50 : {np.nanmin(D50):.1f} – {np.nanmax(D50):.1f} mm "
      f"({np.isnan(D50).sum()} cas > 100 mm sur {D50.size})")
