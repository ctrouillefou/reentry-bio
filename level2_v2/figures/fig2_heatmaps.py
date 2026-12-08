#!/usr/bin/env python3
# Phase 2C — Figure 2 : heatmaps S(q_inc, d) du modèle corrigé (sorties réelles L2).
# La cellulose (S≈1 partout dans le domaine exploré) est signalée en légende.
import sys, csv
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from thermal_1d_np import solve, VERSION
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).parent / 'outputs'
OUT.mkdir(exist_ok=True)

Q = np.linspace(100e3, 500e3, 9)
D_MM = np.linspace(0, 25, 101)
KIN_LABEL = {'wet': 'Wet heat (D$_{121}$=18 s, z=10 °C)',
             'dry': 'Dry heat (D$_{160}$=300 s, z=18 °C)'}

fig, axes = plt.subplots(2, 2, figsize=(8.6, 7.2), sharex=True, sharey=True)
data = {}
for row, mat in enumerate(('SS', 'Ti')):
    for col, kin in enumerate(('wet', 'dry')):
        S = np.zeros((len(D_MM), len(Q)))
        d50s = []
        for j, q in enumerate(Q):
            r = solve(q, mat, kin, L=0.06, nx=400, dt=0.1)
            S[:, j] = np.interp(D_MM * 1e-3, r['x'], r['chi'])
            d50s.append(r['d50'])
        ax = axes[row, col]
        im = ax.pcolormesh(Q/1e3, D_MM, S, cmap='viridis', vmin=0, vmax=1,
                           shading='nearest')
        ax.contour(Q/1e3, D_MM, S, levels=[0.5], colors='k', linewidths=0.4)
        ax.plot(Q/1e3, [np.nan if d is None else d*1e3 for d in d50s], 'w--',
                lw=1.3, label='$d_{50}$ ($S$ = 0.5)')
        ax.set_title(f"{mat} — {KIN_LABEL[kin]}", fontsize=9)
        ax.legend(fontsize=6, loc='lower right')
        ax.set_ylim(0, 25)
        fig.colorbar(im, ax=ax, label='$S$')
        data[f'{mat}_{kin}'] = {'q_kW': Q/1e3, 'd_mm': D_MM, 'S': S,
                                'd50_mm': [np.nan if d is None else d*1e3 for d in d50s]}
for col in range(2):
    axes[1, col].set_xlabel('Peak incident flux $q_{inc}$ (kW/m²)')
for row in range(2):
    axes[row, 0].set_ylabel(f'{("SS", "Ti")[row]} — shielding depth (mm)')
fig.suptitle('Level 2 (corrected) — spore survival $S(q_{inc}, d)$, '
             '$\\varepsilon$ = 0.8, $L$ = 60 mm\n'
             '(cellulose proxy: $S \\approx 1$ over the whole grid — pyrolysis not '
             'limiting; not plotted)', fontsize=9.5, y=0.995)
plt.tight_layout()
plt.savefig(OUT / 'fig2_heatmaps.png', dpi=200, bbox_inches='tight')

np.savez(OUT / 'fig2_data.npz',
         **{f'{k}_{kk}': vv for k, v in data.items() for kk, vv in v.items()})
with open(OUT / 'fig2_d50.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['q_kWm2', 'SS_wet', 'SS_dry', 'Ti_wet', 'Ti_dry'])
    for j in range(len(Q)):
        w.writerow([Q[j]/1e3] + [data[f'{m}_{k}']['d50_mm'][j]
                                 for m, k in (('SS', 'wet'), ('SS', 'dry'),
                                              ('Ti', 'wet'), ('Ti', 'dry'))])
print('fig2_heatmaps.png + fig2_data.npz + fig2_d50.csv  (' + VERSION + ')')
