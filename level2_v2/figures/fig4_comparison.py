#!/usr/bin/env python3
# Phase 2C — Figure 4 : comparaison L1 (convolution) vs L2 (1-D Robin) — sorties réelles.
# Remplace level2_fipy/fig4_comparison.py (données FiPy codées en dur).
import sys, csv
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from thermal_1d_np import solve, VERSION
from level1_convolution import d50 as d50_L1
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).parent / 'outputs'
OUT.mkdir(exist_ok=True)

Q = np.linspace(100e3, 500e3, 13)
C1, C2 = '#0072B2', '#D55E00'

fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.5), sharey=True)
res = {}
for col, kin in enumerate(('wet', 'dry')):
    ax = axes[col]
    for mat, ls, mk in (('SS', '-', 'o'), ('Ti', '--', 's')):
        l1 = [d50_L1(q, mat, kin) for q in Q]
        l2 = [solve(q, mat, kin, L=0.06, nx=400, dt=0.1)['d50'] for q in Q]
        ax.plot(Q/1e3, [np.nan if v is None else v for v in l1], ls, color=C1,
                lw=1.3, label=f'L1 {mat}' if col == 0 else None)
        ax.plot(Q/1e3, [np.nan if v is None else v*1e3 for v in l2], mk, color=C2,
                ms=4, label=f'L2 {mat}' if col == 0 else None)
        res[f'{mat}_{kin}'] = {'q_kW': Q/1e3,
                               'L1': [np.nan if v is None else v for v in l1],
                               'L2': [np.nan if v is None else v*1e3 for v in l2]}
    if kin == 'dry':
        # sensibilité paramétrique : Ti avec dry_a (90 s / 20 °C) → plage 0–0,75 mm
        l2a = [solve(q, 'Ti', 'dry_a', L=0.06, nx=400, dt=0.1)['d50'] for q in Q]
        ax.plot(Q/1e3, [np.nan if v is None else v*1e3 for v in l2a], ':',
                color='#666666', lw=1.0, label='Ti, dry$_a$ (sens.)' if col == 1 else None)
        res['Ti_dry_a'] = {'q_kW': Q/1e3,
                           'L2': [np.nan if v is None else v*1e3 for v in l2a]}
    ax.set_xlabel('Peak incident flux $q_{inc}$ (kW/m²)')
    ax.set_title(f"({'ab'[col]}) {'Wet heat' if kin == 'wet' else 'Dry heat'}")
    ax.set_ylim(0, 30); ax.grid(alpha=0.3)
axes[0].set_ylabel('Survival front $d_{50}$ (mm)')
axes[0].legend(fontsize=7, loc='upper left')
plt.tight_layout()
plt.savefig(OUT / 'fig4_comparison.png', dpi=200, bbox_inches='tight')
with open(OUT / 'fig4_d50.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['q_kWm2', 'SS_wet_L1', 'SS_wet_L2', 'SS_dry_L1', 'SS_dry_L2',
                'Ti_wet_L1', 'Ti_wet_L2', 'Ti_dry_L1', 'Ti_dry_L2', 'Ti_dry_a_L2'])
    for j in range(len(Q)):
        w.writerow([Q[j]/1e3, res['SS_wet']['L1'][j], res['SS_wet']['L2'][j],
                    res['SS_dry']['L1'][j], res['SS_dry']['L2'][j],
                    res['Ti_wet']['L1'][j], res['Ti_wet']['L2'][j],
                    res['Ti_dry']['L1'][j], res['Ti_dry']['L2'][j],
                    res['Ti_dry_a']['L2'][j]])
print('fig4_comparison.png + fig4_d50.csv  (' + VERSION + ')')
