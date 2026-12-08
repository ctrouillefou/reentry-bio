#!/usr/bin/env python3
# Phase 2C — Figure 3 : profils T(x,t) et χ(x) (sorties réelles L2, SS humide q=300).
import sys
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from thermal_1d_np import solve, VERSION
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).parent / 'outputs'
OUT.mkdir(exist_ok=True)

r = solve(3e5, 'SS', 'wet', L=0.06, nx=800, dt=0.05, snap_times=(30, 45, 90))

fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.5))
ax = axes[0]
for t, c in ((30, '#0072B2'), (45, '#D55E00'), (90, '#009E73')):
    ax.plot(r['x']*1e3, r['snaps'][float(t)], color=c, lw=1.2, label=f't = {t} s')
ax.axhline(373.15, color='k', ls=':', lw=0.8, label='100 °C')
ax.set_xlim(0, 25); ax.set_ylim(290, 460)
ax.set_xlabel('Depth $x$ (mm)'); ax.set_ylabel('$T$ (K)')
ax.set_title('(a) Temperature profiles (SS, $q_{inc}$ = 300 kW/m²)')
ax.legend(fontsize=7); ax.grid(alpha=0.3)

ax = axes[1]
ax.semilogy(r['x']*1e3, r['chi'], color='#0072B2', lw=1.2,
            label='$S(x)$ at $t$ = 90 s')
ax.axhline(0.5, color='k', ls='--', lw=0.8, label='$S$ = 0.5')
d50 = r['d50']
if d50 is not None:
    ax.axvline(d50*1e3, color='#D55E00', ls=':', lw=1.0,
               label=f'$d_{{50}}$ = {d50*1e3:.1f} mm')
ax.set_xlim(0, 25); ax.set_ylim(1e-12, 1.5)
ax.set_xlabel('Depth $x$ (mm)'); ax.set_ylabel('Surviving fraction $S$')
ax.set_title('(b) Survival profile (wet spores, SS)')
ax.legend(fontsize=7); ax.grid(alpha=0.3)
plt.tight_layout()
plt.savefig(OUT / 'fig3_profiles.png', dpi=200, bbox_inches='tight')
np.savez(OUT / 'fig3_data.npz', x=r['x'], snaps30=r['snaps'][30.0],
         snaps45=r['snaps'][45.0], snaps90=r['snaps'][90.0], chi=r['chi'],
         d50=d50)
print('fig3_profiles.png + fig3_data.npz  (' + VERSION + ')')
