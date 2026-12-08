#!/usr/bin/env python3
# Phase 2C — Figure 7 (nouvelle, demandée par la revue) : distribution des
# dommages thermiques. QUATRE grandeurs distinctes et séparées :
#   (a) T_max(d)   (b) dose cinétique F(d) = ∫k(T)dt   (c) survie S(d)
#   (d) front d50(q) par matériau/régime.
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

r_ss = solve(3e5, 'SS', 'wet', L=0.06, nx=800, dt=0.05)
r_ti = solve(3e5, 'Ti', 'wet', L=0.06, nx=800, dt=0.05)

fig, axes = plt.subplots(2, 2, figsize=(8.6, 6.6))
ax = axes[0, 0]
ax.plot(r_ss['x']*1e3, r_ss['Tmax'], color='#0072B2', label='SS')
ax.plot(r_ti['x']*1e3, r_ti['Tmax'], color='#D55E00', label='Ti')
ax.axhline(373.15, color='k', ls=':', lw=0.8, label='100 °C')
ax.set_xlim(0, 25); ax.set_xlabel('Depth (mm)'); ax.set_ylabel('$T_{max}$ (K)')
ax.set_title('(a) Peak temperature $T_{max}(d)$'); ax.legend(fontsize=7)
ax.grid(alpha=0.3)

ax = axes[0, 1]
for r, c, lab in ((r_ss, '#0072B2', 'SS'), (r_ti, '#D55E00', 'Ti')):
    ax.semilogy(r['x']*1e3, r['F'], color=c, label=lab)
ax.axhline(np.log(2), color='k', ls='--', lw=0.8, label='$F$ = ln 2  ($S$ = 0.5)')
ax.set_xlim(0, 25); ax.set_ylim(1e-9, 1e3)
ax.set_xlabel('Depth (mm)'); ax.set_ylabel('$F = \\ln(10)\\int dt/D(T)$')
ax.set_title('(b) Integrated thermal dose (spores)'); ax.legend(fontsize=7)
ax.grid(alpha=0.3)

ax = axes[1, 0]
for r, c, lab in ((r_ss, '#0072B2', 'SS'), (r_ti, '#D55E00', 'Ti')):
    ax.plot(r['x']*1e3, r['chi'], color=c, label=lab)
    if r['d50'] is not None:
        ax.axvline(r['d50']*1e3, color=c, ls=':', lw=1.0)
ax.axhline(0.5, color='k', ls='--', lw=0.8, label='$S$ = 0.5')
ax.set_xlim(0, 25); ax.set_ylim(0, 1.02)
ax.set_xlabel('Depth (mm)'); ax.set_ylabel('Surviving fraction $S$')
ax.set_title('(c) Survival profile $S(d)$'); ax.legend(fontsize=7)
ax.grid(alpha=0.3)

ax = axes[1, 1]
Q5 = np.linspace(100e3, 500e3, 5)
for mat, mk, colr in (('SS', 'o', '#0072B2'), ('Ti', 's', '#D55E00')):
    for kin, ls in (('wet', '-'), ('dry', '--')):
        v = [solve(q, mat, kin, L=0.06, nx=400, dt=0.1)['d50'] for q in Q5]
        ax.plot(Q5/1e3, [np.nan if d is None else d*1e3 for d in v], ls, marker=mk,
                color=colr, ms=4, lw=1.0,
                label=f'{mat} {kin}' if (mat, kin) == ('SS', 'wet') or kin == 'dry' or (mat, kin) == ('Ti', 'wet') else None)
ax.set_xlabel('Peak incident flux (kW/m²)'); ax.set_ylabel('$d_{50}$ (mm)')
ax.set_title('(d) Survival front $d_{50}(q_{inc})$'); ax.legend(fontsize=6.5)
ax.set_ylim(0, 26); ax.grid(alpha=0.3)
plt.tight_layout()
plt.savefig(OUT / 'fig7_damage.png', dpi=200, bbox_inches='tight')
np.savez(OUT / 'fig7_data.npz', x_ss=r_ss['x'], Tmax_ss=r_ss['Tmax'], F_ss=r_ss['F'],
         chi_ss=r_ss['chi'], d50_ss=r_ss['d50'], x_ti=r_ti['x'],
         Tmax_ti=r_ti['Tmax'], F_ti=r_ti['F'], chi_ti=r_ti['chi'],
         d50_ti=r_ti['d50'], Q5=Q5)
print('fig7_damage.png + fig7_data.npz  (' + VERSION + ')')
