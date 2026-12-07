#!/usr/bin/env python3
# ============================================================================
# heatmap_level2.py — Balayage (q_peak, matériau) FiPy + comparaison 0-D
# REENTRY-BIO Level 2 — heatmap comparable à la Figure 2 du papier
# Usage : python3 heatmap_level2.py [--nx 60] [--n_q 8] [--out fig_heatmap]
# ============================================================================

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import argparse, time, json, sys

sys.path.insert(0, str(Path(__file__).parent))
from reactive_transport_1d import (run_reactive, MATERIALS, R_GAS, SIGMA, EPS,
                                    T0, TAU, T_PEAK, SIGMA_T, heat_flux,
                                    T_surface, EA_PYRO, A_PYRO, EA_VIAB, A_VIAB)

# ----------------------------------------------------------------------------
# Modèle 0-D (pour seuils de comparaison) — repris du Niveau 1
# ----------------------------------------------------------------------------
def T_interior_0d(t, x, q_peak, mat):
    if x <= 0:
        return T_surface(t, q_peak)
    alpha  = MATERIALS[mat]['alpha']
    rho_cp = MATERIALS[mat]['rho_cp']
    delta    = np.sqrt(alpha * TAU)
    tau_diff = x**2 / (np.pi**2 * alpha)
    tau_cool = x**2 / (4 * alpha)
    T_surf = T_surface(t, q_peak)
    atten  = np.exp(-x / delta)
    fill   = min(1.0, t / tau_diff)
    cool   = np.exp(-(t - T_PEAK) / tau_cool) if t > T_PEAK else 1.0
    T_int  = T0 + (T_surf - T0) * atten * fill * cool
    Q_pic  = q_peak * TAU * 0.5
    return min(T_int, T0 + Q_pic / (rho_cp * x))

def survival_0d(q_peak, d, mat, kinetics='pyrolysis', n_time=200):
    Ea, A = (EA_PYRO, A_PYRO) if kinetics == 'pyrolysis' else (EA_VIAB, A_VIAB)
    t_eval = np.linspace(0, 3*TAU, n_time)
    T_int  = np.array([T_interior_0d(t, d, q_peak, mat) for t in t_eval])
    k_t    = A * np.exp(-Ea / (R_GAS * T_int))
    return float(np.exp(-np.trapezoid(k_t, t_eval)))

# ----------------------------------------------------------------------------
# Seuil FiPy : profondeur où χ > 0.5 à t_end (fraction volumique survivante)
# ----------------------------------------------------------------------------
def survival_fipy(q_peak, L, mat, kinetics, nx, t_end, dt):
    """Retourne la fraction du volume avec χ > 0.5 (≈ S du budget Eq. 1)."""
    x, times, T_hist, chi_hist = run_reactive(q_peak, mat, L, nx, t_end, dt,
                                              kinetics)
    chi_end = chi_hist[-1]
    return float((chi_end > 0.5).mean()), x, chi_end

# ----------------------------------------------------------------------------
# Balayage
# ----------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser()
    p.add_argument('--nx',   type=int, default=60)
    p.add_argument('--n_q',  type=int, default=8)
    p.add_argument('--n_d',  type=int, default=12)   # profondeurs pour le 0-D
    p.add_argument('--t_end',type=float, default=60.0)
    p.add_argument('--dt',   type=float, default=0.4)
    p.add_argument('--out',  default='fig_heatmap_l2')
    args = p.parse_args()

    q_grid  = np.linspace(1e5, 5e5, args.n_q)     # 100–500 kW/m²
    L       = 0.02                                 # 20 mm
    d_grid  = np.linspace(0.5e-3, L, args.n_d)     # pour le 0-D

    mats     = ['SS', 'Ti']
    kinetics = ['pyrolysis', 'spores']

    results = {}
    t0 = time.time()
    for mat in mats:
        for kin in kinetics:
            print(f"--- {mat} / {kin} ---")
            # FiPy : fraction volumique survivante
            S_fipy = np.zeros(args.n_q)
            for j, q in enumerate(q_grid):
                S_fipy[j], _, _ = survival_fipy(q, L, mat, kin,
                                                args.nx, args.t_end, args.dt)
                print(f"  q={q/1e3:5.0f} kW/m²  S_fipy={S_fipy[j]:.3f}")
            # 0-D : profondeur de seuil d50 puis fraction équivalente
            S_0d = np.zeros((args.n_d, args.n_q))
            for i, d in enumerate(d_grid):
                for j, q in enumerate(q_grid):
                    S_0d[i, j] = survival_0d(q, d, mat, kin)
            results[(mat, kin)] = {'S_fipy': S_fipy, 'S_0d': S_0d}
    print(f"Temps total : {time.time()-t0:.0f} s")

    # ------------------------------------------------------------------
    # Figure : 2 matériaux × 2 cinétiques = 4 panneaux
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True)
    for row, mat in enumerate(mats):
        for col, kin in enumerate(kinetics):
            ax = axes[row, col]
            S_0d = results[(mat, kin)]['S_0d']
            im = ax.pcolormesh(q_grid/1e3, d_grid*1e3, S_0d,
                               cmap='viridis', vmin=0, vmax=1, shading='nearest')
            ax.contour(q_grid/1e3, d_grid*1e3, S_0d,
                       levels=[0.5], colors='w', linewidths=1.2)
            # Marqueurs FiPy : fraction volumique > 0.5 → seuil approximatif
            S_fipy = results[(mat, kin)]['S_fipy']
            # FiPy donne une fraction volumique ; on la convertit en profondeur
            # équivalente : d_eq = L × (1 − S_fipy) (front de survie)
            d_eq = L * (1 - S_fipy) * 1e3
            ax.plot(q_grid/1e3, d_eq, 'rs--', ms=4, lw=1.2,
                    label='FiPy front (1−S_vol)')
            ax.set_title(f'{mat} — {"organic" if kin=="pyrolysis" else "spores"}',
                         fontsize=10)
            ax.legend(fontsize=7, loc='lower right')
            fig.colorbar(im, ax=ax, label='$S$')
            if row == 1: ax.set_xlabel('$q_{peak}$ (kW/m²)')
            if col == 0: ax.set_ylabel('$d$ (mm)')
    fig.suptitle('Level 2 (FiPy) vs Level 1 (0-D) — survival thresholds', y=0.995)
    plt.tight_layout()
    out = f'{args.out}.png'
    plt.savefig(out, dpi=300, bbox_inches='tight')
    print(f"Figure : {out}")

    # Sauvegarde
    np.savez(f'{args.out}.npz', q_grid=q_grid, d_grid=d_grid,
             **{f'{m}_{k}_fipy': results[(m,k)]['S_fipy'] for m in mats for k in kinetics},
             **{f'{m}_{k}_0d':  results[(m,k)]['S_0d']  for m in mats for k in kinetics})
    with open(f'{args.out}_meta.json', 'w') as f:
        json.dump({'model': 'Level2 FiPy vs Level1 0-D', 'nx': args.nx,
                   't_end': args.t_end, 'dt': args.dt,
                   'q_range_kWm2': [100, 500], 'L_mm': 20,
                   'date': time.strftime('%Y-%m-%d %H:%M:%S')}, f, indent=2)
    print(f"Données : {args.out}.npz / _meta.json")

if __name__ == '__main__':
    main()
