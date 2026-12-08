#!/usr/bin/env python3
# ============================================================================
# REENTRY-BIO — Level 2 — Conduction 1-D (FiPy), BC Robin grise
# Convention verrouillée : thermal_conventions_v2.md (v2.1, 2026-12-08).
# BC Robin implémentée par terme source implicite sur la cellule 0 + Picard
# (cohérente avec thermal_1d_np.py à O(dx) près sur le flux de surface).
# BC droite : adiabatique (flux nul par défaut dans FiPy).
# Cinétiques : pyrolyse Arrhenius ; spores D/z direct.
# ============================================================================

import numpy as np
import sys, json, time, argparse
from pathlib import Path
from fipy import CellVariable, Grid1D, TransientTerm, DiffusionTerm, ImplicitSourceTerm

VERSION = "thermal_1d_fipy v1.1 (Phase 2C, conventions v2.2)"

R_GAS, SIGMA, T0 = 8.314, 5.67e-8, 293.15
T_PEAK, SIGMA_T, T_END = 45.0, 15.0, 90.0

MATERIALS = {
    'SS': {'k': 16.2,  'rho_cp': 4.0e6},
    'Ti': {'k': 21.9,  'rho_cp': 2.4e6},
    'Al': {'k': 167.0, 'rho_cp': 2.4e6},
}

KINETICS = {
    'pyrolysis': {'mode': 'arrhenius', 'Ea': 236e3, 'A': 10**17.9,
                  'src': 'Antal & Varhegyi 1998, Tab. 1 (Avicel, fit simultané)'},
    'wet':       {'mode': 'dz', 'D_ref': 18.0,  'T_ref': 121.0+273.15, 'z': 10.0,
                  'src': 'Nicholson et al. 2000, Fig. 1 p. 552 (Fox & Eder 1969)'},
    'dry':       {'mode': 'dz', 'D_ref': 300.0, 'T_ref': 160.0+273.15, 'z': 18.0,
                  'src': 'Nicholson et al. 2000, Fig. 1 (Fox & Eder 1969), nominal'},
    'dry_a':     {'mode': 'dz', 'D_ref': 90.0,  'T_ref': 160.0+273.15, 'z': 20.0,
                  'src': 'sensibilité secondaire (ISO 11138-4, à confirmer)'},
}

def heat_flux(t, q_peak):
    return q_peak * np.exp(-((t - T_PEAK) / SIGMA_T)**2)

def _k_rate(kin, T):
    p = KINETICS[kin]
    if p['mode'] == 'arrhenius':
        return p['A'] * np.exp(-p['Ea'] / (R_GAS * T))
    return np.log(10) / p['D_ref'] * 10**((T - p['T_ref']) / p['z'])

def solve(q_peak, mat, kin, eps=0.8, L=0.06, nx=400, t_end=T_END, dt=0.1,
          n_picard=3):
    K, RHO_CP = MATERIALS[mat]['k'], MATERIALS[mat]['rho_cp']
    dx = L / nx
    mesh = Grid1D(nx=nx, dx=dx)
    T = CellVariable(mesh=mesh, value=T0, hasOld=True)
    chi = CellVariable(mesh=mesh, value=1.0)

    cell0 = CellVariable(mesh=mesh, value=0.0); cell0[0] = 1.0
    rad_coeff = CellVariable(mesh=mesh, value=0.0)   # 4*eps*sig*T^3/dx sur cell 0
    src = CellVariable(mesh=mesh, value=0.0)         # (q_abs + eps*sig*(3T^4+T0^4))/dx

    eq = (TransientTerm(coeff=RHO_CP, var=T) ==
          DiffusionTerm(coeff=K, var=T) + src
          - ImplicitSourceTerm(coeff=rad_coeff, var=T))

    t = 0.0
    E_abs = E_rad = 0.0
    Tmax = T.value.copy()
    while t < t_end - 1e-12:
        q_abs = eps * heat_flux(t, q_peak)
        Told = T.value.copy()
        for _ in range(n_picard):
            rad_coeff.setValue(4 * eps * SIGMA * Told**3 / dx * cell0.value)
            src.setValue((q_abs + eps * SIGMA * (3 * Told**4 + T0**4)) / dx * cell0.value)
            eq.solve(var=T, dt=dt)
            Told = T.value.copy()
        T.updateOld()
        Ts_eff = T.value[0]
        E_abs += q_abs * dt
        E_rad += eps * SIGMA * (Ts_eff**4 - T0**4) * dt
        k = _k_rate(kin, T.value)
        chi.setValue(chi.value * np.exp(-k * dt))
        Tmax = np.maximum(Tmax, T.value)
        t += dt

    E_in = E_abs - E_rad
    E_stored = RHO_CP * dx * np.sum(T.value - T0)
    x = (np.arange(nx) + 0.5) * dx
    chi_end = chi.value
    above = chi_end > 0.5
    if above.all():
        d50 = 0.0
    elif not above.any():
        d50 = None
    else:
        i0 = int(np.argmax(above)); i1 = i0 - 1
        d50 = x[i1] + (0.5 - chi_end[i1]) * (x[i0] - x[i1]) / (chi_end[i0] - chi_end[i1])
    closure = (E_in - E_stored) / E_in if E_in > 0 else 0.0
    return {'d50': d50, 'Ts_max': float(Tmax.max()), 'E_abs': E_abs,
            'E_rad': E_rad, 'E_in': E_in, 'E_stored': E_stored,
            'closure': closure, 'resid_J': float(E_in - E_stored),
            'params': {'version': VERSION, 'date': time.strftime('%Y-%m-%d %H:%M:%S'),
                       'q_peak': q_peak, 'mat': mat, 'kin': kin, 'eps': eps,
                       'L': L, 'nx': nx, 't_end': t_end, 'dt': dt}}

if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--q', type=float, default=3e5)
    p.add_argument('--mat', default='SS')
    p.add_argument('--kin', default='wet')
    p.add_argument('--eps', type=float, default=0.8)
    p.add_argument('--L', type=float, default=0.06)
    p.add_argument('--nx', type=int, default=400)
    p.add_argument('--dt', type=float, default=0.1)
    args = p.parse_args()
    res = solve(args.q, args.mat, args.kin, args.eps, args.L, args.nx, dt=args.dt)
    out = {k: (None if v is None else (round(v*1e3, 3) if k == 'd50' else round(v, 6)))
           for k, v in res.items() if k != 'params'}
    out['params'] = res['params']
    print(json.dumps(out, indent=2))
