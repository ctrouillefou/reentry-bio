#!/usr/bin/env python3
# ============================================================================
# REENTRY-BIO — Level 2 — Conduction 1-D transitoire implicite (backward Euler)
# Implémentation tridiagonale de RÉFÉRENCE, indépendante de FiPy.
# Convention verrouillée : thermal_conventions_v2.md (v2.1, 2026-12-08).
#
# BC gauche (Robin grise) : q_cond = eps*q_inc(t) - eps*sig*(Ts^4 - T_amb^4)
#   surface grise (Kirchhoff), linéarisation Picard, demi-cellule implicite
# BC droite : adiabatique (flux nul)
# Cinétiques : pyrolyse Arrhenius ; spores D/z DIRECT (pas de conversion A/Ea)
# Sorties : d50 (interpolation), Ts_max, Tmax(x), bilan d'énergie, CSV/JSON
# ============================================================================

import numpy as np
import json
import time
from pathlib import Path
from scipy.linalg import solve_banded

VERSION = "thermal_1d_np v1.1 (Phase 2C, conventions v2.2)"

# --- constantes -------------------------------------------------------------
R_GAS  = 8.314
SIGMA  = 5.67e-8
T0     = 293.15          # K, température initiale ET ambiante (conservatif)

# --- scénario (verrouillé) ---------------------------------------------------
T_PEAK, SIGMA_T, T_END = 45.0, 15.0, 90.0

# --- matériaux ---------------------------------------------------------------
MATERIALS = {
    'SS': {'k': 16.2,  'rho_cp': 4.0e6, 'alpha': 4.0e-6, 'name': 'Stainless steel 304'},
    'Ti': {'k': 21.9,  'rho_cp': 2.4e6, 'alpha': 9.0e-6, 'name': 'Titanium'},
    'Al': {'k': 167.0, 'rho_cp': 2.4e6, 'alpha': 7.0e-5, 'name': 'Aluminium alloy'},
}

# --- cinétiques (v2.1 : sources corrigées) ------------------------------------
# pyrolysis : Ea=236 kJ/mol, A=10^17.9 s^-1 — Antal & Varhegyi 1998, Table 1
#             p. 1270 (Avicel PH-105, évaluation simultanée, log A = 17.7-18.2)
# wet  : D121 = 18 s, z = 10 °C — Nicholson et al. 2000, MMBR 64:548-572,
#        Fig. 1 p. 552 (données Fox & Eder 1969), B. subtilis 5230
# dry (nominal) : D160 = 300 s, z = 18 °C — Nicholson 2000 Fig. 1 (Fox & Eder
#   1969) ; fit central 354 s / 18,1 °C, nominal 300 s légèrement plus tuant
#   (cohérent avec la convention « survie = borne inférieure »)
# dry_a (sensibilité) : D160 = 90 s, z = 20 °C — à confirmer (ISO 11138-4)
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
          n_picard=3, snap_times=None, track_depths=None, bc_right='adiab'):
    """Conduction 1-D + dégradation. Retourne un dict de résultats."""
    K, RHO_CP = MATERIALS[mat]['k'], MATERIALS[mat]['rho_cp']
    dx = L / nx
    Kr = K * dt / (RHO_CP * dx * dx)
    T = np.full(nx, T0)
    chi = np.ones(nx)
    Ts = T0
    Ts_r = T0
    Tmax = T.copy()
    F = np.zeros(nx)        # dose cinétique par cellule : F = ∫ k(T) dt, S = exp(−F)
    snaps = {}              # profils T(x) aux instants demandés
    xg = (np.arange(nx) + 0.5) * dx
    if track_depths is not None:
        tidx = np.array([int(np.argmin(np.abs(xg - d))) for d in track_depths])
        t_tr, T_tr = [], []
    E_abs = 0.0    # énergie absorbée (eps*q_inc)
    E_rad = 0.0    # énergie re-rayonnée
    E_in  = 0.0    # énergie conduite dans le solide
    t = 0.0
    while t < t_end - 1e-12:
        qinc = heat_flux(t, q_peak)
        q_abs = eps * qinc
        # --- Robin implicite (Picard) ---
        for _ in range(n_picard):
            den = 1.0 + 2 * eps * SIGMA * Ts**3 * dx / K
            Aco = (dx / (2 * K)) * (q_abs + eps * SIGMA * (3 * Ts**4 + T0**4)) / den
            Bco = 1.0 / den
            b = np.full(nx, 1.0 + 2 * Kr)
            d = T.copy()
            b[0] = 1.0 + Kr + 2 * Kr * (1.0 - Bco)
            d[0] = T[0] + 2 * Kr * Aco
            b[-1] = 1.0 + Kr                      # arrière adiabatique (défaut)
            if bc_right == 'robin':                # 2e face chauffée (plaque finie)
                den_r = 1.0 + 2 * eps * SIGMA * Ts_r**3 * dx / K
                A_r = (dx / (2 * K)) * (q_abs + eps * SIGMA * (3 * Ts_r**4 + T0**4)) / den_r
                B_r = 1.0 / den_r
                b[-1] = 1.0 + Kr + 2 * Kr * (1.0 - B_r)
                d[-1] = T[-1] + 2 * Kr * A_r
            ab = np.zeros((3, nx))
            ab[0, 1:] = -Kr                       # superdiagonale
            ab[1, :] = b                          # diagonale
            ab[2, :-1] = -Kr                      # sous-diagonale
            Tn = solve_banded((1, 1), ab, d)
            Ts = Aco + Bco * Tn[0]
            if bc_right == 'robin':
                Ts_r = A_r + B_r * Tn[-1]
        T = Tn
        q_cond = q_abs - eps * SIGMA * (Ts**4 - T0**4)
        E_abs += q_abs * dt
        E_rad += eps * SIGMA * (Ts**4 - T0**4) * dt
        E_in  += q_cond * dt
        k = _k_rate(kin, T)
        chi *= np.exp(-k * dt)
        F += k * dt
        if snap_times is not None:
            for st in snap_times:
                if abs(t - st) < 0.6 * dt:
                    snaps[float(st)] = T.copy()
        if track_depths is not None:
            T_tr.append(T[tidx].copy())
            t_tr.append(t)
        Tmax = np.maximum(Tmax, T)
        t += dt
    E_stored = RHO_CP * dx * np.sum(T - T0)
    x = (np.arange(nx) + 0.5) * dx
    above = chi > 0.5
    if above.all():
        d50 = 0.0
    elif not above.any():
        d50 = None
    else:
        i0 = int(np.argmax(above))
        i1 = i0 - 1
        d50 = x[i1] + (0.5 - chi[i1]) * (x[i0] - x[i1]) / (chi[i0] - chi[i1])
    closure = (E_in - E_stored) / E_in if E_in > 0 else 0.0
    return {'d50': d50, 'Ts_max': float(Tmax.max()), 'T_max_back': float(Tmax[-1]),
            'E_abs': E_abs, 'E_rad': E_rad, 'E_in': E_in, 'E_stored': E_stored,
            'closure': closure, 'resid_J': float(E_in - E_stored),
            'T_final_back': float(T[-1]), 'x': x, 'chi': chi, 'Tmax': Tmax,
            'F': F, 'snaps': snaps,
            'T_track': (np.array(t_tr), np.array(T_tr)) if track_depths is not None else None,
            'track_depths': track_depths,
            'params': {'version': VERSION, 'date': time.strftime('%Y-%m-%d %H:%M:%S'),
                       'q_peak': q_peak, 'mat': mat, 'kin': kin, 'eps': eps,
                       'L': L, 'nx': nx, 't_end': t_end, 'dt': dt}}

def save_csv(rows, path):
    import csv
    cols = ['q_kWm2', 'mat', 'kin', 'eps', 'L_mm', 'nx', 'dt_s', 'd50_mm',
            'Ts_max_K', 'E_abs_MJm2', 'E_rad_MJm2', 'E_in_MJm2',
            'E_stored_MJm2', 'resid_Jm2', 'closure_pct']
    with open(path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(cols)
        for r in rows:
            res = r['res']
            w.writerow([r['q']/1e3, r['mat'], r['kin'], r['eps'],
                        r['L']*1e3, r['nx'], r['dt'],
                        None if res['d50'] is None else round(res['d50']*1e3, 3),
                        round(res['Ts_max'], 1),
                        round(res['E_abs']/1e6, 4), round(res['E_rad']/1e6, 4),
                        round(res['E_in']/1e6, 4), round(res['E_stored']/1e6, 4),
                        round(res['resid_J'], 2),
                        round(res['closure']*100, 4)])

if __name__ == '__main__':
    import argparse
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
    print(json.dumps({k: (None if v is None else (round(v*1e3, 3) if k == 'd50' else round(v, 3)))
                      for k, v in res.items() if k != 'params'}, indent=2))
    print(json.dumps(res['params'], indent=2))
