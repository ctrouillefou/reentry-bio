#!/usr/bin/env python3
# ============================================================================
# REENTRY-BIO — Level 1 de référence (thermal_conventions_v2.md v2.2)
# Conduction semi-infinie pilotée par le flux absorbé eps*q_inc(t), SANS pertes
# radiatives ni ablation → borne sup de T(x,t) ⇒ S = exp(−∫k dt) borne inf de S
# (hiérarchie S_L1 <= S_L2 <= S_vraie, sous conditions — précision GPT2001).
# Cinétiques : pyrolyse Arrhenius ; spores D/z direct.
# ============================================================================

import numpy as np
from scipy.special import erfc

R_GAS, SIGMA, T0 = 8.314, 5.67e-8, 293.15
T_PEAK, SIGMA_T, T_END = 45.0, 15.0, 90.0
VERSION = "level1_convolution v1.0 (conventions v2.2)"

MATERIALS = {
    'SS': {'rho_cp': 4.0e6, 'alpha': 4.0e-6},
    'Ti': {'rho_cp': 2.4e6, 'alpha': 9.0e-6},
    'Al': {'rho_cp': 2.4e6, 'alpha': 7.0e-5},
}

KINETICS = {
    'pyrolysis': {'mode': 'arrhenius', 'Ea': 236e3, 'A': 10**17.9},
    'wet':       {'mode': 'dz', 'D_ref': 18.0,  'T_ref': 121.0 + 273.15, 'z': 10.0},
    'dry':       {'mode': 'dz', 'D_ref': 300.0, 'T_ref': 160.0 + 273.15, 'z': 18.0},
    'dry_a':     {'mode': 'dz', 'D_ref': 90.0,  'T_ref': 160.0 + 273.15, 'z': 20.0},
}

def _k_rate(kin, T):
    p = KINETICS[kin]
    if p['mode'] == 'arrhenius':
        return p['A'] * np.exp(-p['Ea'] / (R_GAS * T))
    return np.log(10) / p['D_ref'] * 10**((T - p['T_ref']) / p['z'])

def T_hist(d, q_peak, mat, eps=0.8, n=240):
    """Historique T(t) à la profondeur d (semi-infinie, flux absorbé)."""
    rho_cp = MATERIALS[mat]['rho_cp']
    alpha = MATERIALS[mat]['alpha']
    t = np.linspace(0, T_END, n)
    T = np.full(n, T0)
    h = t[1] - t[0]
    for i in range(1, n):
        tpr = t[:i]
        tau = t[i] - tpr
        qv = eps * q_peak * np.exp(-((tpr - T_PEAK) / SIGMA_T)**2)
        kern = np.exp(-d**2 / (4 * alpha * tau)) / np.sqrt(np.pi * alpha * tau)
        T[i] = T0 + np.trapezoid(qv * kern / rho_cp, tpr)
        # dernier sous-intervalle [t-h, t] — singularité intégrable en 1/sqrt(tau)
        # ∫_0^h tau^(-1/2) e^(-a/tau) dtau = 2√h·e^(-a/h) − 2√(πa)·erfc(√(a/h))
        a = d**2 / (4 * alpha)
        u = np.sqrt(a / h)
        corr = eps * q_peak * np.exp(-((t[i] - T_PEAK) / SIGMA_T)**2) / rho_cp \
            * (2 * np.sqrt(h) / np.sqrt(np.pi * alpha) * np.exp(-a / h)
               - (d / alpha) * erfc(u))
        T[i] += corr
    return t, T

def S(q_peak, d, mat, kin, eps=0.8, n=240):
    """Survie S = exp(−∫k(T)dt) à la profondeur d."""
    t, T = T_hist(d, q_peak, mat, eps, n)
    F = np.trapezoid(_k_rate(kin, T), t)
    return float(np.exp(-F))

def d50(q_peak, mat, kin, eps=0.8, dmax=0.08, n=200):
    """Profondeur (mm) où S = 0,5 (None si jamais atteinte dans [0, dmax])."""
    if S(q_peak, dmax, mat, kin, eps, n) < 0.5:
        return None
    lo, hi = 0.0, dmax
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if S(q_peak, mid, mat, kin, eps, n) > 0.5:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi) * 1e3

def d50_dz(q_peak, mat, D_ref, z, T_ref=394.15, eps=0.8, dmax=0.08, n=200):
    """d50 (mm) pour un couple D/z arbitraire (sensibilité cinétique)."""
    def S_custom(d):
        t, T = T_hist(d, q_peak, mat, eps, n)
        k = np.log(10) / D_ref * 10**((T - T_ref) / z)
        return float(np.exp(-np.trapezoid(k, t)))
    if S_custom(dmax) < 0.5:
        return None
    lo, hi = 0.0, dmax
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if S_custom(mid) > 0.5:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi) * 1e3
