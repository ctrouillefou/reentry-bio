#!/usr/bin/env python3
"""Référence rigoureuse : conduction semi-infinie pilotée par le flux q(t)
(flux absorbé intégralement, sans re-rayonnement ni ablation → borne sup de T).
Comparaison avec le cap Level 1 et d50 de référence."""
import sys, importlib.util, numpy as np
spec = importlib.util.spec_from_file_location('l1', '/home/cmtro/reentry-bio/level1/reentry_bio_level1.py')
l1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(l1)
T_END, T_PEAK, SIGMA_T = l1.T_END, l1.T_PEAK, l1.SIGMA_T

def T_conv(d, q, mat, n=240):
    alpha, rho_cp = l1.MATERIALS[mat]['alpha'], l1.MATERIALS[mat]['rho_cp']
    t = np.linspace(0, T_END, n)
    T = np.full(n, l1.T0)
    for i in range(1, n):
        tpr = t[:i]
        tau = t[i] - tpr
        qv = q*np.exp(-((tpr-T_PEAK)/SIGMA_T)**2)
        kern = np.exp(-d**2/(4*alpha*tau))/np.sqrt(np.pi*alpha*tau)
        T[i] = l1.T0 + np.trapezoid(qv*kern/rho_cp, tpr)
    return t, T

def d50_conv(q, mat, kin, n=200, dmax=0.06):
    lo, hi = 0.0, dmax
    t = np.linspace(0, T_END, n)
    def S(d):
        _, Tv = T_conv(d, q, mat, n)
        if kin=='org': A,Ea = l1.A_PYRO, l1.EA_PYRO; k = A*np.exp(-Ea/(l1.R_GAS*Tv))
        else:
            D_ref = l1.D121_WET if kin=='wet' else l1.D160_DRY
            T_ref = l1.T_REF if kin=='wet' else l1.T_REF_D
            z = l1.Z_WET if kin=='wet' else l1.Z_DRY
            k = np.log(10)/D_ref * 10**((Tv-T_ref)/z)
        return float(np.exp(-np.trapezoid(k, t)))
    if S(hi) < 0.5: return None
    for _ in range(40):
        mid = 0.5*(lo+hi)
        if S(mid) > 0.5: hi = mid
        else: lo = mid
    return 0.5*(lo+hi)*1e3

print("=== Convolution semi-infinie (flux absorbé, sans pertes) — Tmax(x) vs cap L1 (SS, q=300) ===")
q = 3e5
for x in (0.002, 0.004, 0.008, 0.012, 0.020):
    _, Tv = T_conv(x, q, 'SS')
    cap = l1.T0 + q*l1.TAU*0.5/(l1.MATERIALS['SS']['rho_cp']*x)
    print(f"  x={x*1e3:5.1f} mm : Tmax_conv={Tv.max():6.1f} K  cap_code={cap:6.1f} K  cap>=conv: {cap>=Tv.max()}")

print("\n=== d50 de référence (convolution, sans pertes = borne conservative) vs d50 Level 1 (mm) ===")
print(f"{'mat':>3} {'kin':>4} | {'q=100':>8} {'q=300':>8} {'q=500':>8}   (L1 originaux : SS org 0.7/2.0/3.3 ; SS wet 4.0/12.2/20.4 ; Ti wet 6.7/20.4/33.8)")
for mat in ('SS','Ti'):
    for kin in ('org','wet','dry'):
        vals = [d50_conv(qq, mat, kin) for qq in (1e5,3e5,5e5)]
        print(f"{mat:>3} {kin:>4} | " + " ".join(f"{v:8.1f}" if v is not None else "     >60" for v in vals))
