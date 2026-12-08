#!/usr/bin/env python3
"""Solveur 1-D implicite indépendant — diagnostics Level 2 (v2 : BC droite correcte partout).
BC gauche : 'teq' (Dirichlet T_s = équilibre radiatif, code actuel) |
            'flux' (Robin rayonnement implicite, physique)
BC droite : 'T0' (Dirichlet froid, code actuel) | 'adiab' (flux nul)"""
import numpy as np, importlib.util
spec = importlib.util.spec_from_file_location('l1', '/home/cmtro/reentry-bio/level1/reentry_bio_level1.py')
l1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(l1)
T_END, T_PEAK, SIGMA_T = l1.T_END, l1.T_PEAK, l1.SIGMA_T
R, EPS, SIG, T0 = l1.R_GAS, l1.EPS, l1.SIGMA, l1.T0

def solve_1d(q_peak, mat, L=0.06, nx=400, t_end=90.0, dt=0.2, bc_left='teq',
             bc_right='adiab', kinetics='pyrolysis', track_Tmax=True):
    K, RHO_CP = l1.MATERIALS[mat]['k'], l1.MATERIALS[mat]['rho_cp']
    dx = L/nx
    Kr = K*dt/(RHO_CP*dx*dx)
    T = np.full(nx, T0); chi = np.ones(nx); Ts = T0
    Tmax = T.copy(); E_in = 0.0; E_rad = 0.0
    if kinetics == 'pyrolysis': A, Ea = l1.A_PYRO, l1.EA_PYRO
    elif kinetics == 'wet': D_ref, T_ref, z = l1.D121_WET, l1.T_REF, l1.Z_WET
    elif kinetics == 'dry': D_ref, T_ref, z = l1.D160_DRY, l1.T_REF_D, l1.Z_DRY
    else: raise ValueError
    krate = (lambda Tv: A*np.exp(-Ea/(R*Tv))) if kinetics == 'pyrolysis' \
        else (lambda Tv: np.log(10)/D_ref*10**((Tv-T_ref)/z))
    q = lambda t: q_peak*np.exp(-((t-T_PEAK)/SIGMA_T)**2)
    t = 0.0
    while t < t_end - 1e-12:
        qinc = q(t)
        a = np.full(nx, -Kr); b = np.full(nx, 1.0+2*Kr); c = np.full(nx, -Kr); d = T.copy()
        if bc_left == 'teq':
            Ts = (qinc/(EPS*SIG) + T0**4)**0.25
            b[0] = 1.0 + 3*Kr; d[0] += 2*Kr*Ts
            q_cond = None
        else:
            q_cond = 0.0
            for _ in range(3):
                den = 1.0 + 2*EPS*SIG*Ts**3*dx/K
                Aco = (dx/(2*K))*(qinc + EPS*SIG*(3*Ts**4 + T0**4))/den
                Bco = 1.0/den
                bb, dd = b.copy(), d.copy()
                bb[0] = 1.0 + Kr + 2*Kr*(1.0-Bco)
                dd[0] = T[0] + 2*Kr*Aco
                if bc_right == 'T0':
                    bb[-1] = 1.0 + 3*Kr; dd[-1] += 2*Kr*T0
                else:
                    bb[-1] = 1.0 + Kr
                for i in range(1, nx):
                    w = a[i]/bb[i-1]; bb[i] -= w*c[i-1]; dd[i] -= w*dd[i-1]
                Tn = np.empty(nx); Tn[-1] = dd[-1]/bb[-1]
                for i in range(nx-2, -1, -1): Tn[i] = (dd[i]-c[i]*Tn[i+1])/bb[i]
                Ts = Aco + Bco*Tn[0]
            T = Tn
            q_cond = qinc - EPS*SIG*(Ts**4 - T0**4)
            E_in += q_cond*dt; E_rad += EPS*SIG*(Ts**4-T0**4)*dt
            chi *= np.exp(-krate(T)*dt); Tmax = np.maximum(Tmax, T); t += dt
            continue
        if bc_right == 'T0':
            b[-1] = 1.0 + 3*Kr; d[-1] += 2*Kr*T0
        else:
            b[-1] = 1.0 + Kr
        for i in range(1, nx):
            w = a[i]/b[i-1]; b[i] -= w*c[i-1]; d[i] -= w*d[i-1]
        Tn = np.empty(nx); Tn[-1] = d[-1]/b[-1]
        for i in range(nx-2, -1, -1): Tn[i] = (d[i]-c[i]*Tn[i+1])/b[i]
        T = Tn
        E_in += K*(Ts-T[0])/(dx/2)*dt
        chi *= np.exp(-krate(T)*dt); Tmax = np.maximum(Tmax, T); t += dt
    E_stored = RHO_CP*dx*np.sum(T-T0)
    x = (np.arange(nx)+0.5)*dx
    above = chi > 0.5
    if above.all(): d50 = 0.0
    elif not above.any(): d50 = None
    else:
        i0 = int(np.argmax(above)); i1 = i0-1
        d50 = x[i1] + (0.5-chi[i1])*(x[i0]-x[i1])/(chi[i0]-chi[i1])
    return d50, E_in, E_stored, T, Tmax, chi, x

def fmt(v):
    return "    NA" if v is None else f"{v:6.1f}"

Q_TOT = 3e5*26.58
print("=== A. Reproduction code actuel (Dirichlet Teq, L=20) : fig4 dur = SS org 9.9 / spo 18.4 ===")
for back in ('T0','adiab'):
    for kin in ('pyrolysis','wet'):
        d50, E_in, E_st, T, Tmax, chi, x = solve_1d(3e5,'SS',0.02,200,90.0,0.2,'teq',back,kin)
        print(f"  back={back:5s} {kin:9s}: d50={fmt(None if d50 is None else d50*1e3)} mm  "
              f"E_in/E_inc={E_in/Q_TOT:5.2f}  E_stored/E_inc={E_st/Q_TOT:5.2f}")

print("\n=== B. BC flux (physique) — SS q=300, L=60, adiabatique ===")
for kin in ('pyrolysis','wet','dry'):
    d50, E_in, E_st, T, Tmax, chi, x = solve_1d(3e5,'SS',0.06,400,90.0,0.2,'flux','adiab',kin)
    print(f"  SS {kin:9s}: d50={fmt(None if d50 is None else d50*1e3)} mm  E_in/E_inc={E_in/Q_TOT:5.2f}  Ts_max={Tmax.max():5.0f} K")

print("\n=== C. BC flux — balayage q, matériaux (d50 mm) ===")
for mat in ('SS','Ti','Al'):
    for kin in ('pyrolysis','wet','dry'):
        vals = []
        for qq in (1e5, 3e5, 5e5):
            d50, *_ = solve_1d(qq, mat, 0.06, 400, 90.0, 0.2, 'flux', 'adiab', kin)
            vals.append(None if d50 is None else d50*1e3)
        print(f"  {mat} {kin:9s}: " + " ".join(fmt(v) for v in vals))

print("\n=== D. T_max(x) : flux-BC vs Dirichlet-Teq vs cap L1 (SS q=300) ===")
_, _, _, _, Tmaxf, _, xf = solve_1d(3e5,'SS',0.06,400,90.0,0.2,'flux','adiab','pyrolysis')
_, _, _, _, Tmaxd, _, xd = solve_1d(3e5,'SS',0.02,200,90.0,0.2,'teq','T0','pyrolysis')
for x_mm in (0.5, 1.0, 2.0, 4.0, 8.0, 12.0, 18.0):
    x = x_mm*1e-3
    cap = l1.T0 + 3e5*l1.TAU*0.5/(l1.MATERIALS['SS']['rho_cp']*x)
    print(f"  x={x_mm:5.1f} mm : flux-BC Tmax={Tmaxf[np.argmin(np.abs(xf-x))]:6.0f} K | "
          f"Dirichlet-Teq Tmax={Tmaxd[np.argmin(np.abs(xd-x))]:6.0f} K | cap L1={cap:6.0f} K")

print("\n=== E. Sensibilité domaine + maillage — BC flux, SS wet, q=300 ===")
for L in (0.02, 0.03, 0.06, 0.10):
    for nx in (200, 400):
        d50, *_ = solve_1d(3e5,'SS',L,nx,90.0,0.2,'flux','adiab','wet')
        print(f"  L={L*1e3:5.0f} mm nx={nx:3d}: d50={fmt(None if d50 is None else d50*1e3)} mm")

print("\n=== F. Sensibilité dt et eps — BC flux, SS wet, q=300, L=60 ===")
for dt in (0.4, 0.2, 0.1, 0.05):
    d50, *_ = solve_1d(3e5,'SS',0.06,400,90.0,dt,'flux','adiab','wet')
    print(f"  dt={dt:4.2f} s: d50={fmt(None if d50 is None else d50*1e3)} mm")
import copy
for eps in (0.2, 0.5, 0.8, 1.0):
    l1.EPS = eps
    d50, *_ = solve_1d(3e5,'SS',0.06,400,90.0,0.2,'flux','adiab','wet')
    print(f"  eps={eps:3.1f}  : d50={fmt(None if d50 is None else d50*1e3)} mm")
l1.EPS = 0.8
