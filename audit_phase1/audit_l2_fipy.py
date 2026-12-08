#!/usr/bin/env python3
"""Audit Level 2 (FiPy) : reproduction, BC arrière, domaine, maillage, bilan d'énergie."""
import sys, time, importlib.util, numpy as np
sys.path.insert(0, '/home/cmtro/reentry-bio/level2_fipy')
from fipy import CellVariable, Grid1D, TransientTerm, DiffusionTerm
spec = importlib.util.spec_from_file_location('rt', '/home/cmtro/reentry-bio/level2_fipy/reactive_transport_1d.py')
rt = importlib.util.module_from_spec(spec); spec.loader.exec_module(rt)

def run(q_peak, mat, L, nx, t_end, dt, kinetics, back='dirichlet'):
    K, RHO_CP = rt.MATERIALS[mat]['k'], rt.MATERIALS[mat]['rho_cp']
    mesh = Grid1D(nx=nx, dx=L/nx)
    T = CellVariable(mesh=mesh, value=rt.T0, hasOld=True)
    chi = CellVariable(mesh=mesh, value=1.0)
    eq = TransientTerm(coeff=RHO_CP, var=T) == DiffusionTerm(coeff=K, var=T)
    if back == 'dirichlet':
        T.constrain(rt.T0, mesh.facesRight)
    Ea, A = (rt.EA_PYRO, rt.A_PYRO) if kinetics == 'pyrolysis' else (rt.EA_VIAB, rt.A_VIAB)
    dx = L/nx
    t = 0.0; E_in = 0.0; E_out = 0.0
    while t < t_end - 1e-12:
        Ts = rt.T_surface(t, q_peak)
        T.constrain(Ts, mesh.facesLeft)
        eq.solve(dt=dt)
        T.updateOld()
        E_in += K*(Ts - T.value[0])/(dx/2)*dt
        if back == 'dirichlet':
            E_out += K*(T.value[-1] - rt.T0)/(dx/2)*dt
        k_rate = A*np.exp(-Ea/(rt.R_GAS*T.value))
        chi.setValue(chi.value*np.exp(-k_rate*dt))
        t += dt
    E_stored = RHO_CP*dx*np.sum(T.value - rt.T0)
    x = mesh.x.value.copy(); chi_end = chi.value.copy()
    above = chi_end > 0.5
    if above.all(): d50 = 0.0
    elif not above.any(): d50 = None
    else:
        i0 = int(np.argmax(above)); i1 = i0-1
        d50 = x[i1] + (0.5-chi_end[i1])*(x[i0]-x[i1])/(chi_end[i0]-chi_end[i1])
    return d50, E_in, E_stored, E_out, T.value.copy()

Q_TOT = 3e5*26.58
print("=== 1. Reproduction run par défaut (nx=60, L=20, t_end=60, dt=0.4, Dirichlet) — SS q=300 ===")
for kin in ('pyrolysis','spores'):
    d50, E_in, E_st, E_out, _ = run(3e5,'SS',0.02,60,60.0,0.4,kin)
    print(f"  {kin:9s}: d50={None if d50 is None else d50*1e3:5.1f} mm  E_in={E_in/1e6:6.1f} MJ/m2 (fluence incidente={Q_TOT/1e6:.2f} MJ/m2)  E_in/E_inc={E_in/Q_TOT:5.2f}")

print("\n=== 2. Reproduction hires (nx=200, L=20, t_end=90, dt=0.2, Dirichlet) vs fig4 codé en dur ===")
print("  fig4 dur: SS org 9.9 / SS spo 18.4 / Ti org 10.6 / Ti spo 18.4 mm @300")
for mat in ('SS','Ti'):
    for kin in ('pyrolysis','spores'):
        d50, E_in, E_st, E_out, _ = run(3e5,mat,0.02,200,90.0,0.2,kin)
        print(f"  {mat} {kin:9s}: d50={None if d50 is None else d50*1e3:5.1f} mm  E_in/E_inc={E_in/Q_TOT:5.2f}  E_out/E_inc={E_out/Q_TOT:5.2f}")

print("\n=== 3. Condition arrière : Dirichlet(T0) vs adiabatique — SS q=300, t_end=90, dt=0.2 ===")
for L in (0.02, 0.04, 0.06):
    for back in ('dirichlet','adiabatic'):
        d50s = []
        for kin in ('pyrolysis','spores'):
            d50, _, _, _, _ = run(3e5,'SS',L,200,90.0,0.2,kin,back)
            d50s.append(None if d50 is None else d50*1e3)
        print(f"  L={L*1e3:4.0f} mm {back:9s}: org={d50s[0] if d50s[0] is not None else '  NA':5.1f} mm  spo={d50s[1] if d50s[1] is not None else '  NA':5.1f} mm")

print("\n=== 4. Convergence maillage (SS, L=60, adiabatique, t_end=90, dt=0.2) ===")
for nx in (100, 200, 400):
    d50s = []
    for kin in ('pyrolysis','spores'):
        d50, _, _, _, _ = run(3e5,'SS',0.06,nx,90.0,0.2,kin,'adiabatic')
        d50s.append(None if d50 is None else d50*1e3)
    print(f"  nx={nx:3d}: org={d50s[0] if d50s[0] is not None else '  NA':5.1f} mm  spo={d50s[1] if d50s[1] is not None else '  NA':5.1f} mm")

print("\n=== 5. Ti adiabatique L=60 (t_end=90) ===")
for nx in (200,):
    for kin in ('pyrolysis','spores'):
        d50, E_in, _, _, _ = run(3e5,'Ti',0.06,nx,90.0,0.2,kin,'adiabatic')
        print(f"  Ti nx={nx}: {kin:9s}: d50={None if d50 is None else d50*1e3:5.1f} mm")
