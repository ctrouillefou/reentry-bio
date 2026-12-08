#!/usr/bin/env python3
"""Phase 2A — quantification des conventions de flux (SS, q=300, L=60, adiabatique).
Variantes BC gauche :
 (i)  'gray'    : q_cond = eps*q_inc - eps*sig*(Ts^4-Tamb^4)   (Kirchhoff, formulation recommandée)
 (ii) 'audit'   : q_cond =     q_inc - eps*sig*(Ts^4-Tamb^4)   (absorptivité=1, émissivité=eps)
 (iii)'neumann' : q_cond =     q_inc                           (flux net, aucune perte)
Référence L1 : convolution pilotée par eps*q_inc (cohérente avec (i)).
"""
import numpy as np, importlib.util
spec = importlib.util.spec_from_file_location('l1', '/home/cmtro/reentry-bio/level1/reentry_bio_level1.py')
l1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(l1)
T_END, T_PEAK, SIGMA_T = l1.T_END, l1.T_PEAK, l1.SIGMA_T
R, SIG, T0 = l1.R_GAS, l1.SIGMA, l1.T0

def solve(q_peak, mat, eps, variant, L=0.06, nx=400, t_end=90.0, dt=0.2, kinetics='wet'):
    K, RHO_CP = l1.MATERIALS[mat]['k'], l1.MATERIALS[mat]['rho_cp']
    dx = L/nx; Kr = K*dt/(RHO_CP*dx*dx)
    T = np.full(nx, T0); chi = np.ones(nx); Ts = T0; E_in = 0.0; E_rad = 0.0
    if kinetics=='pyrolysis': A,Ea = l1.A_PYRO,l1.EA_PYRO
    elif kinetics=='wet': D_ref,T_ref,z = l1.D121_WET,l1.T_REF,l1.Z_WET
    elif kinetics=='dry': D_ref,T_ref,z = l1.D160_DRY,l1.T_REF_D,l1.Z_DRY
    krate = (lambda Tv: A*np.exp(-Ea/(R*Tv))) if kinetics=='pyrolysis' else (lambda Tv: np.log(10)/D_ref*10**((Tv-T_ref)/z))
    q = lambda t: q_peak*np.exp(-((t-T_PEAK)/SIGMA_T)**2)
    t = 0.0
    while t < t_end-1e-12:
        qinc = q(t)
        a = np.full(nx,-Kr); b = np.full(nx,1+2*Kr); c = np.full(nx,-Kr); d = T.copy()
        if variant=='neumann':
            bb, dd = b.copy(), d.copy()
            bb[0] = 1.0+Kr; dd[0] = T[0] + qinc*dt/(RHO_CP*dx); bb[-1] = 1.0+Kr
            for i in range(1,nx):
                w = a[i]/bb[i-1]; bb[i]-=w*c[i-1]; dd[i]-=w*dd[i-1]
            Tn = np.empty(nx); Tn[-1]=dd[-1]/bb[-1]
            for i in range(nx-2,-1,-1): Tn[i]=(dd[i]-c[i]*Tn[i+1])/bb[i]
            T = Tn; q_cond = qinc; Ts = T[0]  # approx
        else:
            em = eps if variant=='gray' else 1.0
            for _ in range(3):
                den = 1.0 + 2*eps*SIG*Ts**3*dx/K
                Aco = (dx/(2*K))*(em*qinc + eps*SIG*(3*Ts**4+T0**4))/den
                Bco = 1.0/den
                bb, dd = b.copy(), d.copy()
                bb[0] = 1.0+Kr+2*Kr*(1.0-Bco); dd[0] = T[0]+2*Kr*Aco; bb[-1] = 1.0+Kr
                for i in range(1,nx):
                    w = a[i]/bb[i-1]; bb[i]-=w*c[i-1]; dd[i]-=w*dd[i-1]
                Tn = np.empty(nx); Tn[-1]=dd[-1]/bb[-1]
                for i in range(nx-2,-1,-1): Tn[i]=(dd[i]-c[i]*Tn[i+1])/bb[i]
                Ts = Aco+Bco*Tn[0]
            T = Tn
            q_cond = em*qinc - eps*SIG*(Ts**4-T0**4)
        E_in += q_cond*dt; E_rad += eps*SIG*(Ts**4-T0**4)*dt
        chi *= np.exp(-krate(T)*dt); t += dt
    x = (np.arange(nx)+0.5)*dx
    above = chi>0.5
    if above.all(): d50=0.0
    elif not above.any(): d50=None
    else:
        i0=int(np.argmax(above)); i1=i0-1
        d50 = x[i1]+(0.5-chi[i1])*(x[i0]-x[i1])/(chi[i0]-chi[i1])
    return d50, E_in, E_rad, T.max()

def conv_d50(q_abs_peak, mat, kin, n=240, dmax=0.06):
    alpha, rho_cp = l1.MATERIALS[mat]['alpha'], l1.MATERIALS[mat]['rho_cp']
    t = np.linspace(0, T_END, n)
    def S(d):
        T = np.full(n, T0)
        for i in range(1, n):
            tpr = t[:i]; tau = t[i]-tpr
            qv = q_abs_peak*np.exp(-((tpr-T_PEAK)/SIGMA_T)**2)
            kern = np.exp(-d**2/(4*alpha*tau))/np.sqrt(np.pi*alpha*tau)
            T[i] = T0 + np.trapezoid(qv*kern/rho_cp, tpr)
        if kin=='org': A,Ea = l1.A_PYRO,l1.EA_PYRO; k=A*np.exp(-Ea/(R*T))
        else:
            D_ref,T_ref,z = (l1.D121_WET,l1.T_REF,l1.Z_WET) if kin=='wet' else (l1.D160_DRY,l1.T_REF_D,l1.Z_DRY)
            k = np.log(10)/D_ref*10**((T-T_ref)/z)
        return float(np.exp(-np.trapezoid(k,t)))
    if S(dmax)<0.5: return None
    lo,hi = 0.0,dmax
    for _ in range(40):
        mid=0.5*(lo+hi)
        if S(mid)>0.5: hi=mid
        else: lo=mid
    return 0.5*(lo+hi)*1e3

Q_TOT = 3e5*26.58
print("=== SS, q_inc=300 kW/m2, L=60, adiabatique, spores humides ===")
for eps in (0.8, 0.5):
    for variant in ('gray','audit','neumann'):
        d50, E_in, E_rad, Tsmax = solve(3e5,'SS',eps,variant)
        print(f"  eps={eps} {variant:8s}: d50={None if d50 is None else d50*1e3:5.2f} mm  "
              f"E_in/E_inc={E_in/Q_TOT:5.2f}  E_rad/E_inc={E_rad/Q_TOT:5.2f}  Ts_max={Tsmax:5.0f} K")
print("=== Référence L1 (convolution, flux absorbé = eps*q_inc), spores humides SS ===")
for eps in (0.8, 1.0):
    print(f"  eps={eps}: d50_conv q=300 = {conv_d50(eps*3e5,'SS','wet'):.2f} mm")
print("=== Balayage q — convention 'gray' eps=0.8 (d50 mm) ===")
for mat in ('SS','Ti'):
    for kin in ('pyrolysis','wet','dry'):
        vals=[]
        for qq in (1e5,3e5,5e5):
            d50,_,_,_ = solve(qq,mat,0.8,'gray')
            vals.append(None if d50 is None else d50*1e3)
        print(f"  {mat} {kin:9s}: " + " ".join("    NA" if v is None else f"{v:6.1f}" for v in vals))
