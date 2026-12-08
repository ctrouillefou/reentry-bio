#!/usr/bin/env python3
"""Audit Phase 1 — Level 1 : seuils d50 et variantes diagnostiques."""
import sys, importlib.util, numpy as np

spec = importlib.util.spec_from_file_location('l1', '/home/cmtro/reentry-bio/level1/reentry_bio_level1.py')
l1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(l1)

T_END = l1.T_END

def d50(q, mat, fn, dmax=0.05, n=50):
    lo, hi = 0.0, dmax
    if fn(q, hi, mat) < 0.5: return None
    for _ in range(n):
        mid = 0.5*(lo+hi)
        if fn(q, mid, mat) > 0.5: hi = mid
        else: lo = mid
    return 0.5*(lo+hi)*1e3

# ---------------- variantes thermiques ----------------
def Tvar(t, x, q, mat, mode):
    """mode: 'orig' | 'no_cool' | 'no_fill' | 'cap_only' | 't04'"""
    if x <= 0:
        Ts = l1.T_surface(t, q)
        if mode == 't04': Ts = (l1.heat_flux(t,q)/(l1.EPS*l1.SIGMA) + l1.T0**4)**0.25
        return Ts
    alpha, rho_cp = l1.MATERIALS[mat]['alpha'], l1.MATERIALS[mat]['rho_cp']
    delta = np.sqrt(alpha*l1.TAU)
    tau_diff = x**2/(np.pi**2*alpha); tau_cool = x**2/(4*alpha)
    if mode == 't04':
        Ts = (l1.heat_flux(t,q)/(l1.EPS*l1.SIGMA) + l1.T0**4)**0.25
    else:
        Ts = l1.T_surface(t, q)
    atten = np.exp(-x/delta)
    fill = min(1.0, t/tau_diff) if mode != 'no_fill' else 1.0
    cool = (np.exp(-(t-l1.T_PEAK)/tau_cool) if t > l1.T_PEAK else 1.0) if mode not in ('no_cool',) else 1.0
    if mode == 'cap_only':
        return l1.T0 + q*l1.TAU*0.5/(rho_cp*x)
    return min(l1.T0 + (Ts-l1.T0)*atten*fill*cool, l1.T0 + q*l1.TAU*0.5/(rho_cp*x))

def surv(q, d, mat, kin, mode='orig', n_t=300):
    if kin == 'org': A, Ea = l1.A_PYRO, l1.EA_PYRO
    elif kin == 'wet': A, Ea = l1.A_VIAB, l1.EA_VIAB
    elif kin == 'dry': A, Ea = l1.A_DRY, l1.EA_DRY
    else: raise ValueError
    t = np.linspace(0, T_END, n_t)
    Tv = np.array([Tvar(ti, d, q, mat, mode) for ti in t])
    if kin in ('wet','dry'):
        D_ref = l1.D121_WET if kin=='wet' else l1.D160_DRY
        T_ref = l1.T_REF if kin=='wet' else l1.T_REF_D
        z = l1.Z_WET if kin=='wet' else l1.Z_DRY
        k = np.log(10)/D_ref * 10**((Tv-T_ref)/z)
    else:
        k = A*np.exp(-Ea/(l1.R_GAS*Tv))
    return float(np.exp(-np.trapezoid(k, t)))

print("=== Tab A. d50 Level 1 (mm), version ORIGINALE ===")
print(f"{'mat':>3} {'kin':>4} | {'q=100':>8} {'q=300':>8} {'q=500':>8}")
for mat in ['SS','Ti','Al']:
    for kin in ['org','wet','dry']:
        vals = [d50(q, mat, lambda qq,dd,mm: surv(qq,dd,mm,kin)) for q in (1e5,3e5,5e5)]
        print(f"{mat:>3} {kin:>4} | " + " ".join(f"{v:8.1f}" if v is not None else "    None" for v in vals))

print("\n=== Tab B. Sensibilité n_time de l'intégrale (SS, q=300, d50 mm) ===")
for nt in (50,100,300,1000):
    print(f"  n_t={nt:4d}: org={d50(3e5,'SS',lambda qq,dd,mm: surv(qq,dd,mm,'org',n_t=nt)):6.2f}  "
          f"wet={d50(3e5,'SS',lambda qq,dd,mm: surv(qq,dd,mm,'wet',n_t=nt)):6.2f}")

print("\n=== Tab C. Variantes du modèle thermique (SS, q=300 kW/m2, d50 mm) ===")
print("  [cool=refroidissement post-pic artificiel ; cap=capacité ; t04=T0^4 dans T_surf]")
for mode in ('orig','no_cool','no_fill','cap_only','t04'):
    o = d50(3e5,'SS',lambda qq,dd,mm: surv(qq,dd,mm,'org',mode=mode))
    w = d50(3e5,'SS',lambda qq,dd,mm: surv(qq,dd,mm,'wet',mode=mode))
    print(f"  {mode:>8}: org={o:6.2f} mm   wet={w:6.2f} mm")

print("\n=== Tab D. Arrhenius vs D/z direct (spores, SS, q=300) ===")
for kin in ('wet','dry'):
    a = d50(3e5,'SS',lambda qq,dd,mm: surv(qq,dd,mm,kin))
    print(f"  {kin}: Arrhenius={a:6.2f} mm (D/z direct : voir Tab A — identique à D/z, la Tab C/A utilise D/z)")
print("  (surv() ci-dessus utilise D/z direct pour spores ; comparer à Tab A orig = Arrhenius)")

print("\n=== Tab E. Cap vs borne convolution semi-infinie (SS, q=300) ===")
# solution flux: T(x,t)=T0+int_0^t q(t')/(rho_cp)*exp(-x^2/(4a(t-t')))/sqrt(pi*a*(t-t')) dt'
alpha, rho_cp = l1.MATERIALS['SS']['alpha'], l1.MATERIALS['SS']['rho_cp']
q = 3e5
t = np.linspace(0, T_END, 400)
for x in (0.002, 0.004, 0.008, 0.012, 0.020):
    Tmax_conv = 0.0
    for i, ti in enumerate(t):
        tau = ti - t[:i+1]; tau = tau[tau>1e-9]
        kern = np.exp(-x**2/(4*alpha*tau))/np.sqrt(np.pi*alpha*tau)
        qv = q*np.exp(-((t[:i+1][-len(tau):]-l1.T_PEAK)/l1.SIGMA_T)**2)
        Tmax_conv = max(Tmax_conv, l1.T0 + np.trapezoid(qv*kern/rho_cp, tau))
    cap = l1.T0 + q*l1.TAU*0.5/(rho_cp*x)
    print(f"  x={x*1e3:5.1f} mm : Tmax convolution={Tmax_conv:6.1f} K   cap code={cap:6.1f} K   cap>=conv: {cap>=Tmax_conv}")

print("\n=== Tab F. Ratio D/z vs Arrhenius (taux de mort, T variable) ===")
D_ref, T_ref, z = l1.D121_WET, l1.T_REF, l1.Z_WET
for T in (350, 373.15, 394.15, 433.15, 500, 600, 800):
    k_dz = np.log(10)/D_ref * 10**((T-T_ref)/z)
    k_ar = l1.A_VIAB*np.exp(-l1.EA_VIAB/(l1.R_GAS*T))
    print(f"  T={T:6.1f} K : k(D/z)={k_dz:.3e}  k(Arr)={k_ar:.3e}  ratio={k_dz/k_ar:8.1f}")
