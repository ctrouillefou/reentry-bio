#!/usr/bin/env python3
# ============================================================================
# reactive_transport_1d.py — Conduction 1-D + pyrolyse Arrhenius (FiPy)
# REENTRY-BIO Level 2 : survie χ(x,t) de la matière organique et des spores
# ============================================================================

import numpy as np
import matplotlib.pyplot as plt
from fipy import CellVariable, Grid1D, TransientTerm, DiffusionTerm

# ----------------------------------------------------------------------------
# Paramètres
# ----------------------------------------------------------------------------
R_GAS   = 8.314
SIGMA   = 5.67e-8
EPS     = 0.8
T0      = 293.15

MATERIALS = {
    'SS': {'alpha': 4.0e-6, 'k': 16.2, 'rho_cp': 4.0e6},
    'Ti': {'alpha': 9.0e-6, 'k': 21.9, 'rho_cp': 2.4e6},
}

# Cinétique
EA_PYRO, A_PYRO = 2.38e5, 1.0e13          # [18] Antal & Várhegyi
D121, Z_WET     = 18.0, 10.0              # [19] Setlow (wet, conservateur)
T_REF           = 394.15                  # 121 °C
EA_VIAB = np.log(10) * R_GAS * T_REF**2 / Z_WET
A_VIAB  = np.log(10) / D121 * np.exp(EA_VIAB / (R_GAS * T_REF))

# Scénario
TAU, T_PEAK, SIGMA_T = 30.0, 45.0, 15.0

def heat_flux(t, q_peak):
    return q_peak * np.exp(-((t - T_PEAK) / SIGMA_T)**2)

def T_surface(t, q_peak):
    q = heat_flux(t, q_peak)
    return (q / (EPS * SIGMA) + T0**4)**0.25 if q > 0 else T0

# ----------------------------------------------------------------------------
# Modèle couplé conduction + réaction
# ----------------------------------------------------------------------------
def run_reactive(q_peak=3e5, mat='SS', L=0.02, nx=60, t_end=60.0, dt=0.4,
                 kinetics='pyrolysis'):
    """
    Conduction 1-D + dégradation in situ.
    kinetics : 'pyrolysis' (matière organique) ou 'spores' (viabilité)
    Retourne : x, times, T_hist, chi_hist
    """
    K, RHO_CP = MATERIALS[mat]['k'], MATERIALS[mat]['rho_cp']

    mesh = Grid1D(nx=nx, dx=L/nx)
    T   = CellVariable(mesh=mesh, value=T0, hasOld=True)
    chi = CellVariable(mesh=mesh, value=1.0)   # fraction survivante

    eq_T = TransientTerm(coeff=RHO_CP, var=T) == DiffusionTerm(coeff=K, var=T)
    T.constrain(T0, mesh.facesRight)

    Ea, A = (EA_PYRO, A_PYRO) if kinetics == 'pyrolysis' else (EA_VIAB, A_VIAB)

    t, times = 0.0, []
    T_hist, chi_hist = [], []

    while t < t_end:
        T.constrain(T_surface(t, q_peak), mesh.facesLeft)
        eq_T.solve(dt=dt)
        T.updateOld()

        # Réaction in situ : dχ/dt = -k(T)·χ (exact sur un pas dt)
        k_rate = A * np.exp(-Ea / (R_GAS * T.value))
        chi.setValue(chi.value * np.exp(-k_rate * dt))

        times.append(t)
        T_hist.append(T.value.copy())
        chi_hist.append(chi.value.copy())
        t += dt

    return mesh.x.value, np.array(times), np.array(T_hist), np.array(chi_hist)

# ----------------------------------------------------------------------------
# Exécution
# ----------------------------------------------------------------------------
if __name__ == '__main__':
    q_peak, mat, L = 3e5, 'SS', 0.02

    print("=" * 60)
    print("REENTRY-BIO Level 2 — Reactive transport 1-D (FiPy)")
    print(f"q_peak = {q_peak/1e3:.0f} kW/m², matériau = {mat}, L = {L*1e3:.0f} mm")
    print("=" * 60)

    x, times, T_hist, chi_pyro = run_reactive(q_peak, mat, L, kinetics='pyrolysis')
    _, _, _, chi_spore = run_reactive(q_peak, mat, L, kinetics='spores')

    # Profils finaux
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    ax = axes[0]
    for t_plot in [30.0, T_PEAK, 60]:
        idx = np.argmin(np.abs(times - t_plot))
        ax.plot(x*1e3, T_hist[idx], label=f't = {times[idx]:.0f} s')
    ax.axhline(373.15, color='r', ls='--', lw=0.8, label='100 °C')
    ax.set_xlabel('Depth $x$ (mm)'); ax.set_ylabel('$T$ (K)')
    ax.set_title('(a) Temperature profiles')
    ax.legend(fontsize=7); ax.grid(alpha=0.3)

    ax = axes[1]
    for t_plot in [30.0, T_PEAK, 60]:
        idx = np.argmin(np.abs(times - t_plot))
        ax.semilogy(x*1e3, chi_pyro[idx], '-',  label=f'organic t={times[idx]:.0f}s')
        ax.semilogy(x*1e3, chi_spore[idx], '--', label=f'spores t={times[idx]:.0f}s')
    ax.set_xlabel('Depth $x$ (mm)'); ax.set_ylabel('Surviving fraction $\\chi$')
    ax.set_title('(b) Survival profiles')
    ax.set_ylim(1e-12, 1.5)
    ax.legend(fontsize=6, ncol=2); ax.grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig('fig_reactive_1d.png', dpi=300)
    print("Figure sauvegardée : fig_reactive_1d.png")

    # Résumé : profondeur de survie (χ > 0.5) à t_end
    for name, chi in [('organic', chi_pyro), ('spores', chi_spore)]:
        surv = x[chi[-1] > 0.5]
        d50 = surv.min()*1e3 if len(surv) else L*1e3
        print(f"  {name:8s} : survie (χ>0.5) pour x ≥ {d50:.1f} mm")
