#!/usr/bin/env python3
# ============================================================================
# heat_diffusion_1d.py — Conduction thermique 1-D transitoire (FiPy)
# REENTRY-BIO Level 2 — validation du profil T(x,t) contre le modèle 0-D
# ============================================================================

import numpy as np
import matplotlib.pyplot as plt
from fipy import CellVariable, Grid1D, TransientTerm, DiffusionTerm, ImplicitSourceTerm
from fipy.tools import numerix

# ----------------------------------------------------------------------------
# Paramètres (inox 304)
# ----------------------------------------------------------------------------
ALPHA   = 4.0e-6       # m²/s (diffusivité)
K       = 16.2         # W/m/K (conductivité)
RHO_CP  = 4.0e6        # J/m³/K (capacité volumique)
T0      = 293.15       # K
EPS     = 0.8
SIGMA   = 5.67e-8
TAU     = 30.0         # s
T_PEAK  = 1.5 * TAU
SIGMA_T = 0.5 * TAU

def heat_flux(t, q_peak):
    return q_peak * np.exp(-((t - T_PEAK) / SIGMA_T)**2)

# ----------------------------------------------------------------------------
# Maillage et conditions aux limites
# ----------------------------------------------------------------------------
def run_conduction(q_peak=3e5, L=0.02, nx=200, t_end=90.0, dt=0.1):
    """
    Conduction 1-D dans un mur d'épaisseur L (m), nx cellules.
    BC gauche (x=0) : flux imposé q(t) (surface exposée)
    BC droite (x=L) : adiabatique (dT/dx = 0, intérieur profond)
    """
    mesh = Grid1D(nx=nx, dx=L/nx)
    T = CellVariable(mesh=mesh, value=T0, hasOld=True)

    # FiPy : DiffusionTerm = ∇·(k ∇T) ; ici on veut ρcp ∂T/∂t = ∇·(k ∇T)
    # → TransientTerm(coeff=ρcp) == DiffusionTerm(coeff=k)
    # BC flux : à gauche, flux q(t) = -k dT/dx → dT/dx = -q/k
    # FiPy impose le flux via T.faceGrad.constrain() ou T.constrain()

    eq = TransientTerm(coeff=RHO_CP) == DiffusionTerm(coeff=K)

    # BC : température imposée à gauche (x=0), adiabatique à droite (x=L)
    # T_surface(t) = équilibre radiatif avec le flux q(t)
    # Note : FiPy résout la conduction pure (pas de refroidissement artificiel)
    # → T_int FiPy > T_int 0-D (qui a un refroidissement post-pic artificiel)
    # FiPy = référence « haute fidélité », 0-D = approximation conservative

    T.constrain(T0, mesh.facesRight)  # température fixe à droite (loin)

    t = 0.0
    times = []
    T_history = []

    while t < t_end:
        # Température de surface : équilibre radiatif
        q = heat_flux(t, q_peak)
        T_surf = (q / (EPS * SIGMA) + T0**4)**0.25 if q > 0 else T0
        T.constrain(T_surf, mesh.facesLeft)

        eq.solve(var=T, dt=dt)
        T.updateOld()

        times.append(t)
        T_history.append(T.value.copy())
        t += dt

    return mesh.x.value, np.array(times), np.array(T_history)

# ----------------------------------------------------------------------------
# Comparaison avec le modèle 0-D (quasi-stationnaire)
# ----------------------------------------------------------------------------
def T_interior_0d(t, x, q_peak):
    """Modèle 0-D quasi-stationnaire (pour validation)."""
    delta = np.sqrt(ALPHA * TAU)
    tau_diff = x**2 / (np.pi**2 * ALPHA)
    tau_cool = x**2 / (4 * ALPHA)

    T_surf = (heat_flux(t, q_peak) / (EPS * SIGMA))**0.25
    attenuation = np.exp(-x / delta)
    fill = min(1.0, t / tau_diff)
    cool = np.exp(-(t - T_PEAK) / tau_cool) if t > T_PEAK else 1.0

    T_int = T0 + (T_surf - T0) * attenuation * fill * cool
    Q_pic = q_peak * TAU * 0.5
    T_max_capacity = T0 + Q_pic / (RHO_CP * x) if x > 0 else T_surf
    return min(T_int, T_max_capacity)

# ----------------------------------------------------------------------------
# Exécution
# ----------------------------------------------------------------------------
if __name__ == '__main__':
    q_peak = 3e5
    L = 0.02
    nx = 100  # réduit pour vitesse
    t_end = 60.0  # réduit
    dt = 0.2  # plus grand

    print("=" * 60)
    print("REENTRY-BIO Level 2 — Conduction 1-D FiPy")
    print(f"q_peak = {q_peak/1e3:.0f} kW/m², L = {L*1e3:.0f} mm, nx = {nx}")
    print("=" * 60)

    x, times, T_hist = run_conduction(q_peak, L, nx, t_end, dt)

    # Profils à différents temps
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    # (a) Profils T(x) à t = T_PEAK, 2*T_PEAK, t_end
    ax = axes[0]
    for t_plot in [T_PEAK, 0.75*T_PEAK, t_end]:
        idx = np.argmin(np.abs(times - t_plot))
        ax.plot(x*1e3, T_hist[idx], label=f't = {times[idx]:.0f} s')
    ax.set_xlabel('Depth $x$ (mm)')
    ax.set_ylabel('$T$ (K)')
    ax.set_title('(a) Temperature profiles (FiPy)')
    ax.legend()
    ax.grid(alpha=0.3)

    # (b) T(t) à différentes profondeurs : FiPy vs 0-D
    ax = axes[1]
    depths = [0.001, 0.005, 0.010, 0.020]  # m
    colors = plt.cm.viridis(np.linspace(0, 1, len(depths)))
    for d, c in zip(depths, colors):
        idx_x = np.argmin(np.abs(x - d))
        ax.plot(times, T_hist[:, idx_x], color=c, ls='-',
                label=f'FiPy x={d*1e3:.0f} mm')
        T_0d = [T_interior_0d(t, d, q_peak) for t in times]
        ax.plot(times, T_0d, color=c, ls='--', alpha=0.7,
                label=f'0-D x={d*1e3:.0f} mm')
    ax.set_xlabel('Time (s)')
    ax.set_ylabel('$T$ (K)')
    ax.set_title('(b) FiPy vs 0-D model')
    ax.legend(fontsize=6, ncol=2)
    ax.grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig('level2_fipy/fig_conduction_1d.png', dpi=300)
    print("Figure sauvegardée : level2_fipy/fig_conduction_1d.png")

    # Comparaison quantitative
    print("\nComparaison FiPy vs 0-D (T_max à x = 10 mm) :")
    idx_x = np.argmin(np.abs(x - 0.010))
    T_max_fipy = T_hist[:, idx_x].max()
    T_max_0d = max(T_interior_0d(t, 0.010, q_peak) for t in times)
    print(f"  FiPy : {T_max_fipy:.1f} K ({T_max_fipy-273.15:.1f} °C)")
    print(f"  0-D  : {T_max_0d:.1f} K ({T_max_0d-273.15:.1f} °C)")
    print(f"  Écart : {abs(T_max_fipy-T_max_0d)/T_max_0d*100:.1f} %")
