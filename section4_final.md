# Section 4 — version finale compressée (~480 mots, corrections Phoenix intégrées)

## 4. Fate of Organic Material During Ablation: A Reactive-Transport Approach

The second step of the framework models the thermal degradation of organic
matter along representative re-entry trajectories. We frame this as a
chemical-kinetics problem, transferring reaction–diffusion modelling tools
developed for closed ecological life-support systems to the re-entry
environment. As a minimal, order-of-magnitude description, the fractional
survival χ(t) of organic material follows a first-order Arrhenius degradation:

dχ/dt = −A · exp(−Ea / (R · T(t))) · χ   (2)

integrated along the temperature history T(t) at the shielded location of the
material. For organic matter (proxied by cellulose), we use Ea = 238 kJ mol⁻¹
and A = 10¹³ s⁻¹ [18]. For viable organisms, we use the standard thermal-
inactivation parameters of bacterial spores (D₁₂₁ = 18 s, z = 10 °C for wet
heat; D₁₆₀ = 90 s, z = 20 °C for dry heat; [19]), recast in Arrhenius form.
Dry heat is the relevant regime for desiccated surface biofilms, which are
~10³ times more heat-resistant than hydrated cells [10]; wet heat provides a
conservative lower bound on survival.

The temperature history combines a surface temperature set by radiative
equilibrium with a Gaussian heat-flux pulse (peak flux q_peak = 100–500 kW m⁻²,
duration ~30 s, consistent with the few-seconds to ~1 min heating of
re-entering objects [16]) and a quasi-steady interior estimate at shielding
depth d, combining exponential attenuation over the thermal penetration depth
δ = √(ατ), a finite heat-up time d²/(π²α), and an adiabatic energy cap
T_int ≤ T₀ + Q_pulse/(ρcₚ·d). The model is deliberately conservative: the
interior peak temperature is taken as the minimum of the penetration estimate
and the energy cap, both upper bounds on the true peak temperature (the cap
neglects surface re-radiation and ablation losses). The reported survival
fractions are therefore lower bounds. Shielding — the internal location of the
material within the object — is the primary control on survival; fragmentation,
which redistributes material among fragments with different ballistic
coefficients, is not modelled explicitly but is encoded statistically in the
survivability factor S_i of Eq. 1.

Figure 2 shows the computed surviving fractions over the (q_peak, d) parameter
space for a stainless-steel shield. Organic matter survives (S > 0.5) behind
~2–4 mm of shielding across the whole flux range, whereas viable spores require
~6–18 mm depending on the hydration regime and the material (titanium, more
diffusive, requires ~4–5 mm more than stainless steel in the dry regime; in the
wet regime, the titanium threshold exceeds the 20 mm explored here). The
kinetic (D/z) viability threshold and the purely thermal criterion of ≤ 100 °C
[9] yield consistent shielding boundaries — as expected, since both encode the
same spore thermal sensitivity near 100–121 °C. These thresholds are
qualitatively consistent with the experimental record: sounding-rocket entries
at 1.2 km s⁻¹ (~145 °C) leave 1–4 % of surface spores viable, whereas full
orbital entries at 7.7 km s⁻¹ (STONE) leave no survivors behind 2 cm of rock
[16], and centimetre-to-decimetre-scale shielding keeps ejecta interiors below
100 °C in lithopanspermia scenarios [9].

The central result is not the absolute value of the thresholds — sensitive to
the (large) uncertainty in the kinetic parameters and to the simplified thermal
model — but their robust hierarchy: organic matter survives with a few
millimetres of shielding, whereas viable organisms require an order of
centimetre, a factor of 3–5 insensitive to A and Ea because survival is a
near-step function of peak temperature. The surviving fraction S_i of Eq. 1 is
therefore controlled primarily by the internal location of the material within
the re-entering object, and only secondarily by the bulk trajectory. A
spatially resolved (1-D) reactive-transport extension, including fragmentation
and oxidative chemistry, is under development.

**Figure 2.** Surviving fractions as functions of peak heat flux and shielding
thickness (stainless steel), computed from the 0-D Arrhenius model (Eq. 2) with
a conservative quasi-steady thermal model. (a) Survival of organic matter
(cellulose kinetics [18]). (b) Survival of viable spores (wet-heat D/z kinetics
[19], conservative bound; dashed line: thermal viability criterion of 100 °C
[9]). The model is illustrative and order-of-magnitude only.
