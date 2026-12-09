#!/usr/bin/env python3
# ============================================================================
# Phase 3C — Kapton et époxy (conventions v2.3)
#   (a) blindage polymère : d50 spores humides derrière Kapton / époxy
#   (b) matière organique : cinétiques de pyrolyse Kapton / époxy derrière
#       blindages SS/Ti — le proxy cellulose devient paramétrable
# Propriétés thermiques constantes (valeurs fabricant/littérature) ;
# cinétiques EXPLORATOIRES (Lua & Su 2006 pour Kapton ; valeurs des tables à
# confirmer sur le PDF — statut « exploratoire », pas « prédiction validée »).
# ============================================================================
import sys, csv
import numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'level2_v2'))
import thermal_1d_np as tnp

OUT = Path(__file__).parent / 'outputs'
OUT.mkdir(exist_ok=True)

tnp.MATERIALS['Kapton'] = {'k': 0.12,  'rho_cp': 1.55e6, 'alpha': 7.7e-8,
                           'name': 'Kapton polyimide (100HN)'}
tnp.MATERIALS['Epoxy']  = {'k': 0.30,  'rho_cp': 1.56e6, 'alpha': 1.9e-7,
                           'name': 'Epoxy resin (generic)'}
tnp.KINETICS['kapton'] = {'mode': 'arrhenius', 'Ea': 220e3, 'A': 1e14,
                          'src': 'Lua & Su 2006, PDS 91:144-153 — nominal EXPLORATOIRE (valeurs PDF à confirmer)'}
tnp.KINETICS['epoxy']  = {'mode': 'arrhenius', 'Ea': 170e3, 'A': 1e11,
                          'src': 'littérature feu — EXPLORATOIRE'}

print("=== 3C-a : blindage polymère, spores humides, ε=0,8 (L=10 mm, nx=400, dt=0,05) ===")
rows = []
print(f"  {'shield':>8} {'d50 q=300':>10} {'d50 q=500':>10} {'Ts_max q=300':>12} {'E_rad/E_abs':>11}")
for sh in ('Kapton', 'Epoxy'):
    vals = []
    r300 = None
    for q in (3e5, 5e5):
        r = tnp.solve(q, sh, 'wet', eps=0.8, L=0.01, nx=400, dt=0.05)
        vals.append(None if r['d50'] is None else r['d50']*1e3)
        if q == 3e5:
            r300 = r
    print(f"  {sh:>8} " + " ".join(f"{v:10.2f}" if v is not None else "        NA" for v in vals)
          + f"  {r300['Ts_max']:12.0f} {r300['E_rad']/r300['E_abs']:11.4f}")
    rows.append([sh] + vals + [round(r300['Ts_max'], 1),
                               round(r300['E_rad']/r300['E_abs'], 4)])

print("\n=== 3C-b : pyrolyse Kapton/époxy (matière organique) derrière SS/Ti, q=300/500 ===")
print("  (d50 du matériau organique = profondeur de blindage requise)")
print(f"  {'kin':>8} {'shield':>7} {'d50 q=300':>10} {'d50 q=500':>10}")
for kin in ('kapton', 'epoxy'):
    for sh in ('SS', 'Ti'):
        vals = []
        for q in (3e5, 5e5):
            r = tnp.solve(q, sh, kin, eps=0.8, L=0.06, nx=400, dt=0.1)
            vals.append(None if r['d50'] is None else r['d50']*1e3)
        print(f"  {kin:>8} {sh:>7} " + " ".join(f"{v:10.2f}" if v is not None else "        NA" for v in vals))
        rows.append([kin, sh] + vals + [np.nan, np.nan])

with open(OUT / 'phase3C_materials.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['case', 'shield_or_kin', 'd50_q300_mm', 'd50_q500_mm',
                'Ts_max_q300_K', 'Erad_over_Eabs'])
    for r in rows:
        w.writerow([('shield' if len(r) == 5 else 'organic'), r[0]] +
                   [None if (v is None or (isinstance(v, float) and np.isnan(v))) else v
                    for v in r[1:]])
print(f"\n-> {OUT}/phase3C_materials.csv")
