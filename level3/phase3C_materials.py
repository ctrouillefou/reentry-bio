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
tnp.KINETICS['kapton'] = {'mode': 'arrhenius', 'Ea': 350e3, 'A': 1e18,
                          'src': 'Lua & Su 2006, Table 3 (isothermal R2/R3) — proxy 1er ordre (ordre réel 2,18)'}
tnp.KINETICS['epoxy']  = {'mode': 'arrhenius', 'Ea': 200e3, 'A': 1e14,
                          'src': 'Chen et al. 1996 / Qiao et al. 2020 (plage) — EXPLORATOIRE'}

print("=== 3C-a : blindage polymère, spores humides, ε=0,8 (nx=400, dt=0,05) ===")
print("  Convergence en épaisseur de domaine (revue GPT2001) :")
print(f"  {'shield':>8} {'q':>6} " + " ".join(f"{'L='+str(int(L*1e3))+'mm':>9}" for L in (0.01, 0.02, 0.04)))
rows = []
for sh in ('Kapton', 'Epoxy'):
    for q in (3e5, 5e5):
        vals = []
        for L in (0.01, 0.02, 0.04):
            r = tnp.solve(q, sh, 'wet', eps=0.8, L=L, nx=400, dt=0.05)
            vals.append(None if r['d50'] is None else r['d50']*1e3)
        print(f"  {sh:>8} {q/1e3:6.0f} " + " ".join(f"{v:9.2f}" if v is not None else "       NA" for v in vals))
        rows.append([sh, q/1e3] + vals)
print("  Lecture : la comparaison matériaux utilise L=20 mm (convergé).")

print("\n=== 3C-b : pyrolyse Kapton/époxy (matière organique) derrière SS/Ti, q=300/500 ===")
print(f"  {'kin':>8} {'shield':>7} {'d50 q=300':>10} {'d50 q=500':>10}")
for kin in ('kapton', 'epoxy'):
    for sh in ('SS', 'Ti'):
        vals = []
        for q in (3e5, 5e5):
            r = tnp.solve(q, sh, kin, eps=0.8, L=0.06, nx=400, dt=0.1)
            vals.append(None if r['d50'] is None else r['d50']*1e3)
        print(f"  {kin:>8} {sh:>7} " + " ".join(f"{v:10.2f}" if v is not None else "        NA" for v in vals))
        rows.append([kin, sh] + vals)

with open(OUT / 'phase3C_materials.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['case', 'mat', 'val1', 'val2', 'val3'])
    for r in rows:
        if len(r) == 5:
            w.writerow(['shield', r[0], r[1], r[2], r[3]])
        else:
            w.writerow(['organic', r[0], r[1], r[2], r[3]])
print(f"\n-> {OUT}/phase3C_materials.csv")
