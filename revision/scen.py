"""Deterministic scenario analyses requested by the reviewers (structural and scenario uncertainty). Writes .cache/rev/scen.json"""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.join(os.environ['CS_WORKDIR'], '.cache', 'rev'))
from h import *
P0 = m.P0; F = m.F; OUT = {}
hp = ev({}, m.HP); ee = ev({}, m.EE_REF); M = ee['bal']['M']; mrec = ee['mrec']
def row(name, e, h=None, note=''):
    h = h or hp
    r = dict(name=name, lcc_EE=e['lcc'], gwp_EE=e['gwp'], lcc_HP=h['lcc'], gwp_HP=h['gwp'], dlcc=e['lcc'] - h['lcc'], dgwp=e['gwp'] - h['gwp'], note=note)
    print(f"{name:<70} EE {e['lcc']:.2f} / {e['gwp']:.2f}   HP {h['lcc']:.2f} / {h['gwp']:.2f}   d {r['dlcc']:+.2f} / {r['dgwp']:+.2f}"); return r
def ref_cap(p):
    return p['C_ref'] * 1e6 * p['cepci_ratio'] * (p['M_bm'] / p['M_ref']) ** p['n_scale']
rows = []
rows.append(row('Base (reference stack, US-RFC, pH 9.5)', ee))
# ---- M7 hydrogen: amount, energy, credit scenarios, safety capital
h2 = ee['h2_kg']; heat_MJ = ee['flows']['heat']; Eel = ee['flows']['electricity']
OUT['h2'] = dict(h2_t_yr=h2 / 1000, h2_kg_per_kg=h2 / mrec, h2_mol_per_kg=h2 / mrec / 2.016e-3, h2_LHV_MWh_yr=h2 * 33.33 / 1000,
                 elec_MWh_yr=Eel / 1000, heat_demand_MWh_yr=heat_MJ / 3600, LHV_share_of_electricity=h2 * 33.33 / Eel)
print('H2', OUT['h2'])
def ee_with(over=None, d=None, safety=0.0, h2_heat=False, eta_burn=0.85):
    """safety: extra capital as a share of the cell section capital (stack + rectifier + cell BoP), added through c_eebop_frac."""
    p = dict(B); p.update(over or {}); d = d or m.EE_REF
    o = m.run(p, d)
    if h2_heat:
        sub = min(o['h2_kg'] * 120.0 * eta_burn, o['flows']['heat'])          # MJ/yr of natural-gas heat displaced
        p['q_leach'] = (o['flows']['heat'] - sub) / o['bal']['M']
    if safety:
        cs = o['cap']['stack'] + o['cap']['rectifier'] + o['cap']['cell_bop']
        p['c_eebop_frac'] = p.get('c_eebop_frac', P0['c_eebop_frac']) + safety * cs / ref_cap(dict(P0, **p))
    return m.run(p, d)
for s in (0.05, 0.10, 0.20):
    rows.append(row(f'H2 safety (ATEX/NFPA zoning, H2/O2 crossover monitoring, venting): +{int(s*100)}% of cell-section capital', ee_with(safety=s)))
rows.append(row('H2 burned for leach heat (85% of LHV), with +10% cell-section capital for H2 handling and safety', ee_with(safety=0.10, h2_heat=True)))
rows.append(row('H2 sold at 1.5 USD/kg, with +20% cell-section capital for purification, compression and safety', ee_with(d=dict(m.EE_REF, sell_h2=True), safety=0.20)))
o = ee_with(h2_heat=True); OUT['h2']['heat_displaced_share'] = 1 - o['flows']['heat'] / heat_MJ
# ---- M8 acid recycle, water, sulfate, sodium and lithium balances (per year and per kg metal)
b = ee['bal']; V = b['V']; nOH = b['nOH']
regen_mol = nOH / 2.0; acid_leach_kg = b['acid']; acid_buy_EE = ee['flows']['h2so4']; acid_buy_HP = hp['flows']['h2so4']
OUT['acid'] = dict(leachate_m3_yr=V, regen_H2SO4_t_yr=regen_mol * 98.079 / 1e6, regen_conc_if_anolyte_eq_leachate_molL=regen_mol / (V * 1000),
                   leach_acid_t_yr=acid_leach_kg / 1000, leach_acid_conc_molL=acid_leach_kg / 98.079 / (V), acid_bought_EE_t=acid_buy_EE / 1000, acid_bought_HP_t=acid_buy_HP / 1000,
                   r_acid=P0['r_acid'])
print('acid', OUT['acid'])
# sodium: HP NaOH and sodium sulfate; EE with Li2CO3 recovery by soda ash
eL = ev({}, dict(m.EE_REF, li_rec=True)); hL = ev({}, dict(m.HP, li_rec=True))
na_HP = hp['flows']['naoh'] / 1.02 / 39.997 * 1000          # mol Na/yr (stoichiometric part)
na_EE_li = eL['flows']['soda'] / 105.99 * 1000 * 2         # mol Na/yr from soda ash
OUT['sodium'] = dict(Na_HP_kmol_yr=na_HP / 1000, Na_EE_with_Li2CO3_kmol_yr=na_EE_li / 1000, ratio=na_EE_li / na_HP, soda_t_yr=eL['flows']['soda'] / 1000,
                     li2co3_t_yr=eL['flows']['li2co3'] / 1000, na2so4_HP_t_yr=hp['flows']['na2so4_out'] / 1000)
print('sodium', OUT['sodium'])
# lithium: dissolved, to Li2CO3, remaining in barren liquor
li_dis = b['dis']['Li']; li_rec = eL['flows']['li2co3'] / 73.89 * 2 * 6.94
OUT['lithium'] = dict(Li_dissolved_t_yr=li_dis / 1000, Li_in_Li2CO3_t_yr=li_rec / 1000, Li_to_purge_t_yr=(li_dis - li_rec) / 1000)
OUT['flows_per_kg'] = dict(EE={k: v / mrec for k, v in ee['flows'].items()}, HP={k: v / mrec for k, v in hp['flows'].items()})
OUT['acid_reuse_sweep'] = [dict(r_acid=r, lcc=ev({'r_acid': r}, m.EE_REF)['lcc'], gwp=ev({'r_acid': r}, m.EE_REF)['gwp']) for r in (0.0, 0.4, 0.7, 0.95)]
print('acid reuse sweep', OUT['acid_reuse_sweep'])
# evaporation to concentrate regenerated acid: energy to remove water (steam, 2.6 MJ/kg water, my pick) if anolyte acid must be brought to leach strength
def r_acid_parity():
    lo, hi = 0.0, 0.95
    f = lambda r: ev({'r_acid': r}, m.EE_REF)['gwp'] - hp['gwp']
    if f(lo) < 0: return 0.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if f(mid) > 0: lo = mid
        else: hi = mid
    return (lo + hi) / 2
OUT['r_acid_gwp_parity'] = r_acid_parity()
def r_acid_cost_parity():
    lo, hi = 0.0, 0.95; f = lambda r: ev({'r_acid': r}, m.EE_REF)['lcc'] - hp['lcc']
    if f(lo) < 0: return 0.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if f(mid) > 0: lo = mid
        else: hi = mid
    return (lo + hi) / 2
OUT['r_acid_lcc_parity'] = r_acid_cost_parity()
print('r_acid parity gwp', OUT['r_acid_gwp_parity'], 'lcc', OUT['r_acid_lcc_parity'])
# ---- M4 configuration: external precipitation tank (capital as HP precipitation section) + descaling downtime
for name, ov, extra_cap, dt in (('External precipitation tank with recirculated catholyte (capital = HP precipitation section)', {}, P0['s_prec'], 0.0),
                                 ('Descaling by polarity reversal / acid wash: 3% downtime', {}, 0.0, 0.03),
                                 ('Descaling: 8% downtime', {}, 0.0, 0.08),
                                 ('External tank + 3% downtime + 5 kWh/t BM recirculation', {'e_bop_ee': P0['e_bop_ee'] + 5}, P0['s_prec'], 0.03)):
    p = dict(ov); p['c_eebop_frac'] = P0['c_eebop_frac'] + extra_cap
    if dt: p['t_op'] = P0['t_op'] * (1 - dt)
    rows.append(row(name, ev(p, m.EE_REF)))
# ---- M4 MHP quality: payables differ for the cell's MHP (LCC is a conversion fee and does not depend on payables; NPV does)
OUT['mhp_quality'] = []
for dp in (-0.05, -0.02, 0.0, 0.02):
    o = ev({'pay_Ni': P0['pay_Ni'] + dp, 'pay_Co': P0['pay_Co'] + dp}, m.EE_REF)
    OUT['mhp_quality'].append(dict(d_payable=dp, npv_EE_MUSD=o['npv'] / 1e6, npv_HP_MUSD=hp['npv'] / 1e6))
print('MHP quality', OUT['mhp_quality'])
def pay_parity():
    lo, hi = -0.3, 0.1; f = lambda x: ev({'pay_Ni': P0['pay_Ni'] + x, 'pay_Co': P0['pay_Co'] + x}, m.EE_REF)['npv'] - hp['npv']
    for _ in range(60):
        mid = (lo + hi) / 2
        if f(mid) > 0: hi = mid
        else: lo = mid
    return (lo + hi) / 2
OUT['payable_penalty_for_npv_parity'] = pay_parity(); print('payable penalty at NPV parity', OUT['payable_penalty_for_npv_parity'])
# ---- M5 oxidative Mn scenario: Mn precipitated as MnO2/MnOOH at 0.97 with H2O2 (1.2 mol/mol Mn), base demand unchanged (2 OH- per Mn)
p = dict(B); p['yield_mode'] = 'fixed'
mn_mol = ev(p, m.EE_REF)['bal']['rec']['Mn'] / 54.938 * 1000
p['h2o2_bm'] = P0['h2o2_bm'] + mn_mol * 1.2 * 34.015 / 1000 / M          # kg H2O2 (100%) per kg BM
eo = m.run(p, m.EE_REF); ho = m.run(p, m.HP)
rows.append(row('Oxidative Mn removal (H2O2, 1.2 mol/mol Mn), Mn yield 0.97', eo, ho))
OUT['mn_ox_h2o2_extra_kg_per_kgBM'] = p['h2o2_bm'] - P0['h2o2_bm']
# ---- M9 NaOH comparator: unit-score factor at climate parity; Na2SO4 crystallisation energy; sodium sulfate sale
naoh_col = lca.IDX['naoh']; U0 = lca.U[:, naoh_col].copy()
def with_naoh(f, fn):
    lca.U[:, naoh_col] = U0 * f
    try: return fn()
    finally: lca.U[:, naoh_col] = U0
lo, hi = 0.0, 2.0
for _ in range(60):
    mid = (lo + hi) / 2
    if with_naoh(mid, lambda: ev({}, m.HP)['gwp']) > ee['gwp']: hi = mid
    else: lo = mid
OUT['naoh_factor_parity'] = (lo + hi) / 2; print('NaOH unit-score factor at climate parity', OUT['naoh_factor_parity'], 'unit score', U0[lca.GWP])
for f in (0.6, 0.8, 1.2):
    rows.append(row(f'NaOH footprint x{f} (allocation / chlor-alkali technology bound)', ee, with_naoh(f, lambda: ev({}, m.HP))))
for e_ in (0.08, 0.3):
    rows.append(row(f'Na2SO4 crystallisation {e_} kWh/kg', ee, ev({'e_na2so4': e_}, m.HP)))
rows.append(row('Na2SO4 sold (net credit 50 USD/t)', ee, ev({'c_na2so4': -50}, m.HP)))
# prospective: NaOH chain decarbonised with the same grid factor (upper bound) vs held at today (as in R2)
sc = {s['id']: s for s in json.load(open(os.path.join(repo, 'data', 'scenarios.json')))}
OUT['prospective'] = []
for hpid, eeid in (('S74', 'S75'), ('S80', 'S81'), ('S86', 'S87'), ('S72', 'S73'), ('S78', 'S79'), ('S84', 'S85')):
    sh, se = sc[hpid], sc[eeid]; gsc = sh['design']['grid_scale']
    e = ev(se['overrides'], se['design']); h0 = ev(sh['overrides'], sh['design']); h1 = with_naoh(gsc, lambda: ev(sh['overrides'], sh['design']))
    OUT['prospective'].append(dict(case=sh['name'], grid_scale=gsc, gwp_EE=e['gwp'], gwp_HP_naoh_today=h0['gwp'], gwp_HP_naoh_scaled=h1['gwp']))
    print('prospective', sh['name'], round(e['gwp'], 2), round(h0['gwp'], 2), round(h1['gwp'], 2))
# ---- M10 marginal emissions: results at grid factors; parity in kg CO2e/kWh
u_rfc = lca.u('el_US-RFC')[lca.GWP]; OUT['grid'] = dict(u_RFC=u_rfc)
for gs in (1.0, 1.11, 1.2, 1.3, 1.5):
    e = ev({}, dict(m.EE_REF, grid_scale=gs)); h = ev({}, dict(m.HP, grid_scale=gs))
    rows.append(row(f'Grid factor x{gs} ({gs*u_rfc:.3f} kg CO2e/kWh; marginal-emission sensitivity)', e, h))
lo, hi = 0.5, 3.0
for _ in range(60):
    mid = (lo + hi) / 2
    if ev({}, dict(m.EE_REF, grid_scale=mid))['gwp'] - ev({}, dict(m.HP, grid_scale=mid))['gwp'] > 0: hi = mid
    else: lo = mid
OUT['grid']['parity_scale_both_on_same_grid'] = (lo + hi) / 2; OUT['grid']['parity_kg_per_kWh'] = (lo + hi) / 2 * u_rfc
print('grid parity (HP also on scaled grid)', OUT['grid'])
OUT['rows'] = rows
json.dump(OUT, open(os.path.join(W, '.cache', 'rev', 'scen.json'), 'w'), default=float)
print('done')
