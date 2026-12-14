import copy, json
from run import analyze
from params import P
out={}
p=copy.deepcopy(P); p.update(c_hx_quad=0.0, U_hx=300.0, dT_min=100.0, tower_fixed=1.5e6, helio_size_m=6.0, rec_corr="MFPR", c_hel=50.0)
for name,kw in [("optimistic_sf30",dict(min_solar_frac=0.30)),("optimistic_econ",{})]:
    o=analyze(p,verbose=True,**kw); o.pop('hourly'); o.pop('k')
    out[name]=json.loads(json.dumps(o,default=float))
    print(name, o['built'], o['solar_frac_total'], o['lcoh_total'], o['csp_lcoh'], o['capex_installed'])
# carbon breakeven in optimistic case
for c in [50,100,150]:
    q=copy.deepcopy(p); q['carbon_price']=c
    o=analyze(q,verbose=False); print('opt carbon',c,o['built'],round(o['solar_frac_total'],3),round(o['lcoh_total'],2),round(o['gas_only_lcoh'],2), round(o['lp_cost_with_tower']/63464.67,2))
    o.pop('hourly'); o.pop('k'); out[f'optimistic_carbon_{c}']=json.loads(json.dumps(o,default=float))
json.dump(out,open('results/optimistic.json','w'),indent=1)
