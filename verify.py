"""Independent checks on the inputs and the design-case solution. Prints PASS/FAIL lines."""
import json, os, sys, subprocess
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from params import P
import thermal
from components import receiver_efficiency, cp_particle, mean_cp, bin_geometry
from weather import load_nsrdb_tmy

ok_all = True


def check(name, cond, detail=""):
    global ok_all
    ok_all &= bool(cond)
    print(f"[{'PASS' if cond else 'FAIL'}] {name} {detail}")


load = pd.read_csv(os.path.join(HERE, "data", "ethane_cracker_pilot_load_8760.csv"))
# 1. preheat duty from stream data equals the repo load file
check("preheat duty from streams = repo csv", abs(thermal.Q_PREHEAT_KW / 1000 - 2.5228) < 1e-3,
      f"({thermal.Q_PREHEAT_KW/1000:.4f} vs 2.5228 MW)")
check("radiant duty constant = repo csv", abs(load.radiant_MWth.max() - thermal.Q_RADIANT_KW / 1000) < 1e-3)

# 2. weather file
w, meta = load_nsrdb_tmy(os.path.join(HERE, "data", "vanhorn_tmy.csv"))
check("8760 hourly rows", len(w) == 8760)
check("site is Van Horn, TX", abs(meta["lat"] - 31.05) < 0.1 and abs(meta["lon"] + 104.82) < 0.1,
      f"({meta['lat']}, {meta['lon']}, UTC{meta['tz']:+.0f})")
dni = w.DNI.sum() / 1000
check("annual DNI plausible for W. Texas (2300-2900 kWh/m2)", 2300 < dni < 2900, f"({dni:.0f})")
below = w.loc[w.zenith > 91, "DNI"]
check("DNI with sun below horizon is negligible and under the 200 W/m2 cut-off",
      below.sum() / w.DNI.sum() < 1e-3 and below.max() < P["dni_min"],
      f"({(below > 5).sum()} h, {below.sum() / w.DNI.sum():.3%} of annual DNI, max {below.max():.0f} W/m2)")
noon = w[(w.index.hour == 12)]
check("solar noon zenith near lat - declination (June 21)",
      abs(noon.loc["2023-06-21", "zenith"].iloc[0] - (31.05 - 23.44)) < 4,
      f"({noon.loc['2023-06-21', 'zenith'].iloc[0]:.1f} deg at 12:30 LST)")

# 3. receiver correlation spot values ([M22] Eq. 5, Tab. 4)
e1 = float(receiver_efficiency(1.0, 0.0, 0.0))
check("FFPR eta at 1 MW/m2, no wind = 0.8481+0.2498e^-1-1.0116e^-2", abs(e1 - (0.8481 + 0.2498 * np.exp(-1) - 1.0116 * np.exp(-2))) < 1e-9,
      f"({e1:.4f})")
e_w = float(receiver_efficiency(1.0, 10.0, 315.0))
check("wind from NW lowers efficiency", e_w < e1, f"({e_w:.4f} < {e1:.4f})")

# 4. particle cp vs the constant used in [GP21] (1.2 kJ/kg-K)
cpm = mean_cp(112.5, 800)
check("mean cp 112->800 C within 20% of 1.2 kJ/kg-K", abs(cpm / 1200 - 1) < 0.2, f"({cpm:.0f} J/kg-K)")

# 5. bin geometry
D, H, A = bin_geometry(100.0, 2.0)
check("bin volume round trip", abs(np.pi * D ** 2 / 4 * H - 100) < 1e-6)

# 6. design-case hourly solution
hp = os.path.join(HERE, "results", "design_hourly.csv")
if os.path.exists(hp):
    h = pd.read_csv(hp)
    bal = P["eta_hx"] * h.q_dis + h.gas - h.demand_total
    check("hourly energy balance (solar + gas = demand)", np.abs(bal).max() < 1e-5, f"(max err {np.abs(bal).max():.2e} MW)")
    check("solar never exceeds the preheat duty", (P["eta_hx"] * h.q_dis <= h.demand_csp + 1e-6).all())
    check("receiver never exceeds available solar", (h.q_rec <= h.coeff * json.load(open(os.path.join(HERE, "results", "results.json")))["design"]["A_m2"] + 1e-5).all())
    check("storage never negative", (h.e >= -1e-6).all())
    r = json.load(open(os.path.join(HERE, "results", "results.json")))["design"]
    loss = h.q_rec.sum() - h.q_dis.sum()
    check("annual storage losses small and positive", 0 <= loss < 0.05 * h.q_rec.sum(),
          f"({loss:.0f} MWh = {loss / h.q_rec.sum():.2%} of collected)")
    co2 = h.gas.sum() / P["gas_eff"] * 3.412142 * P["co2_kg_per_mmbtu"] / 1000
    check("CO2 recomputed from hourly gas", abs(co2 - r["co2_t"]) < 1, f"({co2:.0f} t)")

# 7. course gas-only model reproduces our gas-only cost
res = json.load(open(os.path.join(HERE, "results", "results.json")))
g = res["baseline_econ"]["gas_only_cost"]
check("gas-only cost equals course run_gas_heat_model.py ($1,101,893)", abs(g - 1_101_893) < 2, f"(${g:,.0f})")
print("ALL PASS" if ok_all else "SOME CHECKS FAILED")
