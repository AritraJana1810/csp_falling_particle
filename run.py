"""
End-to-end falling-particle CSP analysis for the ME597 ethane-cracker project.

    python run.py            -> baseline, scenarios, sensitivities, figures, results.json

Pipeline (per case):
  1. Van Horn TMY (NSRDB) + solar position; repo hourly load.
  2. SolarPILOT field layout at a receiver design power -> hourly optical efficiency.
  3. Hourly aperture flux -> receiver efficiency from the [M22] correlation.
  4. Pinch-based particle cold temperature and heat-exchanger UA.
  5. Linearise component costs at the current design, solve the Pyomo LP.
  6. Move the SolarPILOT design power / storage reference to the LP optimum; repeat.
"""
import copy, json, os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from params import P
from weather import load_nsrdb_tmy
from field import run_solarpilot, FieldEfficiency
from components import (receiver_efficiency, tower_cost, storage_costs, particle_kg_per_MWh,
                        hx_UA_per_MW, c_hx_per_m2, mean_cp, G)
import thermal
from csp_model import build_model, solve, extract

WEATHER = os.path.join(HERE, "data", "vanhorn_tmy.csv")
LOAD = os.path.join(HERE, "data", "ethane_cracker_pilot_load_8760.csv")
_SP_CACHE = {}


def solarpilot_cached(q, p):
    key = (round(q, 2), p["c_hel"], p.get("helio_size_m"), p["helio_slope_err"],
           p["helio_reflectance"], p["c_fpr_per_m2"])
    if key not in _SP_CACHE:
        _SP_CACHE[key] = run_solarpilot(WEATHER, q, p)
    return _SP_CACHE[key]


def thermal_design(p, serve):
    """Particle cold temperature and HX UA for the duty the particles serve."""
    if serve == "preheat":
        comp, Q, lo, hi = thermal.preheat_cold_composite, thermal.Q_PREHEAT_KW, 60.0, 650.0
    else:  # whole furnace
        comp, Q, lo, hi = (thermal.furnace_cold_composite,
                           thermal.Q_PREHEAT_KW + thermal.Q_RADIANT_KW, 60.0, 850.0)
    Tc, _ = thermal.min_particle_cold_T(p["T_hot"], p["dT_min"], Q=Q, T_proc_out=hi,
                                        composite=comp)
    if Tc is None:
        raise ValueError(f"T_hot={p['T_hot']} C cannot serve '{serve}' with dT_min={p['dT_min']} K")
    if p.get("T_cold_override"):
        Tc = max(Tc, p["T_cold_override"])
    UA = hx_UA_per_MW(p["T_hot"], Tc, comp, Q, lo, hi)
    return Tc, UA


def analyze(p, serve="preheat", min_solar_frac=None, q_design=10.0, max_iter=6, verbose=True):
    w, meta = load_nsrdb_tmy(WEATHER)
    load = pd.read_csv(LOAD)
    demand_total = load["total_MWth"].values
    demand_csp = load["preheat_MWth"].values if serve == "preheat" else demand_total

    Tc, UA_per_MW = thermal_design(p, serve)
    Th = p["T_hot"]
    cpm = mean_cp(Tc, Th)
    kg_per_MWh = particle_kg_per_MWh(Th, Tc)
    kgps_per_MW = 1e6 / (cpm * (Th - Tc))            # particle flow per MW_t
    ind = 1.0 + p["contingency"] + p["construction"]
    crf = p["crf"]
    E_ref = 50.0
    hist = []
    for it in range(max_iter):
        sp = solarpilot_cached(q_design, p)
        fe = FieldEfficiency(sp["opteff_table"])
        eta_f = fe(w["azimuth_N"].values, w["zenith"].values)
        A_ap_per_m2 = sp["rec_height_m"] * sp["rec_width_m"] / sp["area_sf_m2"]  # fixed concentration
        flux = eta_f * w["DNI"].values / 1e6 / A_ap_per_m2                      # MW/m2 at aperture
        eta_r = receiver_efficiency(flux, w["Wind Speed"].values, w["Wind Direction"].values,
                                    p["rec_corr"])
        ok = (w["DNI"].values >= p["dni_min"]) & (w["Wind Speed"].values <= p["wind_max"])
        coeff = np.where(ok, eta_f * eta_r * w["DNI"].values / 1e6, 0.0)       # MW per m2 mirror

        land_per_m2 = sp["land_area_acre"] * 4046.856 / sp["area_sf_m2"]
        helio_each = sp["helio_w"] * sp["helio_h"] * 0.97
        c_tower = tower_cost(sp["h_tower_m"], sp["rec_height_m"], helio_each, p)
        st = storage_costs(E_ref, Th, Tc, p)
        H_lift = sp["h_tower_m"] + sp["rec_height_m"]

        per_m2 = p["c_hel"] + p["c_prep"] + p["c_land"] * land_per_m2 + p["c_fpr_per_m2"] * A_ap_per_m2
        per_MW_rec = p["c_lift"] * H_lift * kgps_per_MW
        per_MWh_st = (st["cost_bins"] + st["cost_particles"]) / E_ref
        per_MW_hx = (c_hx_per_m2(Th, p) * UA_per_MW * 1000 / p["U_hx"]
                     + 2 * p["c_lift"] * p["h_lift_extra"] * kgps_per_MW)   # HX + cold-bin lifts
        op_hours = float(ok.sum())
        k = dict(
            ann_per_m2=crf * ind * per_m2, ann_per_MW_rec=crf * ind * per_MW_rec,
            ann_per_MWh_st=crf * ind * per_MWh_st, ann_per_MW_hx=crf * ind * per_MW_hx,
            ann_fixed=crf * ind * c_tower,
            opex_per_m2=p["track_kWe_per_m2"] / 1000 * op_hours * p["elec_price"],
            opex_per_MWh_rec=p["elec_price"] * G * H_lift / (p["eta_lift"] * cpm * (Th - Tc)),
            opex_per_MWh_dis=(p["elec_price"] * G * 2 * p["h_lift_extra"] / (p["eta_lift"] * cpm * (Th - Tc))
                              + p["vom_per_MWh"] * p["eta_hx"]),
            ann_gas_per_MW=p["gas_capex"] * crf,
            gas_per_MWh=(p["fuel_cost"] + p["carbon_price"] * p["co2_kg_per_mmbtu"] / 1000 * 3.412142)
                        / p["gas_eff"],
            loss_frac_per_h=st["loss_MW"] / E_ref, eta_hx=p["eta_hx"])
        # fixed O&M applied to installed CSP cost (A, Qrec, Es, Qhx and tower)
        f = p["fom_frac"] / crf
        for kk in ("ann_per_m2", "ann_per_MW_rec", "ann_per_MWh_st", "ann_per_MW_hx", "ann_fixed"):
            k[kk] *= (1 + f)

        m = build_model(demand_total, demand_csp, coeff, k, min_solar_frac)
        solve(m)
        r = extract(m)
        A_opt = r["A"]
        hist.append(dict(it=it, q_design=q_design, A_sp=sp["area_sf_m2"], A_opt=A_opt,
                         E_ref=E_ref, Es=r["Es"], cost=r["cost"]))
        if verbose:
            print(f"  it{it}: q_design={q_design:.2f} MW, SolarPILOT A={sp['area_sf_m2']:.0f} m2, "
                  f"LP A={A_opt:.0f} m2, Es={r['Es']:.1f} MWh, cost=${r['cost']:,.0f}")
        if A_opt < 1.0:   # LP chose no solar
            break
        conv = abs(A_opt / sp["area_sf_m2"] - 1) < 0.05 and abs(r["Es"] / E_ref - 1) < 0.05
        if conv:
            break
        q_design = max(0.5, q_design * A_opt / sp["area_sf_m2"])
        E_ref = max(1.0, r["Es"])

    # ---- reporting ----
    delivered = p["eta_hx"] * r["q_dis"]
    annual_demand = float(demand_total.sum())
    fuel_MWh = r["gas"].sum() / p["gas_eff"]
    co2_t = fuel_MWh * 3.412142 * p["co2_kg_per_mmbtu"] / 1000
    gas_only_fuel = annual_demand / p["gas_eff"]
    gas_only_cost = p["gas_capex"] * crf * demand_total.max() + gas_only_fuel * k["gas_per_MWh"] * p["gas_eff"]
    capex_direct = (per_m2 * r["A"] + per_MW_rec * r["Qrec"] + per_MWh_st * r["Es"]
                    + per_MW_hx * r["Qhx"] + c_tower) if r["A"] > 1 else 0.0
    solar_MWh = delivered.sum()
    out = dict(
        serve=serve, T_hot=Th, T_cold=Tc, cp_mean=cpm, UA_kW_K_per_MW=UA_per_MW,
        A_m2=r["A"], Qrec_MW=r["Qrec"], Es_MWh=r["Es"], Qhx_MW=r["Qhx"], Ggas_MW=r["Ggas"],
        storage_hours_of_preheat=r["Es"] / thermal.Q_PREHEAT_KW * 1000,
        n_helio_est=r["A"] / helio_each if r["A"] > 1 else 0,
        tower_m=sp["h_tower_m"], aperture_m2=sp["rec_height_m"] * sp["rec_width_m"],
        concentration=1 / A_ap_per_m2,
        built=bool(r["A"] > 1 and (min_solar_frac is not None or r["cost"] < gas_only_cost)),
        annual_cost=r["cost"] if r["A"] > 1 else gas_only_cost,
        lcoh_total=(r["cost"] if r["A"] > 1 else gas_only_cost) / annual_demand,
        lp_cost_with_tower=r["cost"],
        gas_only_cost=gas_only_cost, gas_only_lcoh=gas_only_cost / annual_demand,
        solar_MWh=solar_MWh, solar_frac_total=solar_MWh / annual_demand,
        solar_frac_csp_duty=solar_MWh / demand_csp.sum(),
        # CSP cost of heat: annualised CSP capex + fixed O&M + CSP opex per MWh delivered
        # (gas burner capex and fuel are in gas_cost, not here)
        csp_lcoh=(r["annual_capex"] + r["opex"]) / solar_MWh if solar_MWh > 1 else None,
        capex_direct=capex_direct, capex_installed=capex_direct * ind,
        co2_t=co2_t, co2_gas_only_t=gas_only_fuel * 3.412142 * p["co2_kg_per_mmbtu"] / 1000,
        field_eff_dni_weighted=float((eta_f * w["DNI"]).sum() / w["DNI"].sum()),
        annual_dni_kwh_m2=float(w["DNI"].sum() / 1000),
        cost_breakdown_direct=dict(
            field=per_m2 * r["A"], receiver_lift=per_MW_rec * r["Qrec"],
            storage=per_MWh_st * r["Es"], hx=per_MW_hx * r["Qhx"], tower=c_tower if r["A"] > 1 else 0),
        unit_costs=dict(per_m2=per_m2, per_MW_rec=per_MW_rec, per_MWh_st=per_MWh_st,
                        per_MW_hx=per_MW_hx, tower=c_tower, c_hx_per_m2=c_hx_per_m2(Th, p)),
        k=k, iterations=hist,
        hourly=dict(q_rec=r["q_rec"], q_dis=r["q_dis"], e=r["e"], gas=r["gas"],
                    coeff=coeff, eta_f=eta_f, eta_r=eta_r, dni=w["DNI"].values,
                    demand_total=demand_total, demand_csp=demand_csp),
    )
    # energy-weighted receiver efficiency (weight by incident power per m2)
    inc = np.where(ok, eta_f * w["DNI"].values, 0.0)
    out["rec_eff_energy_weighted"] = float((eta_r * inc).sum() / inc.sum())
    return out
