"""Run every case for the report and save results/results.json (+ hourly for the design case)."""
import copy, json, os, sys, time
from multiprocessing import Pool
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from params import P
from run import analyze

OUT = os.path.join(HERE, "results")
os.makedirs(OUT, exist_ok=True)
load = pd.read_csv(os.path.join(HERE, "data", "ethane_cracker_pilot_load_8760.csv"))
PREHEAT_SHARE = load.preheat_MWth.sum() / load.total_MWth.sum()
SF_DESIGN = 0.30   # design case: 30 % of total heat (~88 % of the preheat duty)


def case(args):
    name, overrides, kw = args
    p = copy.deepcopy(P)
    p.update(overrides)
    t = time.time()
    try:
        o = analyze(p, verbose=False, **kw)
    except Exception as e:
        return name, dict(error=str(e), overrides=overrides, kw=kw)
    hourly = o.pop("hourly")
    o.pop("k")
    o["overrides"], o["kw"], o["runtime_s"] = overrides, kw, time.time() - t
    o = json.loads(json.dumps(o, default=float))
    if name == "design":
        pd.DataFrame(hourly).to_csv(os.path.join(OUT, "design_hourly.csv"), index=False)
    print(f"{name}: built={o.get('built')} SF={o['solar_frac_total']:.3f} "
          f"LCOH_total={o['lcoh_total']:.2f} CSP_LCOH={o['csp_lcoh']} ({o['runtime_s']:.0f}s)",
          flush=True)
    return name, o


def main():
    cases = [("baseline_econ", {}, {}), ("design", {}, dict(min_solar_frac=SF_DESIGN))]
    for sf in [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.32, round(0.98 * PREHEAT_SHARE, 3)]:
        cases.append((f"sf_{sf}", {}, dict(min_solar_frac=sf)))
    for cprice in [100, 200, 300, 400, 500, 700]:
        cases.append((f"carbon_{cprice}", dict(carbon_price=cprice), {}))
    sens = {
        "c_hel": (50.0, 127.0),
        "c_hx_quad": (0.0, None),      # low: flat 1000 $/m2 HX
        "U_hx": (300.0, 50.0),
        "tower_fixed": (1.5e6, 4.5e6),
        "c_fpr_per_m2": (18_700.0, 56_100.0),
        "crf": (0.0806, 0.1102),
        "rec_corr": ("MFPR", None),
        "c_particle": (0.5, 2.0),
        "c_bin": (615.0, 1845.0),
        "dT_min": (25.0, 100.0),
        "elec_price": (40.0, 100.0),
        "fom_frac": (None, 0.02),
        "helio_size_m": (6.0, None),
    }
    for key, (lo, hi) in sens.items():
        for tag, val in (("lo", lo), ("hi", hi)):
            if val is not None:
                cases.append((f"sens_{key}_{tag}", {key: val}, dict(min_solar_frac=SF_DESIGN)))
    # exploratory: 1000 C particles serving the whole furnace (preheat + radiant)
    cases.append(("full_furnace_1000C", dict(T_hot=1000.0), dict(serve="full", min_solar_frac=0.50)))
    cases.append(("full_furnace_1000C_econ", dict(T_hot=1000.0), dict(serve="full")))
    # 775 C (Gen3 target outlet) preheat case
    cases.append(("preheat_775C", dict(T_hot=775.0), dict(min_solar_frac=SF_DESIGN)))

    with Pool(4) as pool:
        res = dict(pool.map(case, cases, chunksize=1))
    res["_meta"] = dict(preheat_share=PREHEAT_SHARE, sf_design=SF_DESIGN, params=P)
    json.dump(res, open(os.path.join(OUT, "results.json"), "w"), indent=1, default=float)
    print("saved", len(cases), "cases")


if __name__ == "__main__":
    main()
