"""Heliostat field optical efficiency from SolarPILOT (via PySAM).

SolarPILOT (Wagner & Wendelin 2018) lays out and optimizes a field for a given
receiver design power and returns an optical-efficiency table vs. sun position.
Inputs not set here are the SAM defaults of the MSPT-IPH (molten-salt tower,
industrial process heat) configuration shipped with PySAM 8.0.0, so they are
traceable to one source. The optical efficiency includes cosine, shading,
blocking, attenuation, mirror reflectance/soiling and receiver intercept; it does
NOT include receiver absorptance or thermal losses (those are in the receiver
efficiency).
"""
import json
import numpy as np
import PySAM.MsptIph as mi
import PySAM.Solarpilot as sp
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator

SKIP = ("assign", "export", "replace")


def run_solarpilot(weather_file, q_design_mw, p, dni_des=950.0, receiver_type=1):
    d = mi.default("MSPTIPHLCOHCalculator").export()
    flat = {k: v for g in d.values() for k, v in g.items()}
    s = sp.new()
    for n in [a for a in dir(s.SolarPILOT) if not a.startswith("_") and a not in SKIP]:
        if n in flat:
            try:
                setattr(s.SolarPILOT, n, flat[n])
            except Exception:
                pass
    S = s.SolarPILOT
    S.solar_resource_file = weather_file
    S.q_design = q_design_mw
    S.dni_des = dni_des
    S.helio_optical_error = p["helio_slope_err"]   # rad [M22 Tab.5]
    S.helio_reflectance = p["helio_reflectance"]   # 0.95 x 0.95 [M22 Tab.5]
    # receiver losses are handled by the [M22] correlation, so SolarPILOT only
    # computes power entering the aperture (as in [GP21] Tab.5)
    S.rec_hl_perm2 = 0.0
    S.rec_absorptance = 1.0
    # make SolarPILOT's internal geometry optimisation use the same cost models
    S.heliostat_spec_cost = p["c_hel"]
    S.site_spec_cost = p["c_prep"]
    S.land_spec_cost = p["c_land"] * 4046.856      # $/acre
    S.tower_fixed_cost, S.tower_exp = p["tower_fixed"], p["tower_exp"]
    S.rec_ref_cost, S.rec_ref_area, S.rec_cost_exp = p["c_fpr_per_m2"], 1.0, 1.0
    S.contingency_rate = 0.0
    S.csp_pt_sf_fixed_land_area = 0.0   # SAM default (45 acres) is for utility plants
    S.csp_pt_sf_land_overhead_factor = 1.0
    S.sales_tax_frac = 0.0
    S.receiver_type = receiver_type   # 1 = cavity (falling-particle receivers are cavity-type)
    S.is_optimize = 1                 # let SolarPILOT optimise tower/receiver geometry
    S.calc_fluxmaps = 1               # needed for the efficiency table
    S.n_flux_x, S.n_flux_y = 12, 1
    S.rec_aspect = 1.0
    # starting geometry scaled for a ~10 MWt tower (SAM defaults are for ~670 MWt)
    S.h_tower, S.rec_height = 50.0, 5.0
    S.cav_rec_height, S.cav_rec_width = 5.0, 5.0
    if p.get("helio_size_m"):
        S.helio_width = S.helio_height = p["helio_size_m"]
    s.execute()
    o = s.Outputs
    res = dict(q_design_mw=q_design_mw, area_sf_m2=o.area_sf, n_helio=o.number_heliostats,
               h_tower_m=o.h_tower_opt, rec_height_m=o.rec_height_opt,
               rec_width_m=o.cav_rec_aper_width_opt, land_area_acre=o.land_area,
               opteff_table=np.array(o.opteff_table).tolist(),
               helio_reflectance=S.helio_reflectance, rec_absorptance=S.rec_absorptance,
               helio_w=S.helio_width, helio_h=S.helio_height)
    return res


class FieldEfficiency:
    """Interpolate SolarPILOT's table. Table azimuth: 0 = south, east negative
    (checked against pvlib: table point (-109.6 deg, 76.9 deg) is the summer-solstice
    morning sun at Daggett)."""

    def __init__(self, table):
        t = np.asarray(table)
        pts, eta = t[:, :2], t[:, 2]
        self.lin = LinearNDInterpolator(pts, eta)
        self.near = NearestNDInterpolator(pts, eta)
        self.zmax = t[:, 1].max()

    def __call__(self, azimuth_N, zenith):
        az = np.asarray(azimuth_N) - 180.0
        z = np.asarray(zenith)
        e = self.lin(az, z)
        bad = np.isnan(e)
        e[bad] = self.near(az[bad], z[bad])  # outside convex hull (low sun): nearest point
        e[z >= 90.0] = 0.0
        return np.clip(e, 0.0, 1.0)


if __name__ == "__main__":
    import sys
    from params import P
    r = run_solarpilot(sys.argv[1], float(sys.argv[2]), P)
    json.dump(r, open(sys.argv[3], "w"), indent=1)
    print({k: v for k, v in r.items() if k != "opteff_table"})
