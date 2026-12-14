"""
All inputs in one place, each with its source.

Source keys (full references in the report):
  [REPO]   ME597 course repo SolarProcessHeat (Ciez), run_gas_heat_model.py and
           load_profiles/make_cracker_load.py
  [M22]    Mills, Lee, Gonzalez-Portillo, Ho, Albrecht (2022) SAND2022-13437,
           doi:10.2172/1890267
  [GP21]   Gonzalez-Portillo, Albrecht, Ho (2021) Entropy 23(1):76,
           doi:10.3390/e23010076  (the TEA model that [M22] Sec. 7.1 builds on, its ref [19])
  [SAM]    PySAM 8.0.0 default inputs, MSPT-IPH configuration (NREL SAM)
  [EIA]    EIA Electric Power Monthly Table 5.6.A (Nov 2025, Texas industrial)
  [EPA]    EPA Emission Factors for GHG Inventories, Table 1 (Jan 15 2025)
  [ASSUME] my assumption; varied in the sensitivity analysis
"""

P = dict(
    # ---------------- finance & gas backup [REPO] ----------------
    crf=0.094,               # [REPO] 8 %, 25 yr
    fuel_cost=13.65,         # [REPO] $/MWh fuel ($4/MMBtu)
    gas_eff=0.90,            # [REPO]
    gas_capex=200_000,       # [REPO] $/MW burner (placeholder in repo)
    co2_kg_per_mmbtu=53.06,  # [EPA] natural gas, stationary combustion
    carbon_price=0.0,        # $/t CO2, scenario variable

    # ---------------- heliostat field ----------------
    c_hel=75.0,              # $/m2  [GP21 Tab.11], also [M22 p.49] ("kept at 75 $/m2")
    c_prep=10.0,             # $/m2 site preparation [GP21 Tab.11]
    c_land=2.47,             # $/m2 of land [GP21 Tab.11]
    helio_reflectance=0.95 * 0.95,  # mirror reflectivity x soiling [M22 Tab.5]
    helio_slope_err=0.00153, # rad [M22 Tab.5]
    track_kWe_per_m2=0.055 / 144,   # heliostat tracking power [M22 p.49]
    helio_size_m=None,       # None -> SAM default 12.2 m x 12.2 m (2x8 facets, [M22 Tab.5])
    dni_min=200.0,           # W/m2 minimum operating DNI [GP21 Tab.1]
    wind_max=15.65,          # m/s heliostat stow wind speed [GP21 Tab.1]

    # ---------------- receiver & tower ----------------
    c_fpr_per_m2=37_400.0,   # $/m2 of aperture [GP21 Tab.9]
    tower_fixed=3_000_000.0, # $ [GP21 Tab.9] (= SAM default)
    tower_exp=0.0113,        # 1/m [GP21 Tab.9]
    rec_corr="FFPR",         # efficiency correlation, Eq.(5) + Tab.4 of [M22]
    T_hot=800.0,             # C particle receiver outlet [GP21 Tab.7]
    rho_particle=3550.0,     # kg/m3 [GP21 Tab.7]
    solid_frac=0.6,          # max solid volume fraction (bulk packing) [GP21 Tab.7]

    # ---------------- lifts ----------------
    c_lift=58.37,            # $ s/(m kg) [GP21 Tab.9]
    eta_lift=0.80,           # [GP21 Tab.8]
    h_lift_extra=20.0,       # m, lift height for the storage/HX loop [ASSUME]

    # ---------------- storage (two ground bins) ----------------
    c_bin=1230.0,            # $/m2 of bin surface at 600 C, x(1+0.3(T-600)/400) [GP21 Tab.9]
    bin_aspect=2.0,          # height/diameter [GP21 Tab.4]
    bin_R=4.0,               # m2K/W thermal resistance of bin wall [GP21 Tab.4]
    c_particle=1.0,          # $/kg CARBO HSP 40/70 [GP21 Tab.11]
    non_storage_inv=0.05,    # extra inventory fraction [GP21 Tab.11]
    T_amb=20.0,              # C, for bin losses [ASSUME]

    # ---------------- particle-to-process heat exchanger ----------------
    U_hx=100.0,              # W/m2K overall coefficient, particle bed to low-pressure
                             # process gas [ASSUME]; [GP21] computes U from correlations
                             # for sCO2 but reports no number
    c_hx_base=1000.0,        # $/m2 for particle inlet < 600 C [GP21 Tab.9]
    c_hx_quad=0.3,           # $/(m2 C^2) * (T_in-600)^2 above 600 C [GP21 Tab.9]
    eta_hx=0.99,             # HX + piping heat retention [ASSUME]
    dT_min=50.0,             # K minimum approach, particle vs process [ASSUME]

    # ---------------- indirects & O&M ----------------
    contingency=0.10,        # [GP21 Tab.11]
    construction=0.09,       # [GP21 Tab.11]
    fom_frac=0.00714,        # fixed O&M as fraction of installed cost per yr, derived from
                             # [GP21]: 40 $/kWe-yr x 100 MWe / 560 M$ (Tab.11, Tab.12)
    vom_per_MWh=3.0,         # $/MWh of solar heat delivered; [GP21] 0.003 $/kWh_e applied
                             # to heat [ASSUME conversion]
    elec_price=66.3,         # $/MWh_e, Texas industrial, Nov 2025 = 6.63 c/kWh [EIA]
)

# FFPR / MFPR coefficients, [M22] Table 4 (efficiency columns)
REC_COEFF = {
    "FFPR": dict(A=0.8481, B=0.2498, C=-1.0116, D=-7.9429e-5, E=-1.4575e-7,
                 F=5.5, G=7.5, H=5000.0),
    "MFPR": dict(A=0.9351, B=-0.0560, C=-0.5519, D=-6.4055e-5, E=-3.1344e-6,
                 F=5.0, G=9.1, H=5000.0),
}
