"""Component performance and cost models for the falling-particle CSP plant.
Equation sources are given per function; parameter sources are in params.py."""
import numpy as np
from params import REC_COEFF

G = 9.81


# ---------------- particles ----------------
def cp_particle(T_C):
    """CARBO HSP 40/70 specific heat, J/kg-K. [M22] Eq.(3): cp = 388.4 T^0.1523,
    T = average particle temperature. Units of T are not printed next to Eq.(3);
    the report's nomenclature lists particle temperature in K, and with T in K the
    fit gives 1.05-1.13 kJ/kg-K at 700-1100 K, consistent with the 1.2 kJ/kg-K that
    [GP21] Tab.7 uses. Taken as K."""
    return 388.4 * (np.asarray(T_C) + 273.15) ** 0.1523


def mean_cp(T1_C, T2_C, n=400):
    T = np.linspace(T1_C, T2_C, n)
    return float(np.trapezoid(cp_particle(T), T) / (T2_C - T1_C))


def particle_kg_per_MWh(T_hot, T_cold):
    """kg of particles cycled per MWh_t stored (enthalpy change T_cold -> T_hot)."""
    return 3.6e9 / (mean_cp(T_cold, T_hot) * (T_hot - T_cold))


# ---------------- receiver ----------------
def receiver_efficiency(q_flux_MW_m2, wind_ms, wind_dir_deg, kind="FFPR"):
    """[M22] Eq.(5), Table 4:
    eta = A + B qt + C qt^2 + D qt v Th + E v^2 Th,  qt = exp(-Qin/Ap),
    Th = (180-|180-theta|)^F exp(-(180-|180-theta|)/G) / H,
    theta = wind direction (0/360 = N, 90 = E) for a north-facing receiver."""
    c = REC_COEFF[kind]
    qt = np.exp(-np.asarray(q_flux_MW_m2))
    ang = 180.0 - np.abs(180.0 - np.asarray(wind_dir_deg))
    Th = ang ** c["F"] * np.exp(-ang / c["G"]) / c["H"]
    v = np.asarray(wind_ms)
    eta = c["A"] + c["B"] * qt + c["C"] * qt ** 2 + c["D"] * qt * v * Th + c["E"] * v ** 2 * Th
    return np.clip(eta, 0.0, 1.0)


def tower_cost(H_tower, H_rec, helio_area_each, p):
    """[GP21] Tab.9: 3e6 exp(0.0113 (H_tower - H_rec/2 + sqrt(A_hel)/2))."""
    return p["tower_fixed"] * np.exp(p["tower_exp"] * (H_tower - H_rec / 2 + np.sqrt(helio_area_each) / 2))


# ---------------- storage ----------------
def bin_geometry(volume_m3, aspect):
    """Cylinder with height = aspect * D. Returns (D, H, surface incl. top and bottom)."""
    D = (4 * volume_m3 / (np.pi * aspect)) ** (1 / 3)
    H = aspect * D
    A = np.pi * D * H + 2 * np.pi * D ** 2 / 4
    return D, H, A


def c_bin(T_C, p):
    """[GP21] Tab.9: 1230 $/m2 (1 + 0.3 (T-600)/400)."""
    return p["c_bin"] * (1 + 0.3 * (T_C - 600.0) / 400.0)


def storage_costs(E_MWh, T_hot, T_cold, p):
    """Direct cost of particles + hot and cold bins, and hot-bin heat loss.
    Each bin holds the full usable inventory (two-tank arrangement)."""
    m = particle_kg_per_MWh(T_hot, T_cold) * E_MWh
    V = m * (1 + p["non_storage_inv"]) / (p["rho_particle"] * p["solid_frac"])
    _, _, A = bin_geometry(V, p["bin_aspect"])
    cost_bins = (c_bin(T_hot, p) + c_bin(T_cold, p)) * A
    cost_particles = (1 + p["non_storage_inv"]) * p["c_particle"] * m
    loss_MW = A * (T_hot - p["T_amb"]) / p["bin_R"] / 1e6   # hot bin, [GP21] Tab.4 resistance
    return dict(mass_kg=m, volume_m3=V, area_m2=A, cost_bins=cost_bins,
                cost_particles=cost_particles, loss_MW=loss_MW)


# ---------------- heat exchanger ----------------
def hx_UA_per_MW(T_hot, T_cold, composite, Q_kW, T_proc_lo, T_proc_hi, n=400):
    """UA (kW/K) per MW of duty for a counterflow particle-to-process exchanger,
    discretised into n equal-duty sections with LMTD each ([GP21] Eq.(1))."""
    Tp = np.linspace(T_proc_lo, T_proc_hi, 20001)
    qc = composite(Tp)                       # cumulative cold-side heat, kW
    edges = np.linspace(0, Q_kW, n + 1)
    Tc = np.interp(edges, qc, Tp)            # cold stream temperature at each edge
    Cp = Q_kW / (T_hot - T_cold)             # particle capacity rate (mean cp), kW/K
    Th = T_cold + edges / Cp                 # particle temperature at each edge
    dT = Th - Tc
    if np.any(dT <= 0):
        return np.inf
    d1, d2 = dT[:-1], dT[1:]
    lmtd = np.where(np.abs(d1 - d2) < 1e-9, d1, (d1 - d2) / np.log(d1 / d2))
    UA = np.sum((Q_kW / n) / lmtd)           # kW/K
    return UA / (Q_kW / 1000.0)              # kW/K per MW


def c_hx_per_m2(T_in, p):
    """[GP21] Tab.9."""
    return p["c_hx_base"] + (p["c_hx_quad"] * (T_in - 600.0) ** 2 if T_in >= 600 else 0.0)
