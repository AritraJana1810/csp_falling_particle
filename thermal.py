"""Heat-transfer feasibility: which process duty can hot particles serve, and what
particle cold-side temperature does a counterflow particle-to-process heat
exchanger allow?

Process streams (from the course repo, load_profiles/make_cracker_load.py):
  PREHEAT: ethane 60->650 C (cp 2.70 kJ/kg-K) + dilution steam 180->650 C (cp 2.10)
  RADIANT: mixture 650->850 C plus endothermic cracking heat (absorbed ~650-850 C)

Pinch method (Linnhoff & Hindmarsh 1983): the particle stream (constant cp) must stay
at least dT_min above the cold composite curve everywhere.
"""
import numpy as np

# repo design values
ETHYLENE_T_PER_H = 2.5
YIELD = 0.52
STEAM_TO_HC = 0.30
m_eth = ETHYLENE_T_PER_H / YIELD * 1000 / 3600          # kg/s ethane
m_stm = STEAM_TO_HC * m_eth                              # kg/s steam
C_eth = m_eth * 2.70                                     # kW/K
C_stm = m_stm * 2.10                                     # kW/K


def preheat_cold_composite(T):
    """Cumulative heat (kW) absorbed by the preheat cold streams from 60 C up to T."""
    T = np.asarray(T, dtype=float)
    q = C_eth * (np.clip(T, 60, 650) - 60) + C_stm * (np.clip(T, 180, 650) - 180)
    return q


Q_PREHEAT_KW = float(preheat_cold_composite(650.0))
Q_RADIANT_KW = 4889.1   # repo csv radiant_MWth at design


def furnace_cold_composite(T):
    """Preheat + radiant. ASSUMPTION: radiant duty (sensible + cracking heat) is absorbed
    uniformly with process temperature between 650 and 850 C."""
    T = np.asarray(T, dtype=float)
    return preheat_cold_composite(T) + Q_RADIANT_KW * (np.clip(T, 650, 850) - 650) / 200.0


def min_particle_cold_T(T_hot, dT_min, Q=Q_PREHEAT_KW, T_proc_out=650.0,
                        composite=preheat_cold_composite):
    """Lowest particle outlet temperature (C) for counterflow against the preheat
    composite with an approach of at least dT_min everywhere. Returns
    (T_cold, particle capacity rate kW/K)."""
    if T_hot - T_proc_out < dT_min:
        return None, None  # hot end infeasible
    Tp = np.linspace(60, T_proc_out, 8001)
    qc = composite(Tp)
    best = None
    # scan particle outlet temperature from low to high; first feasible is the minimum
    for T_cold in np.arange(60 + dT_min, T_hot, 0.5):
        Cp = Q / (T_hot - T_cold)                        # kW/K
        # particle temperature where the cold stream is at Tp (counterflow, energy balance)
        T_part = T_cold + qc / Cp
        if np.all(T_part - Tp >= dT_min - 1e-9):
            best = (T_cold, Cp)
            break
    return best


if __name__ == "__main__":
    print(f"m_eth={m_eth:.4f} kg/s, m_stm={m_stm:.4f} kg/s, C_eth={C_eth:.3f} kW/K, C_stm={C_stm:.3f} kW/K")
    print(f"Preheat duty from streams: {Q_PREHEAT_KW/1000:.4f} MW (repo csv: 2.5228 MW)")
    for Th in (700, 775, 800, 1000):
        for dT in (25, 50, 100):
            Tc, Cp = min_particle_cold_T(Th, dT)
            print(f"T_hot={Th} dTmin={dT}: T_cold_min={Tc} C, particle dT={None if Tc is None else Th-Tc}")
    print("Whole furnace (preheat+radiant), process out 850 C:")
    for Th in (775, 1000, 1100):
        for dT in (50, 100):
            Tc, Cp = min_particle_cold_T(Th, dT, Q=Q_PREHEAT_KW + Q_RADIANT_KW,
                                         T_proc_out=850.0, composite=furnace_cold_composite)
            print(f"T_hot={Th} dTmin={dT}: T_cold_min={Tc}")
