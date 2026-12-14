"""
Falling-particle CSP + natural-gas backup: capacity sizing and hourly dispatch (Pyomo LP).
Extends the course repo's gas_heat_model.py (same structure, units MW, MWh, $; 1 h steps).

Design variables : A (m2 mirror), Qrec (MWt absorbed), Es (MWh_t), Qhx (MWt), Ggas (MW)
Hourly variables : q_rec, q_dis, e (state of charge), gas
"""
import numpy as np
from pyomo.environ import (ConcreteModel, Set, Var, Constraint, Objective,
                           NonNegativeReals, minimize, value, SolverFactory)


def build_model(demand_total, demand_csp, solar_coeff, k, min_solar_frac=None):
    """
    demand_total[t] : total heat demand (MW)
    demand_csp[t]   : part of demand the particles can physically serve (MW)
    solar_coeff[t]  : MW absorbed by particles per m2 of mirror in hour t
    k               : dict of linear coefficients (see run.py: annualised $ per unit,
                      opex $ per MWh, storage loss, hx efficiency, fixed cost)
    """
    T = list(range(len(demand_total)))
    m = ConcreteModel()
    m.T = Set(initialize=T, ordered=True)
    for v in ("A", "Qrec", "Es", "Qhx", "Ggas"):
        setattr(m, v, Var(within=NonNegativeReals))
    m.q_rec = Var(m.T, within=NonNegativeReals)
    m.q_dis = Var(m.T, within=NonNegativeReals)
    m.e = Var(m.T, within=NonNegativeReals)
    m.gas = Var(m.T, within=NonNegativeReals)

    coeff = list(solar_coeff)
    keep = 1.0 - k["loss_frac_per_h"]
    eta_hx = k["eta_hx"]
    m.solar = Constraint(m.T, rule=lambda m, t: m.q_rec[t] <= coeff[t] * m.A)   # defocus allowed
    m.rec_cap = Constraint(m.T, rule=lambda m, t: m.q_rec[t] <= m.Qrec)
    m.hx_cap = Constraint(m.T, rule=lambda m, t: m.q_dis[t] <= m.Qhx)
    m.soc_cap = Constraint(m.T, rule=lambda m, t: m.e[t] <= m.Es)
    m.soc = Constraint(m.T, rule=lambda m, t:                                     # cyclic year
                       m.e[t] == keep * m.e[T[t - 1]] + m.q_rec[t] - m.q_dis[t])
    m.serve = Constraint(m.T, rule=lambda m, t: eta_hx * m.q_dis[t] <= demand_csp[t])
    m.balance = Constraint(m.T, rule=lambda m, t: eta_hx * m.q_dis[t] + m.gas[t] == demand_total[t])
    m.gas_cap = Constraint(m.T, rule=lambda m, t: m.gas[t] <= m.Ggas)
    if min_solar_frac is not None:
        m.sf = Constraint(expr=sum(eta_hx * m.q_dis[t] for t in m.T)
                          >= min_solar_frac * float(np.sum(demand_total)))

    annual_capex = (k["ann_per_m2"] * m.A + k["ann_per_MW_rec"] * m.Qrec
                    + k["ann_per_MWh_st"] * m.Es + k["ann_per_MW_hx"] * m.Qhx + k["ann_fixed"])
    m.annual_capex = annual_capex
    opex = (k["opex_per_m2"] * m.A
            + k["opex_per_MWh_rec"] * sum(m.q_rec[t] for t in m.T)
            + k["opex_per_MWh_dis"] * sum(m.q_dis[t] for t in m.T))
    m.opex = opex
    gas = k["ann_gas_per_MW"] * m.Ggas + k["gas_per_MWh"] * sum(m.gas[t] for t in m.T)
    m.gas_cost = gas
    m.cost = Objective(expr=annual_capex + opex + gas, sense=minimize)
    return m


def solve(m):
    res = SolverFactory("appsi_highs").solve(m)
    return res


def extract(m):
    T = list(m.T)
    arr = lambda v: np.array([value(v[t]) for t in T])
    return dict(A=value(m.A), Qrec=value(m.Qrec), Es=value(m.Es), Qhx=value(m.Qhx),
                Ggas=value(m.Ggas), cost=value(m.cost), annual_capex=value(m.annual_capex),
                opex=value(m.opex), gas_cost=value(m.gas_cost),
                q_rec=arr(m.q_rec), q_dis=arr(m.q_dis), e=arr(m.e), gas=arr(m.gas))
