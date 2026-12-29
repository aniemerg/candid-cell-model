"""At fixed free POP4, compare P incorporation with and without
incomplete MRP particles. Follow POP1 demand and tRNA leader release.
Count one POP4 equivalent per downstream assembly from these cohorts.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_rpp40 import SubunitAccess
from runs.contributions.l05_rpp38 import Rpp38Recruitment
from runs.contributions.l06_pop1 import p_core, mrp_core
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Pop4Recruitment(Rpp38Recruitment):
    source = (
        "O95707 (RPP29), PMID 30454648 and CPX-2877 give one POP4 "
        "in nuclear RNase P. CPX-2876 includes POP4 in MRP with unknown "
        "multiplicity. Use a single functional allotment for that branch. "
        "Assume preloaded RNA partners and stable POP4 loading before "
        "POP1 for this cohort, with equal 1 T unit-input capture as for RPP38."
    )


free = cell.stock(nucleus, "free_pop4_rpp29", U)
p = cell.stock(nucleus, "rnase_p_before_pop4_pop1_rpp38_p3_rpp40", U)
mrp = cell.stock(nucleus, "mrp_before_pop4_pop1_rpp38_p3_rpp40", U)
parts: tuple[Component, ...] = (
    Pop4Recruitment(protein=free, partners=p, loaded=p_core).named("pop4_p"),
    Pop4Recruitment(protein=free, partners=mrp, loaded=mrp_core).named("pop4_mrp"),
    SubunitAccess(free=free).named("pop4_access"),
    synthesis(free, 0 * U / T, source="Optional free nuclear POP4 pulse."),
    degradation(free, 0.1 / T, source="Borrow free POP1 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, p: 0 * U, mrp: 0 * U}
