"""In a nuclear MAT2A scenario, methionine supplied by MTR or BHMT2
can replenish KMT2A donor at the expense of MARS1 substrate. Each ATP
contributes adenosyl to SAM and releases Pi plus PPi to cytosolic pools.
Assume rapid small-solute exchange, buffered water, potassium and Mg.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_elp3 import met
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l07_kmt2a import sam
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearMethionineActivation(Component):
    source = (
        "P31153 RHEA:21080. Purified human MAT2A, PMC8315116 Fig. 3, "
        "supports noncompetitive SAM inhibition against both substrates. "
        "Model active dimer sites without MAT2B. Assume independent "
        "unit substrate midpoints and half inhibition at initial 4 U SAM. "
        "Use 1/T maximal turnover, no conversion from purified enzyme s^-1."
    )
    sites: Stock = reads_amount(U)
    met: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    feedback = parameter(4 * U, within=(0.001, 1000))
    activate = cycle(
        rate=turnover * sites * met / (1 * U + met) * atp / (1 * U + atp)
             * feedback / (feedback + sam),
        per_cycle=[spend(1, met), spend(1, atp), form(1, sam), form(1, pi), form(1, ppi)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_mat2a_sites", U)
route = NuclearMethionineActivation(sites=active, met=met, atp=atp_c, sam=sam,
                                    pi=phosphate_c, ppi=ppi)
parts: tuple[Component, ...] = (
    route, 
    synthesis(active, 0.05 * U / T, source="Assume balanced import of 1 U assembled sites."),
    degradation(active, 0.05 / T, source="Borrow MTR illustrative mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_mat2a = measured_lifetime("MAT2A", active)
parts = life_mat2a.renew(parts)
start.update(life_mat2a.start)
