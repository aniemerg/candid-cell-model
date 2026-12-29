"""Reassign a subset of l07_sl1.sl1_ready to the SL1-only reserve.
Compare free UBTF1 pulses with G1 kinase supply held fixed. Count
promoters through pending, ready and occupied states. Bound UBTF1 stays
with the promoter through activation and repeated 47S transcription.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_ubtf import pending
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class UbfRecruitment(Component):
    source = (
        "P17480 GO:0001164 and PMID 15970593: human SL1 can bind rDNA "
        "independently and stabilize UBF. Resolve only the UBTF1-sensitive "
        "reserve, with no requirement for UBF on all basal transcription. "
        "Use one functional UBTF1 unit per site as in l05_ubtf, omitting "
        "oligomer stoichiometry. Assume 1 T capture at unit free factor, "
        "4 T residence before G1 phosphorylation and 2/T free access. "
        "Use l05_ccne2 pending allocation. Hepatocyte hours from PMID "
        "29449567 do not set a lifetime in arbitrary G1 time units."
    )
    free: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    availability = share(free, capacity=ceiling * free, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    capture = cycle(rate=binding * free * reserve,
                    per_cycle=[move(1, reserve, bound), spend(1, free)], publish_extent=True)
    detach = cycle(rate=off * bound, per_cycle=[move(1, bound, reserve), form(1, free)])


free = cell.stock(nucleus, "free_ubtf1_units", U)
reserve = cell.stock(nucleus, "sl1_only_rdna_reserve", U)
recruit = UbfRecruitment(free=free, reserve=reserve, bound=pending)
supply = synthesis(free, 0 * U / T, source="Optional pulse of nuclear UBTF1 units.")
loss = degradation(free, 0.05 / T, source="Assume 20 T lifetime for unbound units.")
parts: tuple[Component, ...] = (recruit, supply, loss)
start: dict[Stock, Quantity] = {free: 0 * U, reserve: 0 * U}
