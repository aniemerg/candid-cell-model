"""Q92902. PMID 12756248 identifies HPS1-HPS4 association.
CPX-5043 gives a 1:1 complex and PMID 23084991 supports Rab32/38
exchange. Assume stable incorporation and rapid membrane access.

Replace the optional preassembled BLOC-3 pulse with matched HPS4
and varying HPS1. Keep direct BLOC-3 supply off. Compare VAMP7
return and cumulative cargo transfer at fixed GDP-Rab and GTP.
Count one of each subunit in each active and retired complex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_bloc3 import bloc3
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BlocAssembly(Component):
    source = (
        "Assume assembly and delivery in 1 T at unit partner, "
        "matching the BLOC-3 exchange scale at unit donor and Rab."
    )
    first: Stock = reads_amount(U)
    fourth: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    k = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=k * first * fourth, per_cycle=[move(1, first, assembled), spend(1, fourth)],
                     publish_extent=True)


hps1 = cell.stock(cytosol, "free_hps1", U)
hps4 = cell.stock(cytosol, "free_hps4", U)
parts: tuple[Component, ...] = (
    BlocAssembly(first=hps1, fourth=hps4, assembled=bloc3).named("hps1_blocassembly"),
    Access(pool=hps1).named("hps1_access"),
    Access(pool=hps4).named("hps4_access"),
    *(synthesis(p, 0 * U / T, source="Finite supplementary subunit pulse.") for p in (hps1, hps4)),
    degradation(hps4, 0.1 / T, source="Borrow assembled BLOC-3 lifetime."),
    degradation(hps1, 0.5 / T, source=(
        "PMID 12663659 (abstract): cells without HPS4 also lack HPS1, and no "
        "matching HPS4 loss is given for HPS1-null cells. Assume five times the HPS4 loss for free HPS1.")),
)
start: dict[Stock, Quantity] = {hps1: 0 * U, hps4: 0 * U}
