"""Return fructose 6-phosphate to GPI and PFKL through PFKFB4.

Keep fructose 2,6-bisphosphate distinct from l10_fbp2's 1,6 isomer.
One complete excursion restores the hexose and converts ATP to ADP and
Pi. This changes substrate access without implementing PFKL allostery.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_fbp2 import f6p
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RegulatoryBisphosphate(Component):
    source = (
        "Q16877 rows 452889 and 452896, RHEA:15653 and RHEA:17289. "
        "PMC4196155 Fig 2A, recombinant human PFKFB4 activity ratio "
        "4.3:1. Borrow for relative capacities only. Assume both sugar "
        "half-saturation amounts and ATP half-saturation at 1 U, kinase "
        "capacity 1/T per active enzyme, buffered water and protons."
    )
    active: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    kinase = parameter(1 / T, nonnegative=True)
    phosphatase = parameter((1 / 4.3) / T, nonnegative=True)
    make = cycle(
        rate=kinase * active * sugar / (sugar + 1 * U) * atp / (atp + 1 * U),
        per_cycle=[move(1, sugar, regulator), move(1, atp, adp)], publish_extent=True,
    )
    hydrolyze = cycle(
        rate=phosphatase * active * regulator / (regulator + 1 * U),
        per_cycle=[move(1, regulator, sugar), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_pfkfb4", U)
f26bp = cell.stock(cytosol, "fructose_2_6_bisphosphate", U)
route = RegulatoryBisphosphate(active=active, sugar=f6p, regulator=f26bp, atp=atp_c, adp=adp_c, pi=phosphate_c)
# PFKFB4 forms a 2-chain enzyme. Mature PFKFB4 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
pfkfb4_assembly = homomer(
    "PFKFB4", cytosol, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q16877 (PFKFB4), RHEA:17289, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(pfkfb4_assembly.chain, 0.05 * U / T, source="Effective supply supporting one active unit.")
loss = degradation(active, 0.05 / T, source="Assume slow retirement over a 20 T lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, f26bp: 0 * U}
parts = (*parts, *pfkfb4_assembly.parts)
start.update(pfkfb4_assembly.start)
