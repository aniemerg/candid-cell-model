"""Reactome R-HSA-2990882 and R-HSA-2990880. Laurell et al., Cell 2011,
doi:10.1016/j.cell.2011.01.012, implicate CDK1 and additional kinases
in NUP98 release at mitotic entry. Extrapolate to the optional oocyte
cyclin B-CDK1 cohort. WEE2-inhibited kinase cannot prime NUP98.

Track one CDK1 and one optional NEK phosphate equivalent. Assume
CDK1 priming first as a coarse ordering, not an obligatory site order. Release reduces sites
supporting directed export in l08_export. No inference about passive
permeability or bulk mixing after envelope breakdown.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l02_wee2 import competent
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PoreOpening(Component):
    source = (
        "Borrow WEE2 unit-input 1 U/T and rapid nucleotide exchange. "
        "Assume 4 T mean residence after priming alone, 1 T for NEK-assisted release. No reassembly "
        "during entry. One ATP per explicit modification."
    )
    nek: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    dissociation = parameter(0.25 / T, nonnegative=True)
    assistance = parameter(1 / (U * U * T), nonnegative=True)
    prime = cycle(rate=activity * kinase * resident * atp,
                  per_cycle=[move(1, resident, primed), move(1, atp, adp)], publish_extent=True)
    # Lump the second phosphorylation with rapid loss of pore affinity.
    assist = cycle(rate=assistance * nek * primed * atp,
                   per_cycle=[move(1, primed, double), move(1, atp, adp)], publish_extent=True)
    release = flow(source=primed, target=soluble, rate=dissociation * primed, publish_total=True)


resident = cell.stock(nucleus, "npc_nup98", U)
primed = cell.stock(nucleus, "npc_phospho_nup98", U)
soluble = cell.stock(nucleus, "released_phospho_nup98", U)
nek = cell.stock(nucleus, "active_pore_nek6_or_nek7", U)
double = cell.stock(nucleus, "released_cdk1_nek_nup98", U)
route = PoreOpening(nek=nek, double=double, kinase=competent, resident=resident, primed=primed, soluble=soluble,
                    atp=atp_c, adp=adp_c)
supply = synthesis(competent, 0 * U / T, source="No renewal during the WEE2 pulse.")
loss = degradation(competent, 0.02 / T, source="Assume slow 50 T retirement relative to priming.")
parts: tuple[Component, ...] = (
    route, supply, loss,
    synthesis(nek, 0 * U / T, source="Pulse active NEK6 or NEK7 only during entry."),
    degradation(nek, 0.02 / T, source="Borrow the 50 T active CDK1 lifetime."),
)
# Count one NUP98 per form. Phosphate count is primed + soluble + 2 * double.
start: dict[Stock, Quantity] = {nek: 0 * U, double: 0 * U, resident: 1 * U, primed: 0 * U, soluble: 0 * U}
