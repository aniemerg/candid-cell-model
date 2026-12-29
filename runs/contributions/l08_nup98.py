"""Reactome R-HSA-2990882. Laurell et al., Cell 2011,
doi:10.1016/j.cell.2011.01.012, implicate CDK1 and additional kinases
in NUP98 release at mitotic entry. Extrapolate to the optional oocyte
cyclin B-CDK1 cohort. WEE2-inhibited kinase cannot prime NUP98.

Only the final modeled phosphorylation is explicit. Assume prior
modifications are permissive during this pulse. Release reduces sites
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
        "Assume 1 T delay for primed NUP98 to dissociate. No reassembly "
        "during entry. One ATP per explicit modification."
    )
    kinase: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    prime = cycle(rate=activity * kinase * resident * atp,
                  per_cycle=[move(1, resident, primed), move(1, atp, adp)], publish_extent=True)
    release = flow(source=primed, target=soluble, rate=dissociation * primed, publish_total=True)


resident = cell.stock(nucleus, "npc_nup98", U)
primed = cell.stock(nucleus, "npc_phospho_nup98", U)
soluble = cell.stock(nucleus, "released_phospho_nup98", U)
route = PoreOpening(kinase=competent, resident=resident, primed=primed, soluble=soluble,
                    atp=atp_c, adp=adp_c)
supply = synthesis(competent, 0 * U / T, source="No renewal during the WEE2 pulse.")
loss = degradation(competent, 0.02 / T, source="Assume slow 50 T retirement relative to priming.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {resident: 1 * U, primed: 0 * U, soluble: 0 * U}
