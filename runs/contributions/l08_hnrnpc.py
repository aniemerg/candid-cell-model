"""Reactome R-HSA-4570493, human RANBP2 and SUMO1. PMC387737
reports hnRNP C1 modification and altered ssDNA binding in vitro.
Do not infer quantitative mRNA release or disassembly of the hnRNP.

Represent a short pulse of accessible C1 subunits at the pore. The
nuclear index pools the pore interface with the nuclear UBC9 supply.
RANBP2 is on cytoplasmic filaments, so substrate access is conditional,
not assigned to bulk nuclear C1. Assume the precharged fraction used
here carries SUMO1. Each transfer competes with NAB1 and MDM2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_arf import charged, free, released
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PoreSumoylation(Component):
    source = (
        "Borrow ARF unit-input transfer and 2 T tag lifetime at 1 U protease. "
        "PMID 11896061 localizes human SENP2 to the nuclear face. Assume "
        "edited C1 returns to this face and is accessible to a pooled SUMO "
        "isopeptidase. Specific C1 protease identity remains open."
    )
    ligase: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    e2: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    cleavage = parameter(0.5 / (U * T), nonnegative=True)
    modify = cycle(rate=transfer * ligase * client * donor,
                   per_cycle=[move(1, client, tagged), move(1, donor, e2)], publish_extent=True)
    edit = cycle(rate=cleavage * protease * tagged,
                 per_cycle=[move(1, tagged, client), form(1, sumo)], publish_extent=True)


ranbp2, protease, c1, tagged = (
    cell.stock(nucleus, name, U) for name in
    ("pore_ranbp2_e3", "pore_sumo_isopeptidase", "pore_hnrnpc1", "pore_sumo1_hnrnpc1")
)
route = PoreSumoylation(ligase=ranbp2, protease=protease, client=c1, tagged=tagged,
                        donor=charged, e2=free, sumo=released)
parts: tuple[Component, ...] = (
    route,
    *(synthesis(e, 0.02 * U / T, source="Assume balanced delivery at 1 U active pore enzyme.")
      for e in (ranbp2, protease)),
    *(degradation(e, 0.02 / T, source="Assume 50 T residence, long relative to tag lifetime.")
      for e in (ranbp2, protease)),
)
# C1 + tagged and donor + free conserved. Editing releases uncharged SUMO.
start: dict[Stock, Quantity] = {ranbp2: 1 * U, protease: 1 * U, c1: 0 * U, tagged: 0 * U}
