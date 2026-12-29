"""Conditional T3 response at a preoccupied positive response element.

Compare CBP captured by THRB and SMAD at matched input and variable
PIAS1. Occupancy is constant across waiting, marked and coactivated
states. Both latter states retain SUMO1 until the end of this pulse.
Each coactivated site holds one CREBBP outside the free H3 writer pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.acetylation import crebbp
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l09_arf import charged, free
from runs.contributions.l10_pias1 import pias1
from runs.nuclear_inventory import cell, nucleus


class ThrbTransfer(Component):
    source = (
        "Reactome R-HSA-4719424. PMID 22930759 reports SUMO1-dependent "
        "CBP recruitment and NCoR departure at a positive TRE without "
        "altered DNA binding. Assume one transfer to ligand-bound THRB "
        "licenses coactivation, with rapid NCoR departure and permissive "
        "SUMO3 background. Borrow PIAS1 rate of 1 U/T at unit inputs."
    )
    receptor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(rate=activity * ligase * receptor * donor,
                per_cycle=[move(1, receptor, tagged), move(1, donor, discharged)],
                publish_extent=True)


class ThrbCoactivation(NucleosomeContact):
    source = (
        "PMID 22930759. Borrow 1/(U T) association and 2 T mean residence "
        "for one CBP contact. Do not apply this sign to negative elements."
    )


waiting = cell.stock(nucleus, "positive_tre_t3_thrb", U)
marked = cell.stock(nucleus, "positive_tre_t3_sumo1_thrb", U)
active = cell.stock(nucleus, "positive_tre_t3_sumo1_thrb_cbp", U)
transfer = ThrbTransfer(receptor=waiting, tagged=marked, ligase=pias1,
                        donor=charged, discharged=free)
recruit = ThrbCoactivation(reader=crebbp, free=marked, bound=active)
parts: tuple[Component, ...] = (transfer, recruit)
start: dict[Stock, Quantity] = {waiting: 0 * U, marked: 0 * U, active: 0 * U}
