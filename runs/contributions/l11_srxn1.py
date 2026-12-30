"""Compare active PRDX1 recovery at fixed initial sulfinic stock.

Reassign a fraction of l05_catalase.prdx1 to sulfinic, varying SRXN1.
Two reduced thioredoxins per completed repair feed the same oxidized
pool used by TXNRD1. The first transfer alone consumes ATP. No new
hyperoxidation during this recovery pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs import expression_sources
from runs.contributions.l05_catalase import prdx1
from runs.contributions.l05_txnrd1 import reduced, oxidized
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SulfinicRepair(Component):
    source = (
        "Q9BYN0 RHEA:17545. PMID 15448164 mammalian Srx ATP-dependent "
        "repair, kcat 0.18/min and thioredoxin Km 1.2 micromolar. "
        "Assume local thioredoxin 1 micromolar/U. Without time mapping "
        "choose slow 0.1/T turnover at unit ATP and sulfinic substrate "
        "with saturating donor. Lump sulfenic resolution via disulfide "
        "and a second thioredoxin into faster PRDX5-like recycling. "
        "Buffer water and H+. Share with retirement above two pools/T."
    )
    enzyme: Stock = reads_amount(U)
    sulfinic: Stock = reads_amount(U)
    sulfenic: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    first = share(sulfinic, capacity=limit * sulfinic, grant=proportional)
    second = share(sulfenic, capacity=limit * sulfenic, grant=proportional)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    recycling = parameter(1 / (U * T), nonnegative=True)
    repair = cycle(
        rate=activity * enzyme * sulfinic * atp * donor / (donor + 1.2 * U),
        per_cycle=[move(1, sulfinic, sulfenic), move(1, donor, spent), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    resolve = cycle(rate=recycling * sulfenic * donor,
                    per_cycle=[move(1, sulfenic, restored), move(1, donor, spent)],
                    publish_extent=True)


active = cell.stock(cytosol, "active_srxn1", U)
sulfinic = cell.stock(cytosol, "prdx1_sulfinic", U)
sulfenic = cell.stock(cytosol, "prdx1_sulfenic", U)
route = SulfinicRepair(enzyme=active, sulfinic=sulfinic, sulfenic=sulfenic, restored=prdx1,
                       donor=reduced, spent=oxidized, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route, synthesis(active, 0.1 * U / T, source="Steady supply at unit enzyme."),
    *(degradation(protein, 0.1 / T, source="Borrow PRDX1 10 T lifetime.")
      for protein in (active, sulfinic, sulfenic)),
)
start: dict[Stock, Quantity] = {active: 1 * U, sulfinic: 0 * U, sulfenic: 0 * U}


# SRXN1 (UniProt Q9BYN0, RHEA:17545) supplies the cytosol pool read by SulfinicRepair.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "SRXN1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
