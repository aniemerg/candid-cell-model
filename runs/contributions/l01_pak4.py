"""Compare CDH1 capture and unmodified CTNNB1 nuclear entry with
matched cytosolic input. Track both phosphorylated pools in the protein
balance and one transferred phosphate per marked molecule.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l06_ank3 import beta
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class PakCatenin(Component):
    source = (
        "O96013 RHEA:17989. PMID 22173096 mammalian cell studies link "
        "PAK4 to beta-catenin Ser675 phosphorylation and stabilization. "
        "Follow an import-committed cohort only. Assume no further "
        "processing of nuclear phosphoprotein during this pulse. No "
        "specific resistance to KDM2A or change in CDH1 affinity inferred. "
        "Match l06_ank3 entry and assume equal marking hazard at unit "
        "active kinase and ATP. Buffer protons."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * substrate * donor,
                 per_cycle=[move(1, substrate, marked), move(1, donor, spent)], publish_extent=True)
    enter = flow(source=marked, target=nuclear, rate=entry * marked, publish_total=True)


active = cell.stock(cytosol, "active_pak4", U)
marked = cell.stock(cytosol, "importing_ctnnb1_ps675", U)
arrived = cell.stock(nucleus, "ctnnb1_ps675", U)
parts: tuple[Component, ...] = (
    PakCatenin(kinase=active, substrate=beta, marked=marked, nuclear=arrived, donor=atp_c, spent=adp_c),
    synthesis(active, 0 * U / T, source="Optional mature active kinase with upstream inputs implicit."),
    degradation(active, 0.1 / T, source="Assume active lifetime ten entry intervals."),
)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U, arrived: 0 * U}
