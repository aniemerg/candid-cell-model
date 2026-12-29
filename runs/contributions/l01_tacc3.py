"""Mitotic spindle pulse. Vary TPX2 at matched free AURKA, TACC3,
CLTB coats and attached kinetochores. Follow CKAP5 partitioning between
bridges and tubulin. Count one kinase per active pair alongside ALADIN
and turnover states. Each newly eligible or CLTB-linked TACC3 holds
one transferred phosphate. Supply naive instead of preloaded TACC3.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cltb import tacc3
from runs.contributions.l09_fbxl7 import client
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpindleAurora(Component):
    source = (
        "PMID 22094468 biochemical activation of unphosphorylated Aurora A "
        "by TPX2. Assume free TPX2 licenses one kinase until dissociation. "
        "PMID 20566684 HeLa spindle recruitment of S558-phosphorylated "
        "TACC3 by clathrin. Resolve only the added CLTB cohort. Borrow "
        "ALADIN 1 T unit-stock binding and 2 T residence. Assume one "
        "transfer per T per pair at unit substrate and ATP, no reversal "
        "during this pulse. Existing AURKA disposal acts on free kinase."
    )
    kinase: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * kinase * partner,
                 per_cycle=[move(1, kinase, active), spend(1, partner)])
    unbind = cycle(rate=release * active,
                   per_cycle=[move(1, active, kinase), form(1, partner)])
    prime = cycle(rate=transfer * active * substrate * atp,
                  per_cycle=[move(1, substrate, ready), move(1, atp, adp)], publish_extent=True)


partner = cell.stock(cytosol, "spindle_available_tpx2", U)
active = cell.stock(cytosol, "tpx2_aurka", U)
substrate = cell.stock(cytosol, "unmodified_mitotic_tacc3", U)
parts: tuple[Component, ...] = (
    SpindleAurora(kinase=client, partner=partner, active=active, substrate=substrate,
                  ready=tacc3, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (partner, active, substrate)}
