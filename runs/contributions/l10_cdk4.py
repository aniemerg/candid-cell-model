"""Conditional G1 pulse. Begin with a subset of free RB1 and FOXM1
reassigned to the repressed 1:1 complex. At fixed complex, increasing
D1-CDK4 makes FOXM1c available to the SKP2 promoter while drawing ATP
alongside UBTF. Retain both proteins and count one ADP per modified RB1.

PMID 23333330 implicates RB phosphorylation in FOXM1c derepression.
Assume an immediately dissociating subset with one productive site
(P11802 RHEA:17989, early G1 monophosphorylation PMID 24876129).
Leave modified RB1 distinct over the pulse. Its other binding activities
are unresolved so no global E2F release follows. Use l05_ubtf's
illustrative transfer coefficient and rapid nuclear ATP exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_foxm1 import factor
from runs.contributions.l05_ubtf import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus


class Foxm1cRelease(Component):
    source = __doc__
    kinase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(
        rate=activity * kinase * bound * atp,
        per_cycle=[spend(1, bound), form(1, marked), form(1, free), move(1, atp, adp)],
        publish_extent=True,
    )


bound = cell.stock(nucleus, "rb1_foxm1c", U)
marked = cell.stock(nucleus, "rb1_monophosphorylated_from_foxm1c", U)
reaction = Foxm1cRelease(kinase=active, bound=bound, marked=marked, free=factor,
                         atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (reaction,)
start: dict[Stock, Quantity] = {bound: 0 * U, marked: 0 * U}
