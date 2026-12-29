"""Human MT-ND1 tail formation before TRMT61B access.

NC_012920.1 MT-ND1 annotation, polyadenylation completes termination.
Use the 15 and 50 residue illustrative endpoints of l03_mtpap.
Include stop completion in the first 15. Require extended tails for
entry into this marked-template cohort only. No claim of an exact
translation threshold. Share mature dimer and matrix ATP with MT-CO3.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mtpap import active
from runs.contributions.l03_rars2 import ppi
from runs.contributions.l03_trmt61b import nd1
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class Nd1TailFormation(Component):
    source = (
        "Q9NVV4 RHEA:11332. PMID 21292163 ATP Km 0.1 mM, distinct "
        "from UTP Km 0.7 mM. Assume 1 U accessible ATP represents 1 mM "
        "locally, nonlimiting Mg and dilute message. Match 35 additions "
        "per T at 3 U ATP and unit dimer in the CO3 route. Each "
        "adenylate costs one ATP and liberates one PPi."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    incorporation = parameter((35 * 3.1 / 3) / (U * T), nonnegative=True)
    _speed = incorporation * enzyme * atp / (0.1 * U + atp)
    initiate = cycle(
        rate=_speed * bare / 15,
        per_cycle=[spend(1, bare), spend(15, atp), form(1, short), form(15, ppi)],
        publish_extent=True,
    )
    extend = cycle(
        rate=_speed * short / 35,
        per_cycle=[spend(1, short), spend(35, atp), form(1, ready), form(35, ppi)],
        publish_extent=True,
    )


bare = cell.stock(matrix, "mt_nd1_before_tail", U)
short = cell.stock(matrix, "short_tail_mt_nd1", U)
route = Nd1TailFormation(enzyme=active, bare=bare, short=short, ready=nd1, atp=atp_m, ppi=ppi)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {bare: 0 * U, short: 0 * U}
