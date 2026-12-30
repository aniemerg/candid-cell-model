"""Carry a TRMT1L-marked tRNA-Tyr cohort through U20 modification.

Q8N5C7 RHEA:62432. PMID 31804502 Fig 4 identified human Tyr and Cys
tRNAs as DTWD1 clients at position 20, distinct from DTWD2 at 20a.
Select Tyr after ligation and G27 modification. This order is assumed.
Allow existing direct export to compete. The resolved branch passes
through DUS1L before YARS1. This tracks maturation time without assuming
that the U20 mark is a prerequisite for D16/D17 formation.

Compare positive enzyme with zero at matched TRMT1L flux. One donor
gives MTA for MTAP per new mark. Count RNA across marked nuclear forms,
DUS1L intermediates and YARS1 carriers, excluding duplicate input pulses.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.l04_dtwd2 import mta
from runs.contributions.l04_dus1l import initial
from runs.contributions.l06_trmt1l import marked
from runs.contributions.l07_kmt2a import sam
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class TyrU20Transfer(Component):
    source = (
        "Borrow DTWD2 1/T transfer at 4 U SAM and unit enzyme and "
        "TRMT1L 1 T mean export. Share 2/T nuclear substrate with the "
        "direct export route. Assume buffered protons."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    cytosolic: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    transfer = cycle(rate=activity * enzyme * substrate * donor,
                     per_cycle=[move(1, substrate, product), move(1, donor, released)], publish_extent=True)
    export = flow(source=product, target=cytosolic, rate=transit * product, publish_total=True)


active = cell.stock(nucleus, "active_dtwd1", U)
product = cell.stock(nucleus, "tyr_trna_dimethyl_g27_acp3u20", U)
route = TyrU20Transfer(enzyme=active, substrate=marked, product=product, donor=sam,
                      released=mta, cytosolic=initial)
# DTWD1 (UniProt Q8N5C7, RHEA:62432) supplies the nucleus pool read by TyrU20Transfer.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "DTWD1", active, 0.1 * U / T,
    source='Match nuclear DTWD2 steady supply at 1 U.',
    route="nuclear", existing_message=True,
)
loss = degradation(active, 0.1 / T, source="Borrow DTWD2 mean lifetime of 10 T.")
parts: tuple[Component, ...] = (route, *expression_birth.parts, loss)
start: dict[Stock, Quantity] = {active: 1 * U, product: 0 * U}
start.update(expression_birth.start)
