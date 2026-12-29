"""P53667, PMID 10652353, Reactome 99 R-HSA-3928577 and
R-HSA-3928608. Borrow ROCK-dependent LIMK1 Thr508 activation for
ROCK2. Compete with TESK1 for the same cofilin Ser3. Approximate
net filament loss after cofilin severing and end disassembly in the
dilute cofilin regime. No claim about filament number.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.destinations import filament
from runs.contributions.l01_tesk1 import cofilin, marked
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_rock2 import limk, activated
from runs.expression_inventory import actb_protein


class CofilinControl(Component):
    source = (
        "Finite kinase pulse with 4 T active residence before effective "
        "dephosphorylation. Match TESK1 unit-input phosphorylation and "
        "share cofilin at 2/T. Assume unit free cofilin doubles the basal "
        "0.1/T filament loss. Exclude marked cofilin from this activity. "
        "Use l12_adducin allocation for filament."
    )
    enzyme: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reversal = parameter(0.25 / T, nonnegative=True)
    turnover = parameter(0.1 / (U * T), nonnegative=True)
    inhibit = cycle(rate=transfer * enzyme * free * atp,
                    per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)
    reset = cycle(rate=reversal * enzyme, per_cycle=[move(1, enzyme, resting), form(1, pi)])
    release = flow(source=polymer, target=monomer, rate=turnover * free * polymer, publish_total=True)


reaction = CofilinControl(enzyme=activated, resting=limk, free=cofilin, marked=marked,
                          polymer=filament, monomer=actb_protein, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (reaction,)
# l12_rock2 owns both LIMK1 states. Total kinase and total cofilin are fixed.
start: dict[Stock, Quantity] = {}
