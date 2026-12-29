"""Q9BW71. Does capture before a vacancy opens favor canonical refill?

PMID 38334665 reports HIRIP3 association with H2A-H2B in HeLa
and canonical histone deposition in vitro. Select the canonical
dimer exposed by SRCAP and reuse vacant positions after ANP32E.
Assume one dimer per occupied chaperone with no direct handoff.
In vitro H2A.Z binding and CK2-dependent marking are outside this
comparison. Only free displaced dimers expose the l07_h2ar3 proxy.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_h2az_return import gap
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_srcap import displaced
from runs.nuclear_inventory import cell, nucleus, h2a
from runs.protein_turnover import degradation, synthesis


class CanonicalRefill(Component):
    source = "Borrow ANP32E unit encounter and 2 T release. Match NAP1L1 refill at unit vacancy."
    free: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    deliver = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=encounter * free * cargo, per_cycle=[spend(1, free), move(1, cargo, held)])
    release = cycle(rate=escape * held, per_cycle=[form(1, free), move(1, held, cargo)])
    refill = cycle(rate=deliver * vacant * held,
                   per_cycle=[form(1, free), spend(1, vacant), move(1, held, restored)],
                   publish_extent=True)


free = cell.stock(nucleus, "available_hirip3", U)
held = cell.stock(nucleus, "hirip3_h2a_h2b", U)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=displaced).named("displaced_h2a_access"),
    RemodelerAccess(pool=held).named("hirip3_bound_access"),
    RemodelerAccess(pool=free).named("hirip3_free_access"),
    CanonicalRefill(free=free, cargo=displaced, held=held, vacant=gap, restored=h2a),
    synthesis(free, 0 * U / T, source="Conditional nuclear HIRIP3 input."),
    degradation(free, 0.1 / T, source="Borrow NAP1L1 10 T lifetime for free chaperone."),
)
# Compare R3 transfer and VPS72-driven variant refill across HIRIP3
# inputs at fixed eviction. Include held in canonical dimer and
# chaperone totals but never as an occupied nucleosomal position.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
