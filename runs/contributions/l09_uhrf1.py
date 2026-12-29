"""Nonproteolytic histone tagging competes for the nuclear donor pool.

R03 Q96T88 GO:0140234 and GO:0140248. Mol Cell 2017 PII
S1097276517307153 resolves DNMT1 RFTS recognition of H3-K18Ub/K23Ub.
Track an independent K18/K23 state on a subset of H3 tails, leaving K27
unchanged. K23-first ordering is an assumption. Each event spends one
effective donor package, here representing one transfer, without equating
the molecular cost to that of a degradative chain.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_phf20l1 import exposed
from runs.contributions.l09_spop import nuclear_donor, Tagging
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Recruitment(Component):
    source = (
        "Assume exposed K142me1 DNMT1 retains reader function. Occupancy "
        "excludes PHF20L1 binding and DCAF5 recognition during residence. "
        "Borrow 1 T association at 1 U and 2 T residence from l09_phf20l1. "
        "Keep histone marks after dissociation over this short pulse."
    )
    marked: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * marked * reader,
                 per_cycle=[spend(1, marked), spend(1, reader), form(1, occupied)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[spend(1, occupied), form(1, marked), form(1, reader)])


enzyme = cell.stock(nucleus, "active_uhrf1", U)
tail = cell.stock(nucleus, "h3_k18_k23_available", U)
single = cell.stock(nucleus, "h3_k23ub", U)
dual = cell.stock(nucleus, "h3_k18ub_k23ub", U)
occupied = cell.stock(nucleus, "h3_two_ub_dnmt1", U)
# Use the same low-load encounter law for both sites. Each active
# UHRF1 equivalent already includes permissive chromatin recruitment.
first = Tagging(ligase=enzyme, donor=nuclear_donor, client=tail, tagged=single).named("h3_k23_transfer")
second = Tagging(ligase=enzyme, donor=nuclear_donor, client=single, tagged=dual).named("h3_k18_transfer")
recruit = Recruitment(marked=dual, reader=exposed, occupied=occupied)
parts: tuple[Component, ...] = (
    first, second, recruit,
    synthesis(enzyme, 0.1 * U / T, source="Assume delivery maintaining 1 U competent enzyme."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T lifetime as for nuclear ligases."),
)
# Sum all four tail states. Single + twice (dual + occupied) counts
# donor expenditure. Include occupied in the intact DNMT1 balance.
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, tail: 0.25 * U, single: 0 * U, dual: 0 * U, occupied: 0 * U,
}
