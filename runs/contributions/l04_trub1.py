"""PMID 32926445. Human TRUB1 binds pri-let-7 and promotes
processing independently of pseudouridylation. Assume this state
excludes LIN28B and favors cropping by the existing Microprocessor.
No direct protein interaction required. Use an optional nuclear
allotment separate from cytosolic CDC6 modification.

Compare nuclear TRUB1 pulses at fixed LIN28B and transcription for
retention and Dicer delivery. Include bound in TRUB1 and hairpin
totals. Each crop returns one TRUB1 and one paired flank set. The
same effective export assumption applies as for unassisted cropping.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l04_lin28b as processing
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AssistedLet7(Component):
    source = "Assume twice basal cropping at unit Microprocessor, unmeasured in U and T."
    bound: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    processor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    flanks: Stock = reads_amount(U)
    activity = parameter(2 / (U * T), nonnegative=True)
    crop = cycle(rate=activity * bound * processor,
                 per_cycle=[move(1, bound, precursor), form(1, reader), form(1, flanks)],
                 publish_extent=True)


reader = cell.stock(nucleus, "nuclear_trub1", U)
bound = cell.stock(nucleus, "trub1_pri_let7", U)
parts: tuple[Component, ...] = (
    synthesis(reader, 0 * U / T, source="Optional nuclear TRUB1 input."),
    degradation(reader, 0.1 / T, source="Borrow 10 T Microprocessor free lifetime."),
    Access(pool=reader).named("nuclear_trub1_access"),
    Access(pool=bound).named("trub1_let7_access"),
    # Match LIN28B association at unit factor and 2 T reversible residence.
    CapPartner(cap=processing.dicer.primary, partner=reader, occupied=bound,
               association=1 / (U * T)).named("trub1_let7_capture"),
    AssistedLet7(bound=bound, reader=reader, processor=processing.processor,
                 precursor=processing.dicer.precursor, flanks=processing.flanks),
)
start: dict[Stock, Quantity] = {reader: 0 * U, bound: 0 * U}
