"""Q6P1X5, Q15545 and doi:10.1038/s41594-023-01026-3.
Human co-translational assembly centers on TAF1. Resolve the
supply of TAF2 and TAF7 from mature templates and capture by
matched remaining components including nascent TAF1 and TBP.
This is an effective commitment, not an isolated TAF2:TAF7 dimer.
Assume rapid completion and import. PMID 16407123 supports TAF7
inhibition of TAF1 and release at initiation. Lump promoter
engagement into release of a competent TAF1 unit, not a new Pol II
event. Released nuclear TAF7 is distinct from cytosolic input.

Compare matched TAF2 and partial assemblies with increasing TAF7
template for occupied ribosomes, active nuclear TAF1 and CCND1
promoter acetylation. Each assembly carries one TAF2 and TAF7
until activation. TAF2 remains with the active pool through turnover.
The existing baseline TFIID source accounts for other cohorts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_taf1 as promoter, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class TfiidCompletion(Component):
    source = "Assume 1 T unit-partner assembly and 1 T activation like promoter initiation."
    partial: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    seventh: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    activation = parameter(1 / T, nonnegative=True)
    complete = cycle(rate=assembly * partial * second * seventh,
                     per_cycle=[move(1, partial, inhibited), spend(1, second), spend(1, seventh)])
    activate = cycle(rate=activation * inhibited,
                     per_cycle=[move(1, inhibited, available), form(1, released)], publish_extent=True)


partial = cell.stock(cytosol, "tfiid_sets_without_taf2_taf7", U)
inhibited = cell.stock(nucleus, "tfiid_taf7_inhibited", U)
released = cell.stock(nucleus, "released_taf7", U)
targets = {
    name: tuple(cell.stock(cytosol, name + suffix, U)
                for suffix in ("_message", "_inactive", "_ribosomes", "_assembly_ready"))
    for name in ("taf2", "taf7")
}
parts: tuple[Component, ...] = (
    # Borrow generic template lifetime 4 T, 1/(U T) loading and 1/T completion.
    *(part for name, (message, inactive, busy, protein) in targets.items() for part in (
        tr.MessageDecay(message=message, inactive=inactive).named(name + "_decay"),
        tr.Translation(message=message, free=tr.free, engaged=busy, product=protein).named("translate_" + name),
        Access(pool=protein).named(name + "_assembly_access"),
        degradation(protein, 0.05 / T, source="Borrow TFIID lifetime of 20 T."),
    )),
    TfiidCompletion(partial=partial, second=targets["taf2"][3], seventh=targets["taf7"][3],
                    inhibited=inhibited, available=promoter.active, released=released),
)
start: dict[Stock, Quantity] = {partial: 0 * U, inhibited: 0 * U, released: 0 * U}
start.update({s: 0 * U for pools in targets.values() for s in pools})
