"""R-HSA-4570467. Optional U3-dependent expansion of SSU processing.

PMID 20797632 links NOP58 SUMO sites to snoRNA binding and U3 reporter
localization in human cells. Count a single mark at K467 or K497, using
Reactome's SUMO1 assignment without assuming experimental paralog
specificity. Human SSU processome structures (PMID 34516797) motivate
one U3 per extra factor set. Feed the existing reusable pool only from
a finite cohort of otherwise complete, U3-deficient assembly partners.
No change to preassembled sets or their recycling.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_processome import available
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class U3Capture(Component):
    source = (
        "Assume one effective NOP58 slot per U3. Borrow PCNA transfer "
        "at 0.1/(U T). Use 1 T capture at unit inputs, twice as fast "
        "when modified. Only the direction is experimental. Lump "
        "nucleolar delivery and tag release into completion, assuming "
        "nonlimiting deconjugation during final assembly."
    )
    protein: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    transfer = parameter(0.1 / (U * T), nonnegative=True)
    basal = parameter(1 / (U * T), nonnegative=True)
    enhanced = parameter(2 / (U * T), nonnegative=True)
    tag = cycle(
        rate=transfer * donor * protein,
        per_cycle=[move(1, donor, empty), move(1, protein, tagged)],
    )
    assemble = cycle(
        rate=basal * protein * precursor,
        per_cycle=[spend(1, protein), move(1, precursor, complete)],
    )
    assisted = cycle(
        rate=enhanced * tagged * precursor,
        per_cycle=[spend(1, tagged), move(1, precursor, complete), form(1, sumo)],
        publish_extent=True,
    )


nop58 = cell.stock(nucleus, "assembly_ready_nop58", U)
marked = cell.stock(nucleus, "sumo1_nop58", U)
u3 = cell.stock(nucleus, "u3_and_partner_sets_lacking_nop58", U)
assembly = U3Capture(
    protein=nop58, tagged=marked, donor=charged, empty=free,
    sumo=released, precursor=u3, complete=available,
)
parts: tuple[Component, ...] = (
    assembly, Access(pool=nop58).named("nop58_access"), Access(pool=u3).named("u3_sets_access"),
)
start: dict[Stock, Quantity] = {nop58: 0 * U, marked: 0 * U, u3: 0 * U}
