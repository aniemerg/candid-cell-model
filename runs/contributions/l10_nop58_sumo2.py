"""R-HSA-4570489. Four SUMO2:UBE2I donors for NOP58 Lys467/Lys497.

Follow two initial modifications then one extension per site, in an
assumed order. Reactome's two tags per site illustrate chains of unknown
length. PMID 20797632 links modification to snoRNA capture in human
cells. Keep l10_nop58 as the only basal and SUMO1 assembly owner.
Ignore mixed chains. Count a single NOP58 in each intermediate, weighted
by chain load for SUMO2 balance. The shared U8 route needs free NOP58.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_processome import available
from runs.contributions.l09_arf import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nop58 import nop58, u3
from runs.contributions.l10_sumo2 import charged, mature
from runs.nuclear_inventory import cell, nucleus


class NopLoading(Component):
    source = (
        "Assume direct transfer by charged nuclear UBC9 as for SUMO1 "
        "at 0.1/(U T). No E3 identity assigned. Upstream loading owns "
        "ATP use. Return one UBC9 per transferred SUMO2."
    )
    protein: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * T), nonnegative=True)
    add = cycle(rate=activity * donor * protein,
                per_cycle=[move(1, protein, tagged), move(1, donor, discharged)], publish_extent=True)


def delivery(protein: Stock, count: int) -> Component:
    class TaggedCapture(Component):
        source = (
            "Assume the SUMO1 twofold U3 capture gain after any tag, "
            "with rapid deconjugation at delivery. Return all SUMO2 "
            "to mature pool without repeated basal assembly."
        )
        tagged: Stock = reads_amount(U)
        partners: Stock = reads_amount(U)
        complete: Stock = reads_amount(U)
        released: Stock = reads_amount(U)
        activity = parameter(2 / (U * T), nonnegative=True)
        assemble = cycle(
            rate=activity * tagged * partners,
            per_cycle=[spend(1, tagged), move(1, partners, complete), form(count, released)],
            publish_extent=True,
        )

    return TaggedCapture(tagged=protein, partners=u3, complete=available,
                         released=mature).named(f"nop58_sumo2_capture_{count}")


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
previous = nop58
for count in range(1, 5):
    tagged = cell.stock(nucleus, f"nop58_sumo2_{count}", U)
    start[tagged] = 0 * U
    parts += (
        NopLoading(protein=previous, donor=charged, tagged=tagged,
                   discharged=free).named(f"nop58_sumo2_load_{count}"),
        delivery(tagged, count),
    )
    if count < 4:
        parts += (Access(pool=tagged).named(f"nop58_sumo2_access_{count}"),)
    previous = tagged
