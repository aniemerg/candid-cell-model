"""Opposing isomer preferences on a single Ser5P termination cohort.

Q9GZU7 RHEA:20629. PMID 17157258 supports human Scp1 recognition of
CTD Ser5 phosphate. PMID 26332362 finds strong trans preference for
Scp1 and cis specificity for Ssu72. Use the same rapid isomer mixture
as l04_ssu72. Approximate trans preference as exclusive. Access at
termination is conditional, not a general assignment of Scp1 function.

With a nonzero PNUTS termination fraction compare equal active Scp1
and Ssu72 at different cis fractions, then reduce Scp1 alone. Follow
their extents and polymerase available to Mediator. One modeled label
per polymerase. Every exit returns one polymerase and one phosphate.
Use the existing pause allocation, implicit water and rapid Pi exchange.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions.l04_pnuts import terminating
from runs.contributions.l04_ssu72 import CTDReset, parts as reset_parts
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus


ssu72, = (part for part in reset_parts if isinstance(part, CTDReset))


class TransCtdReset(Component):
    source = "PMID 26332362. Match SSU72's illustrative activity on a fully accessible pool."
    enzyme: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    erase = cycle(
        rate=activity * enzyme * paused * (1 - ssu72.cis),
        per_cycle=[move(1, paused, polymerase), form(1, phosphate)], publish_extent=True,
    )


active = cell.stock(nucleus, "mg_ctdsp1", U)
start: dict[Stock, Quantity] = {active: 0 * U}
reset = TransCtdReset(enzyme=active, paused=terminating, polymerase=ac.free, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    reset,
    pt.synthesis(active, 0 * U / T, source="Optional nuclear Mg-loaded enzyme cohort."),
    pt.degradation(active, 0.1 / T, source="Borrow SSU72 mean lifetime of 10 T."),
)
