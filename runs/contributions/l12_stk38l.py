"""Q9Y2H1, PMC3604723. NDR2 phosphorylation of Rabin8 Ser272
shifts binding from phosphatidylserine to Sec15. Use a finite
PS-associated precursor, distinct from prelocalized basal RAB3IP.
Borrow the shared EXOC6B-containing exocyst as the Sec15 source.
Resolve localization only, preserving l08_rabin8 catalytic parameters.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_rabin8 import gef
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_exocyst import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RabinTargeting(Component):
    source = (
        "PS remains on the carrier. Assume one Rabin8 per exocyst, "
        "1/T marking and docking at unit inputs and 1 T mean residence. "
        "Lump phosphatase reset with release to basal GEF. Restrict "
        "the pulse to precursors taking this route."
    )
    kinase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * precursor * atp,
                 per_cycle=[move(1, precursor, marked), move(1, atp, adp)])
    capture = cycle(rate=binding * marked * tether,
                    per_cycle=[move(1, marked, held), spend(1, tether)])
    deliver = cycle(rate=release * held,
                    per_cycle=[move(1, held, localized), form(1, tether), form(1, pi)], publish_extent=True)


kinase, precursor, marked, held = (
    cell.stock(cytosol, name, U) for name in (
        "active_ndr2", "rab3ip_ps_associated", "rab3ip_pser272", "exoc6b_rab3ip_pser272",
    )
)
reaction = RabinTargeting(kinase=kinase, precursor=precursor, marked=marked, tether=free,
                          held=held, localized=gef, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(kinase, 0 * U / T, source="Optional epithelial active NDR2 pulse."),
    degradation(kinase, 0.1 / T, source="Borrow basal Rabin8 10 T residence."),
)
# Count held with exocyst and Rabin8, both held and marked with phosphate.
start: dict[Stock, Quantity] = {s: 0 * U for s in (kinase, precursor, marked, held)}
