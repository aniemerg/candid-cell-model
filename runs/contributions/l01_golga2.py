"""PMIDs 26165940 and 33526712, mitotic Golgi fragments.
At equal inhibited TPX2 and cyclin B1:CDK1 vary accessible GM130.
Compare TPX2:AURKA formation and TACC3 phosphorylation. Count TPX2
across held, primed, released and kinase-bound pools. Importin remains
with GM130 after handoff and retains one phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_tacc3 import partner
from runs.contributions.l06_ireb2 import pair, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiSpindleRelease(Component):
    source = (
        "PMID 33526712 CDK1 phosphorylation at importin alpha S62 shifts "
        "binding preference. Assume phosphorylation while bound, rapid "
        "exchange without free intermediate, and negligible unprimed "
        "transfer during the pulse. Borrow 1 T unit-input CDK1 transfer "
        "and TPX2 encounter scales. Track dedicated inhibited cargo after "
        "envelope breakdown, leaving importin isoform unresolved."
    )
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    golgin: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=transfer * kinase * held * atp,
                  per_cycle=[move(1, held, primed), move(1, atp, adp)])
    displace = cycle(rate=exchange * primed * golgin,
                     per_cycle=[move(1, primed, retained), spend(1, golgin), form(1, released)],
                     publish_extent=True)


held, primed, golgin, retained = (
    cell.stock(cytosol, name, U) for name in (
        "importin_alpha_tpx2", "p_importin_alpha_tpx2", "mitotic_gm130_sites", "gm130_p_importin_alpha",
    )
)
parts: tuple[Component, ...] = (
    GolgiSpindleRelease(kinase=pair, atp=atp_c, adp=adp_c, held=held, primed=primed,
                        golgin=golgin, retained=retained, released=partner),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (held, primed, golgin, retained)}
