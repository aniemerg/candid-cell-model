"""At equal soluble template input vary available SEC61-TRAP. Follow
surface-cargo delay and the competing OST-B donor demand of soluble cargo.
Each translocating complex temporarily ties up one ribosome and one site.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_ost import other
from runs.contributions.l06_srpsec61 import site
from runs.contributions.translation import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LuminalTransit(Component):
    source = (
        "Reactome 99 R-HSA-9988097. Model soluble cargo after signal "
        "peptidase action. Pool initiation, targeting and cleavage into "
        "capture at an available SEC61-TRAP site. Targeting partners, "
        "amino acids and elongation energy buffered. Keep templates "
        "catalytic. Assume one skipped terminal acceptor per delivered "
        "chain eligible for l02_ost, following PMID 23530066. Match "
        "l02_bos unit template initiation at 1 U sites and 1 T transit. "
        "Use the same cytosol-indexed ER boundary as l02_ost."
    )
    template: Stock = reads_amount(U)
    channel: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    complex_: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    initiation = parameter(1 / (U * U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=initiation * template * channel * ribosome,
                    per_cycle=[move(1, ribosome, complex_), spend(1, channel)])
    deliver = cycle(rate=completion * complex_,
                    per_cycle=[move(1, complex_, ribosome), form(1, channel), form(1, lumen)],
                    publish_extent=True)


message = cell.stock(cytosol, "soluble_secretory_mrna", U)
occupied = cell.stock(cytosol, "sec61_trap_cleaved_soluble_80s", U)
transit = LuminalTransit(template=message, channel=site, ribosome=free, complex_=occupied, lumen=other)
parts: tuple[Component, ...] = (transit,)
start: dict[Stock, Quantity] = {message: 0 * U, occupied: 0 * U}
