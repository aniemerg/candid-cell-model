"""Resolve CIRBP enhancement on a supplied thioredoxin message pulse.

Q14011 row 414644 (IDA) and PMID 16513844, human RKO cells, TXN RNA
binding, ribosomal association and translation enhancement. Favor the
observed target-specific direction over generic repressor annotations
414667 (ISS) and 414672 (IEA). No obligatory translational silencing.

Vary binding at equal total templates. Follow translation completions
and l05_txnrd1.consume.reduce. Free + occupied message is conserved.
Both thioredoxin redox forms together gain one unit per completion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l05_txnrd1 as redox, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TxnRecruitment(Component):
    source = (
        "PMID 16513844. Represent one reversible 3' complex with eIF4G "
        "availability implicit. Assume rapid exchange on the translation "
        "timescale, doubling loading when occupied. Both template states "
        "draw on the same ribosome budget and share a completion pathway."
    )
    message: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    enhanced = parameter(2 / (U * T), nonnegative=True)
    bind = cycle(
        rate=association * message * factor,
        per_cycle=[spend(1, message), spend(1, factor), form(1, occupied)],
    )
    release = cycle(
        rate=dissociation * occupied,
        per_cycle=[spend(1, occupied), form(1, message), form(1, factor)],
    )
    recruit = flow(
        source=available, target=engaged, rate=enhanced * available * occupied, publish_total=True,
    )


message = cell.stock(cytosol, "txn_mrna", U)
factor = cell.stock(cytosol, "available_cirbp", U)
occupied = cell.stock(cytosol, "cirbp_txn_mrna", U)
engaged = cell.stock(cytosol, "txn_ribosomes", U)
binding = TxnRecruitment(message=message, factor=factor, occupied=occupied,
                         available=tr.free, engaged=engaged)
# Assume newly folded chains enter as dithiols. As in the redox cohort,
# neglect protein retirement over this short pulse. Count CIRBP as a closed
# cytosolic fraction with preexisting binding competence. Rates synthetic.
translate = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=redox.reduced,
).named("translate_txn")
parts: tuple[Component, ...] = (binding, translate)
start: dict[Stock, Quantity] = {message: 0 * U, factor: 0.5 * U, occupied: 0 * U, engaged: 0 * U}
