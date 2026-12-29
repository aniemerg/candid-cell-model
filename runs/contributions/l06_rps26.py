"""At equal RPS26 mRNA compare free and TSR2-held eS26 and RIOK1
cleavage. Include free, held, incorporated and lost eS26 in the product
balance. Translation itself consumes ribosome time before new 40S appears.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l05_riok1 import rps26
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EscortReserve(Component):
    source = (
        "P62854 and DOI 10.1038/s41467-018-06160-x human TSR2:eS26 "
        "binding. Assume an accessible cytosolic escort pulse with one "
        "protected cargo per escort and free cargo required at RIOK1. "
        "No import order inferred. Borrow unit input capture and 2 T "
        "residence from cap binding. Omit escort turnover over the pulse."
    )
    protein: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=binding * protein * escort,
                    per_cycle=[move(1, protein, held), spend(1, escort)])
    detach = cycle(rate=release * held,
                   per_cycle=[move(1, held, protein), form(1, escort)], publish_extent=True)


message, engaged, escort, held = (
    cell.stock(cytosol, name, U) for name in ("rps26_mrna", "rps26_ribosomes", "free_tsr2", "tsr2_rps26")
)
translate = tr.Translation(message=message, free=tr.free, engaged=engaged, product=rps26).named("translate_rps26")
parts: tuple[Component, ...] = (
    translate, EscortReserve(protein=rps26, escort=escort, held=held),
    Access(pool=rps26).named("rps26_access"),
    degradation(rps26, 0.1 / T, source="Free eS26 lifetime 10 T as for RPS15. No bulk hours mapping."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, escort, held)}
