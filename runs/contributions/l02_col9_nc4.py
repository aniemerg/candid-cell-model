"""R-HSA-1564184. Count alpha1(IX) NC4 loss in deposited matrix.

PMID 17951262 identifies released NC4-containing products after
MMP13 action on cartilage. PMID 11277078 describes loss of this
domain before more extensive cartilage turnover. Select the short
release product, leaving COL3 with the retained matrix. Supply a
separate already deposited type IX pulse because l02_col9a1 loses
identity in the mixed Golgi linker pool. No new fibril synthesis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_mmp13 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CartilageDomainRelease(Component):
    source = (
        "Use one exposed alpha1 NC4 per alpha1/2/3 heterotrimer. "
        "Borrow MMP13 type II 1 T capture at unit free enzyme. "
        "Assume shorter 1 T residence for single domain release "
        "than serial triple-chain cleavage. No change assigned to "
        "the other two chains. Buffer water."
    )
    free: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    domain: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    cut = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * free * intact, per_cycle=[move(1, intact, held), spend(1, free)])
    clip = cycle(rate=cut * held,
                 per_cycle=[move(1, held, retained), form(1, free), form(1, domain)], publish_extent=True)


intact, held, retained, domain = states = tuple(
    cell.stock(cytosol, "matrix_collagen_ix_" + label, U)
    for label in ("nc4_exposed", "nc4_mmp13", "nc4_removed", "released_nc4")
)
route = CartilageDomainRelease(free=active, intact=intact, held=held, retained=retained, domain=domain)
parts: tuple[Component, ...] = (route,)
# At matched type II and XI input compare II/XI pairing over different
# IX loads. Count held in MMP13 totals. Intact + held + retained tracks
# backbone, intact + held + domain tracks NC4.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
