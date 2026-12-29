"""MAR09726. Compare MTHFS activation and SHMT1 availability
during a stored 5-formyl-THF pulse at low FIGLU. Transfer one C1
to glutamate and return one THF without charging ATP. Do not feed
N-formylglutamate to the distinct formimino pathway.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_ftcd import active
from runs.contributions.l05_shmt1 import thf
from runs.contributions.l06_mthfs import stored
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MinorFormylTransfer(Component):
    source = (
        "O95954 assignment and direction from Human-GEM only. Pig liver "
        "PMID 6883161 shared sites, formyltransferase Vmax about 0.03% "
        "of formiminotransferase in the opposite direction. Use that "
        "ratio solely as a sensitivity scale for l01_ftcd dilute "
        "1/(U² T) activity, assuming similar binding and low product. "
        "Default off pending human directional kinetics. H+ buffered."
    )
    sites: Stock = reads_amount(U)
    folate: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    enabled = parameter(0, within=(0, 1))
    rate = parameter(0.0003 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=enabled * rate * sites * folate * acceptor,
                     per_cycle=[move(1, folate, free), move(1, acceptor, modified)],
                     publish_extent=True)


product = cell.stock(cytosol, "n_formyl_glutamate", U)
route = MinorFormylTransfer(sites=active, folate=stored, free=thf, acceptor=glutamate, modified=product)
parts: tuple[Component, ...] = (route, Access(pool=stored).named("five_formyl_thf_access"))
start: dict[Stock, Quantity] = {product: 0 * U}
