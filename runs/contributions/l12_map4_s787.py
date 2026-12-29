"""P27816. PMID 10791892, human MAP4 fragment and p34cdc2
experiments support reduced tubulin polymerization activity with
Ser787 modification. Resolve a distinct soluble MAP4 recruitment
route alongside MARK-mediated loss from existing lattice.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_map4 import free, protected, atp_c, adp_c
from runs.contributions.l06_ift74 import soluble
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Map4Growth(Component):
    source = (
        "Assume one incorporated soluble dimer becomes the shared "
        "protected footprint. Use half the preformed lattice capture "
        "coefficient for growth. Buffer tubulin nucleotide as in IFT74. "
        "Use 1 T CDK1 transfer at unit kinase and ATP. Test complete "
        "loss of promotion and rebinding on phosphorylation as an "
        "upper bound. Keep the single mark for this mitotic pulse."
    )
    factor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    incorporated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    incorporate = cycle(rate=capture * factor * dimer,
                        per_cycle=[move(1, dimer, incorporated), spend(1, factor)], publish_extent=True)
    mark = cycle(rate=transfer * kinase * factor * atp,
                 per_cycle=[move(1, factor, marked), move(1, atp, adp)])


marked = cell.stock(cytosol, "map4_pser787", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("soluble_map4_access"),
    Map4Growth(factor=free, kinase=pair, marked=marked, dimer=soluble, incorporated=protected,
               atp=atp_c, adp=adp_c),
)
# Compare spindle tubulin and protected footprints across CDK1 inputs.
# Sum free, protected and both distinct modified forms for total MAP4.
start: dict[Stock, Quantity] = {marked: 0 * U}
