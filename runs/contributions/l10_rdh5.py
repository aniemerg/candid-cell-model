"""MAR08710. In an RDH5-positive cohort compare ALDH1A1 cis acid
production from a finite aldehyde pulse at matched total NAD(H)
but differing initial redox ratio. Count alcohol, aldehyde and acid
as one retinoid each. RDH5 expression and loss stay with l11_rpe65.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_aldh1a1 import cis13
from runs.contributions.l11_rpe65 import rdh5
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cis13Redox(Component):
    source = (
        "Q92781 PMID 10588954 human cis retinol oxidation, RHEA:42059 "
        "and Human-GEM MAR08710 reversible pair. Assume rapid ER access, "
        "buffered H+, dilute cis isomers and the 11-cis model hazard "
        "0.25/T at 1 U each enzyme and cosubstrate. Equal reverse "
        "coefficient is provisional. No conversion of liver copy counts "
        "to active ER sites."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    reduction = parameter(0.25 / (U * U * T), nonnegative=True)
    oxidation = parameter(0.25 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=reduction * enzyme * aldehyde * nadh,
                   per_cycle=[move(1, aldehyde, alcohol), move(1, nadh, nad)], publish_extent=True)
    oxidize = cycle(rate=oxidation * enzyme * alcohol * nad,
                    per_cycle=[move(1, alcohol, aldehyde), move(1, nad, nadh)], publish_extent=True)


alcohol = cell.stock(cytosol, "13_cis_retinol", U)
route = Cis13Redox(enzyme=rdh5, aldehyde=cis13, alcohol=alcohol, nad=nad, nadh=nadh)
parts: tuple[Component, ...] = (route, Access(pool=cis13).named("cis13_retinal_access"))
start: dict[Stock, Quantity] = {alcohol: 0 * U}
