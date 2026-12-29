"""Human-GEM 2.2.0 MAR04592 (CC BY 4.0), RHEA:27448.
Compare SORD partition and XYLB delivery across free D-xylose
inputs, excluding Golgi UDP-xylose. One five-carbon skeleton and
one pyridine nucleotide retained in each direction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dcxr import xylitol
from runs.contributions.l02_akr1b1 import enzyme, nadph, nadp
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class XyloseReduction(Component):
    source = (
        "P15121, PMID 2492526 human muscle aldose reductase substrate "
        "table. Transfer xylose/glucose ratios only (49.3/651 apparent "
        "Km and 0.85/0.614 turnover), scaling the activated glucose "
        "reference 0.68 U and 1/T at unit NADPH. Assume buffered H+, "
        "low competition from other sugars, 1 U product scale and "
        "weak reverse coefficient 0.01 for a sensitivity comparison."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    half = parameter((0.68 * 49.3 / 651) * U, within=(0.001, 1000))
    activity = parameter((0.85 / 0.614) / (U * T), nonnegative=True)
    reverse = parameter(0.01, nonnegative=True)
    _s = sugar / half
    _a = alcohol / (1 * U)
    _sites = activity * enzyme / (1 + _s + _a)
    reduce = cycle(rate=_sites * donor * _s,
                   per_cycle=[move(1, sugar, alcohol), move(1, donor, spent)], publish_extent=True)
    oxidize = cycle(rate=reverse * _sites * spent * _a,
                    per_cycle=[move(1, alcohol, sugar), move(1, spent, donor)], publish_extent=True)


xylose = cell.stock(cytosol, "d_xylose", U)
parts: tuple[Component, ...] = (
    XyloseReduction(enzyme=enzyme, sugar=xylose, alcohol=xylitol, donor=nadph, spent=nadp),
    Access(pool=xylitol).named("cytosolic_xylitol_access"),
)
start: dict[Stock, Quantity] = {xylose: 0 * U}
