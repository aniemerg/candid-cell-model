"""Human-GEM MAR04558. Follow cytosolic exposure to MAOA product
before l03_indoleacetate matrix entry. Human class I gamma-gamma
ADH reduces 5-HIAL with NADH (PMID 10336614) and class I enzymes
oxidize 5-HTOL (PMID 2429655). Use l10_adh1c sites without a new
enzyme allotment. Restrict to negligible free retinoids and omit
dismutation in this redox exchange scenario. Buffer protons.

At equal serotonin input and total cytosolic pyridine nucleotide,
vary NADH fraction and compare matrix 5-HIAA accumulation. Count
one indole in each aldehyde, alcohol and acid and one NADH oxidized
per net reduction. MAOA already accounts for peroxide and nitrogen.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_adh1c import active, nad, nadh
from runs.contributions.l10_maoa import aldehyde
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IndoleExchange(Component):
    source = (
        "PMID 10336614 gamma-gamma 5-HIAL Km 33 micromolar, "
        "kcat 400/min. Assume 100 micromolar/U, equal alcohol "
        "midpoint pending calibration, shared binding and unit "
        "cofactor scales. Use symmetric 1/T saturated turnover "
        "to isolate redox effects without mapping minutes to T."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * enzyme / ((0.33 * U + aldehyde + alcohol) * (1 * U + nad + nadh))
    reduce = cycle(rate=_capacity * aldehyde * nadh,
                   per_cycle=[move(1, aldehyde, alcohol), move(1, nadh, nad)], publish_extent=True)
    oxidize = cycle(rate=_capacity * alcohol * nad,
                    per_cycle=[move(1, alcohol, aldehyde), move(1, nad, nadh)], publish_extent=True)


alcohol = cell.stock(cytosol, "5_hydroxytryptophol", U)
parts: tuple[Component, ...] = (
    Access(pool=aldehyde).named("cytosolic_5hial_access"),
    IndoleExchange(enzyme=active, aldehyde=aldehyde, alcohol=alcohol, nad=nad, nadh=nadh),
)
start: dict[Stock, Quantity] = {alcohol: 0 * U}
