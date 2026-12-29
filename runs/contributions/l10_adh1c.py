"""Optional cytosolic gamma1 homodimer access to free retinoids.

Compare ALDH1A3 oxidation versus retinol esterification at matched
NAD+ and varying NADH. Each direction conserves the retinoid and
pyridine nucleotide counts. Exclude RBP1-bound forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hsd17b13 import retinal
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RetinoidExchange(Component):
    source = (
        "P00326 RHEA:10736. PMID 3676282 ADH1C*1 secondary alcohol "
        "Km values at pH 9, 25 C and 2.4 mM NAD+ are inapplicable "
        "to retinol. PMID 7943659 human class I gamma1 homodimer "
        "retinoid assays and PMC2884996 redox modeling motivate a "
        "lower-capacity reversible branch. Assume 0.1/T turnover "
        "versus unit ALDH1A3, shared site competition, unit U scales "
        "and unit equilibrium ratio at buffered pH. No measured bias."
    )
    enzyme: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    turnover = parameter(0.1 / T, nonnegative=True)
    _rate = turnover * enzyme / ((1 * U + alcohol + aldehyde) * (1 * U + nad + nadh))
    oxidize = cycle(rate=_rate * alcohol * nad,
                    per_cycle=[move(1, alcohol, aldehyde), move(1, nad, nadh)], publish_extent=True)
    reduce = cycle(rate=_rate * aldehyde * nadh,
                   per_cycle=[move(1, aldehyde, alcohol), move(1, nadh, nad)], publish_extent=True)


active = cell.stock(cytosol, "active_adh1c_gamma1_sites", U)
route = RetinoidExchange(enzyme=active, alcohol=retinol, aldehyde=retinal, nad=nad, nadh=nadh).named("adh1c_retinoidexchange")
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional hepatic enzyme cohort."),
    degradation(active, 0.05 / T, source="Borrow ALDH1A3 illustrative lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
