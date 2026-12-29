"""MAR02801 nominates SLC22A5 for ER exchange. Use the supported
apical renal transport step instead. PMID 11406104 human OCTN2
vesicles show one Na per free L-carnitine. No ER localization or
palmitoylcarnitine counterflow inferred. PMID 9685390 human OCTN2
in HEK293 gave Km 4.34 µM. Use 0.00434 U at the CPT1B scale 1 mM/U.

At fixed filtrate Na compare SMCT2 uptake and CPT1 ester formation
during an external carnitine pulse. Count carnitine across filtrate,
cytosol, matrix and their esters. Each inward transfer adds one Na
to the pump pool and removes one from filtrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import carnitine
from runs.contributions.l08_smct2 import na
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CarnitineUptake(Component):
    source = (
        "Approximate initial uptake with inward voltage drive and "
        "independent saturation. Borrow SMCT2 Na midpoint 3 U and "
        "1/T maximum turnover. Ignore other organic substrates."
    )
    active: Stock = reads_amount(U)
    filtered: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    half = parameter(0.00434 * U, within=(0.00001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    uptake = cycle(
        rate=turnover * active * filtered / (half + filtered) * no / (3 * U + no),
        per_cycle=[move(1, filtered, cyt), move(1, no, ni)], publish_extent=True,
    )


filtered = cell.stock(cytosol, "proximal_filtrate_carnitine", U)
active = cell.stock(cytosol, "apical_octn2", U)
route = CarnitineUptake(active=active, filtered=filtered, cyt=carnitine, no=na, ni=sodium_in)
parts: tuple[Component, ...] = (
    route, Access(pool=na).named("proximal_filtrate_sodium_access"),
    synthesis(active, 0 * U / T, source="Optional renal apical delivery."),
    degradation(active, 0.05 / T, source="Borrow SMCT2 surface lifetime 20 T."),
)
start: dict[Stock, Quantity] = {filtered: 0 * U, active: 0 * U}
