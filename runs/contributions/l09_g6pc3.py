"""R-HSA-3262512. Represent the lumen-facing ER enzyme in the
same ER subset of cytosol as G6PC1. Vary G6PC3 without requiring
hepatic or islet cohorts. Reuse G6PC1 allocation against H6PD.
ADPGK sees glucose and G6PT sees Pi from the same hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_minpp1 import pi
from runs.contributions.l10_adpgk import g6p, glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BasalGlucoseRelease(Component):
    source = (
        "PMID 12965222, human G6PC3 in CHO cells shows higher apparent "
        "G6P Km than G6PC1. Assume twofold for illustration using the "
        "1.04 mM G6PC1 reference and 1 mM/U of l11_g6pc1. Borrow 1/T "
        "maximal turnover to isolate affinity. Buffer water and pH. "
        "Exclude competing phosphosugars from this G6P-only comparison."
    )
    enzyme: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    half = parameter(2.08 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * enzyme * sugar / (half + sugar),
                      per_cycle=[move(1, sugar, product), form(1, phosphate)], publish_extent=True)


active = cell.stock(cytosol, "er_active_g6pc3", U)
parts: tuple[Component, ...] = (
    BasalGlucoseRelease(enzyme=active, sugar=g6p, product=glucose, phosphate=pi),
    synthesis(active, 0.01 * U / T, source="Assume 0.1 U basal enzyme, one tenth of G6PC1 pulse."),
    degradation(active, 0.1 / T, source="Borrow G6PC1 effective 10 T residence."),
)
start: dict[Stock, Quantity] = {active: 0.1 * U}
