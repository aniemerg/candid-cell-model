"""R-HSA-5173192. POFUT2 selects folded TSRs in the ER.

PMID 25544610 Fig 5 shows faster folded TSR accumulation with POFUT2
and GDP-fucose. Model reversible folding before transfer and stable
folded product during the pulse. Count one site per repeat. The EMI
and TSR routes share l02_fut10 donor allocation. Extension by B3GLCT
then competes with UGGT2 for UDP-glucose. No secretion inferred.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l02_b3glct import acceptor
from runs.contributions.l06_pofut4 import gdp, lumen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FoldedTsrTransfer(Component):
    source = (
        "PMID 22588082 Fig S2, recombinant human POFUT2 and TSR4, "
        "Km GDP-fucose 9.8 and TSR4 29.5 micromolar, kcat 144/min. "
        "Assume 10 micromolar per U in ER, as for POFUT1. Use separable "
        "saturation and 1/T turnover like POFUT1, no mapping to minutes. "
        "Assume 1 T reversible folding lifetimes, buffered redox partners."
    )
    active: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    donor_half = parameter(0.98 * U, within=(0.001, 1000))
    site_half = parameter(2.95 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    folding = parameter(1 / T, nonnegative=True)
    unfolding = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(site, capacity=ceiling * site, grant=proportional)
    fold = flow(source=waiting, target=site, rate=folding * waiting)
    reopen = flow(source=site, target=waiting, rate=unfolding * site)
    transfer = cycle(
        rate=turnover * active * site / (site_half + site) * donor / (donor_half + donor),
        per_cycle=[move(1, site, product), move(1, donor, released)], publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_pofut2", U)
bare = cell.stock(cytosol, "er_eligible_folded_tsr", U)
waiting = cell.stock(cytosol, "er_unfolded_tsr", U)
parts: tuple[Component, ...] = (
    FoldedTsrTransfer(active=active, waiting=waiting, site=bare, donor=lumen, product=acceptor, released=gdp),
    synthesis(active, 0.05 * U / T, source="Assume unit active supply as for POFUT4."),
    degradation(active, 0.05 / T, source="Borrow POFUT4 mean residence of 20 T."),
)
# At equal unfolded pulse compare B3GLCT extension across POFUT2 loads.
# Waiting + bare + O-fucose + extended disaccharide conserves the repeat.
start: dict[Stock, Quantity] = {active: 1 * U, bare: 0 * U, waiting: 0 * U}
