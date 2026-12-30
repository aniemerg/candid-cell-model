"""An ER membrane oxidation competes with progesterone recovery.

Supply one U each of 17-alpha,20-alpha-dihydroxypregn-4-en-3-one and
20-alpha-dihydroprogesterone. Each oxidation spends one of the same
ER-accessible NAD units. The second feeds the progesterone stock of
l11_hsd3b2. Count both extents for NADH but only the second for that
stock. Keep the local cofactor cohort separate from bulk cytosol since
exchange across the membrane is unresolved. No claim about sidedness.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share,
)
from runs.contributions.l11_hsd3b2 import product as progesterone
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SteroidOxidations(Component):
    source = (
        "R03 P37059 rows 254495 (TAS) and 254506 (IDA). PMID 10385431 "
        "supports ER localization and 20-alpha-dihydroprogesterone "
        "oxidation. PMC2736091 human HSD17B2 estradiol studies report "
        "weak apparent NADP+ affinity. Borrow NAD+ preference for both "
        "20-alpha oxidations. Assume equal substrate scales of 1 U and "
        "competing occupancy with a synthetic 1/T maximum per enzyme at "
        "unit NAD. Protons buffered. Allow up to one NAD pool per T."
    )
    enzyme: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    diol: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(1 / T, nonnegative=True)
    access = share(nad, capacity=ceiling * nad, grant=proportional)
    _capacity = activity * enzyme * nad / (diol + alcohol + 1 * U)
    oxidize = cycle(
        rate=_capacity * diol,
        per_cycle=[move(1, diol, hydroxy), move(1, nad, nadh)], publish_extent=True,
    )
    recover = cycle(
        rate=_capacity * alcohol,
        per_cycle=[move(1, alcohol, ketone), move(1, nad, nadh)], publish_extent=True,
    )


active = cell.stock(cytosol, "er_active_hsd17b2", U)
nad = cell.stock(cytosol, "er_nad_plus", U)
nadh = cell.stock(cytosol, "er_nadh", U)
diol = cell.stock(cytosol, "17a_20a_dihydroxypregn_4_en_3_one", U)
hydroxy = cell.stock(cytosol, "17a_hydroxyprogesterone", U)
alcohol = cell.stock(cytosol, "20a_dihydroprogesterone", U)
reaction = SteroidOxidations(
    enzyme=active, nad=nad, nadh=nadh, diol=diol, hydroxy=hydroxy, alcohol=alcohol, ketone=progesterone,
)
supply = synthesis(active, 0.05 * U / T, source="Assumed balanced supply of membrane enzyme.")
loss = degradation(active, 0.05 / T, source="Borrow HSD3B2 20 T lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {
    active: 1 * U, nad: 1 * U, nadh: 0 * U, diol: 0 * U, hydroxy: 0 * U, alcohol: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_hsd17b2 = measured_lifetime("HSD17B2", active)
parts = life_hsd17b2.renew(parts)
start.update(life_hsd17b2.start)
