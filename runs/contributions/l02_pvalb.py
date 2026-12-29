"""P20472 PVALB. The physical step is delayed calcium buffering: two
EF-hand sites that must give up magnesium before they take calcium.

UniProt gives relaxation after contraction as the function and marks
it "By similarity", with GO:0090075 relaxation of muscle as ISS, so
no human measurement stands behind the phenotype and none is claimed
here. What is physical, and what this file resolves, is the binding
itself: parvalbumin is a cytosolic EF-hand protein with two
Ca/Mg-mixed sites, so at rest the sites carry magnesium and calcium
can only bind once magnesium has left. That ordering, not the
capacity, is why a parvalbumin cell relaxes on a delay rather than
instantly, and it is written here as exchange through the apo form
only.

Coded here: a free parvalbumin takes two magnesium ions of l07_slc41a1
or two calcium ions of the exchangeable pool l01_cardiac owns, and
each loaded form must return its ions before the other can bind.

What responds: the exchangeable calcium pool is what opens the cardiac
thin unit in l01_cardiac, what gates the CAPN15 cleavage of
ubiquitinated E-cadherin in l02_capn15_cdh1, and what arrests the Miro
runs. Buffering lowers all of them while it is loading, and returns
the ions as calcium falls, which is the delay. Magnesium is shared
with every magnesium-dependent step this cell has.

Assumed, and replaceable: two sites loaded as one unit rather than in
sequence, a 1/(U^2 T) association for either ion, a 0.5/T calcium
release and a 2/T magnesium release, so magnesium leaves four times
faster and calcium is held longer, which is the direction the
literature reports for this protein but is not in the cited records.
No affinity, rate or site count is taken from a measurement, and the
cell has no mapping from U to free ion concentration. Parvalbumin is
absent by default, so no existing comparison changes without it.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l07_slc41a1 import mg_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MixedSiteBuffer(Component):
    source = (
        "UniProt P20472 and GO:0090075 (ISS) for the function; the "
        "mixed Ca/Mg EF-hand chemistry is the protein's own. Assume "
        "two sites per molecule loaded together, 1/(U\u00b2 T) association "
        "for either ion, calcium released at 0.5/T and magnesium four "
        "times faster at 2/T, with exchange only through the apo form. "
        "All four numbers are assumed, none measured here."
    )
    apo: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    magnesium: Stock = reads_amount(U)
    with_calcium: Stock = reads_amount(U)
    with_magnesium: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    calcium_off = parameter(0.5 / T, nonnegative=True)
    magnesium_off = parameter(2 / T, nonnegative=True)
    load_calcium = cycle(rate=association * apo * calcium * calcium,
                         per_cycle=[spend(1, apo), spend(2, calcium), form(1, with_calcium)],
                         publish_extent=True)
    free_calcium = cycle(rate=calcium_off * with_calcium,
                         per_cycle=[spend(1, with_calcium), form(1, apo), form(2, calcium)])
    load_magnesium = cycle(rate=association * apo * magnesium * magnesium,
                           per_cycle=[spend(1, apo), spend(2, magnesium),
                                      form(1, with_magnesium)], publish_extent=True)
    free_magnesium = cycle(rate=magnesium_off * with_magnesium,
                           per_cycle=[spend(1, with_magnesium), form(1, apo),
                                      form(2, magnesium)])


apo, with_calcium, with_magnesium = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "apo_pvalb", "pvalb_ca2", "pvalb_mg2",
    ))
parts: tuple[Component, ...] = (
    Access(pool=apo).named("l02_apo_pvalb_access"),
    MixedSiteBuffer(apo=apo, calcium=calcium, magnesium=mg_in, with_calcium=with_calcium,
                    with_magnesium=with_magnesium).named("l02_pvalb_mixed_sites"),
    synthesis(apo, 0 * U / T, source="Conditional cytosolic parvalbumin cohort. Assumed."),
    degradation(apo, 0.01 / T, source="Assume a 100 T lifetime, as for cardiac myosin heads."),
)
# Each loaded form counts one parvalbumin and two ions. Vary
# parvalbumin at a fixed calcium pulse and compare the cardiac thin
# unit, CAPN15 cleavage and the free magnesium left for other steps.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
