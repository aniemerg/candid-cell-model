"""Human-GEM MAR01713. Optional free cytosolic PA6-derived glycan.

Select a defucosylated single-core-GlcNAc cohort with two alpha2,3
caps. PMID 14613940 recombinant human NEU2 cleaves 3'-sialyllactose,
but not 6'-sialyllactose. Extrapolate linkage preference to accessible
arms only. No implicit transfer of surface glycans to the cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_nans import neu5ac
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicDesialylation(Component):
    source = (
        "Two equivalent arms share NEU2. Ignore buffered water. Use "
        "a dilute 0.5/(U T) per arm, matching one T per first cut at "
        "unit enzyme. Substrate-dependent in vitro rates at acidic pH "
        "are not scaled to cytosolic T."
    )
    enzyme: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    cut = parameter(0.5 / (U * T), nonnegative=True)
    first = cycle(rate=2 * cut * enzyme * two,
                  per_cycle=[move(1, two, one), form(1, acid)], publish_extent=True)
    last = cycle(rate=cut * enzyme * one,
                 per_cycle=[move(1, one, bare), form(1, acid)], publish_extent=True)


active, two, one, bare = (
    cell.stock(cytosol, label, U)
    for label in ("active_neu2", "free_s2_l2n2m2mn", "free_s1_l2n2m2mn", "free_l2n2m2mn")
)
parts: tuple[Component, ...] = (
    CytosolicDesialylation(enzyme=active, two=two, one=one, bare=bare, acid=neu5ac),
    synthesis(active, 0.05 * U / T, source="Assume a NEU2-positive cell at unit supply balance."),
    degradation(active, 0.05 / T, source="Borrow NPL 20 T lifetime."),
)
# At fixed NPL vary the two-cap input and follow CMP-Neu5Ac. Two
# times two plus one loses one equivalent per acid released.
start: dict[Stock, Quantity] = {active: 1 * U, two: 0 * U, one: 0 * U, bare: 0 * U}
